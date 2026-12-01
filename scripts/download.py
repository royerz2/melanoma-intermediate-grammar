#!/usr/bin/env python
"""Fetch every input into data/raw/ and data/ref/ and keep config/manifest.tsv honest.

Inputs come from config/samples.tsv (17 bigWigs, 17 .filt.bed, 17 .bb from the Aerts lab
track hub) and config/config.yaml (5 references). Neither the hub nor UCSC publishes
checksums, so the first download of a file records its sha256 in config/manifest.tsv
(trust-on-first-use) and every later run re-verifies it; a mismatch is fatal. GENCODE does
publish MD5SUMS, which is checked as well.

After downloading:
  * every .bb is converted to BED with bigBedToBed (data/raw/peaks_bed/), and
  * hg38.fa.gz is decompressed to plain hg38.fa and indexed with samtools faidx.
    UCSC ships plain gzip, which no indexer can seek in; the choice is plain FASTA (3.1 GB)
    or recompressing with bgzip (~0.9 GB). Plain FASTA is used because bedtools getfasta,
    pyfaidx and FIMO's inputs all read it directly, and disk is not the constraint here.

Usage:
  python scripts/download.py --dry-run          # list missing files and total size
  python scripts/download.py [--only baseline kd ref] [--jobs 4]
  python scripts/download.py --only extra       # optional inputs (config.yaml: extras)
"""

from __future__ import annotations

import argparse
import datetime as dt
import gzip
import hashlib
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path

import pandas as pd
import requests

from melgrammar import paths

MANIFEST_COLS = ["url", "path", "bytes", "sha256", "download_date"]


@dataclass(frozen=True)
class Target:
    group: str          # baseline | kd | ref | extra
    url: str
    path: Path          # absolute
    md5sums_url: str | None = None

    @property
    def rel(self) -> str:
        return str(self.path.relative_to(paths.ROOT))


def targets(groups: set[str]) -> list[Target]:
    out: list[Target] = []
    for _, row in paths.samples().iterrows():
        g = "baseline" if row["condition"] == "baseline" else "kd"
        for col in ("signal", "peaks", "peaks_bb"):
            out.append(Target(g, row[f"{col}_url"], row[f"{col}_path"]))
    for ref in paths.config()["references"].values():
        out.append(Target("ref", ref["url"], paths.p(ref["path"]), ref.get("md5sums_url")))
    for ex in paths.config().get("extras", {}).values():
        out.append(Target("extra", ex["url"], paths.p(ex["path"])))
    return [t for t in out if t.group in groups]


def sha256(path: Path, chunk: int = 1 << 22) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while b := fh.read(chunk):
            h.update(b)
    return h.hexdigest()


def md5(path: Path, chunk: int = 1 << 22) -> str:
    h = hashlib.md5()
    with open(path, "rb") as fh:
        while b := fh.read(chunk):
            h.update(b)
    return h.hexdigest()


def fetch(t: Target, retries: int = 3) -> None:
    """curl with resume (-C -) into <file>.part; renamed only after curl exits 0."""
    t.path.parent.mkdir(parents=True, exist_ok=True)
    part = t.path.with_name(t.path.name + ".part")
    for attempt in range(1, retries + 1):
        r = subprocess.run(["curl", "-fsSL", "-C", "-", "-o", str(part), t.url])
        if r.returncode == 0:
            part.rename(t.path)
            return
        if r.returncode == 33:  # server refused the range: restart from scratch
            part.unlink(missing_ok=True)
        wait = 5 * 2 ** (attempt - 1)
        print(f"  curl exit {r.returncode} on {t.rel} (attempt {attempt}/{retries}); retry in {wait}s",
              file=sys.stderr)
        time.sleep(wait)
    raise RuntimeError(f"download failed after {retries} attempts: {t.url}")


def head_size(url: str) -> int | None:
    try:
        r = requests.head(url, allow_redirects=True, timeout=30)
        return int(r.headers["Content-Length"]) if r.ok and "Content-Length" in r.headers else None
    except requests.RequestException:
        return None


def check_publisher_md5(t: Target) -> None:
    listing = requests.get(t.md5sums_url, timeout=30)
    listing.raise_for_status()
    expected = {ln.split()[1]: ln.split()[0] for ln in listing.text.splitlines() if ln.strip()}
    want = expected.get(t.path.name)
    if want is None:
        raise RuntimeError(f"{t.path.name} not listed in {t.md5sums_url}")
    got = md5(t.path)
    if got != want:
        raise RuntimeError(f"MD5 mismatch for {t.rel}: publisher {want}, local {got}")
    print(f"  publisher MD5 OK: {t.rel}")


def load_manifest() -> pd.DataFrame:
    f = paths.cfg_path("manifest")
    df = pd.read_csv(f, sep="\t", dtype=str) if f.stat().st_size else pd.DataFrame(columns=MANIFEST_COLS)
    return df.set_index(df["path"].rename(None))


def write_manifest(df: pd.DataFrame) -> None:
    f = paths.cfg_path("manifest")
    tmp = f.with_suffix(".tmp")
    df.reset_index(drop=True).sort_values("path")[MANIFEST_COLS].to_csv(tmp, sep="\t", index=False)
    tmp.replace(f)


def bb_to_bed(ts: list[Target]) -> int:
    n = 0
    for t in ts:
        if t.path.suffix != ".bb":
            continue
        out = paths.bb_as_bed(t.path)
        if out.exists() and out.stat().st_mtime >= t.path.stat().st_mtime:
            continue
        out.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run(["bigBedToBed", str(t.path), str(out)], check=True)
        n += 1
    return n


def prepare_fasta() -> None:
    gz = paths.p(paths.config()["references"]["hg38_fasta"]["path"])
    fa = paths.cfg_path("hg38_fa")
    if not gz.exists():
        return
    if not fa.exists() or fa.stat().st_mtime < gz.stat().st_mtime:
        print(f"  gunzip {gz.name} -> {fa.name}")
        tmp = fa.with_suffix(".fa.tmp")
        with gzip.open(gz, "rb") as src, open(tmp, "wb") as dst:
            shutil.copyfileobj(src, dst, 1 << 24)
        tmp.rename(fa)
    fai = fa.with_name(fa.name + ".fai")
    if not fai.exists() or fai.stat().st_mtime < fa.stat().st_mtime:
        subprocess.run(["samtools", "faidx", str(fa)], check=True)
    n_seq = sum(1 for _ in open(fai))
    print(f"  {fa.relative_to(paths.ROOT)}: {n_seq} sequences indexed")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--only", nargs="+", choices=["baseline", "kd", "ref", "extra"],
                    default=["baseline", "kd", "ref"], help="'extra' (optional inputs) is opt-in")
    ap.add_argument("--jobs", type=int, default=4, help="parallel downloads")
    args = ap.parse_args()

    ts = targets(set(args.only))
    missing = [t for t in ts if not t.path.exists()]
    print(f"{len(ts)} targets ({', '.join(args.only)}); {len(missing)} missing locally")

    if args.dry_run:
        total = 0
        for t in missing:
            size = head_size(t.url)
            total += size or 0
            print(f"  {'?' if size is None else f'{size / 1e6:9.1f} MB'}  {t.rel}")
        print(f"total to download: {total / 1e9:.2f} GB")
        return 0

    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        for t, _ in zip(missing, pool.map(fetch, missing)):
            print(f"  downloaded {t.rel}")

    manifest = load_manifest()
    today = dt.date.today().isoformat()
    n_new = n_ok = 0
    bad: list[str] = []
    for t in ts:
        digest = sha256(t.path)
        if t.rel in manifest.index:
            rec = manifest.loc[t.rel]
            if rec["sha256"] != digest or rec["url"] != t.url:
                bad.append(f"{t.rel}: manifest {rec['sha256'][:12]} ({rec['url']}), local {digest[:12]}")
            else:
                n_ok += 1
        else:
            manifest.loc[t.rel] = [t.url, t.rel, str(t.path.stat().st_size), digest, today]
            n_new += 1
        if t.md5sums_url:
            check_publisher_md5(t)
    write_manifest(manifest)
    print(f"checksums: {n_ok} verified, {n_new} recorded for the first time, {len(bad)} MISMATCHED")
    print(f"manifest rows: {len(manifest)}")
    if bad:
        print("CHECKSUM MISMATCH (file changed on server or corrupted locally):", *bad, sep="\n  ",
              file=sys.stderr)
        return 1

    n_bed = bb_to_bed(ts)
    print(f"bigBedToBed: {n_bed} converted")
    if "ref" in args.only:
        prepare_fasta()
    return 0


if __name__ == "__main__":
    sys.exit(main())
