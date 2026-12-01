"""One FIMO scan over all consensus peaks; every region set and fold is a lookup into it.

Scanning once instead of once per set/fold gives identical hits (same sequence, motif and
threshold) at a fraction of the cost, and guarantees that folds cannot differ because of
the scan. FIMO runs in --text mode: hits are streamed with no stored-score limit (so
--max-stored-scores is moot) and no q-values, which we do not use.

p < 1e-4 (FIMO default) means ~1e-4 chance hits per position per strand under the
background model, i.e. ~0.1 chance hits per matrix per 500 bp region (both strands): rare
enough that a hit is informative, loose enough to catch degenerate sites such as the
SOX10 dimer half-sites. Stricter (1e-5) would leave most regions empty for short motifs. Families of similar matrices
(seven AP-1 matrices) inflate absolute hit rates; we therefore compare sets with each other
and with GC-matched backgrounds, never absolute rates with an expectation.
"""

from __future__ import annotations

import gzip
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

HIT_COLS = ["motif_id", "motif_alt_id", "peak_id", "start", "stop", "strand", "score", "pvalue"]


def write_fasta(bed4: Path, genome: Path, out: Path) -> None:
    """bedtools getfasta (BED is 0-based half-open; headers are the peak_id only)."""
    subprocess.run(["bedtools", "getfasta", "-fi", str(genome), "-bed", str(bed4), "-nameOnly",
                    "-fo", str(out)], check=True)


def read_fasta(path: Path) -> dict[str, str]:
    seqs, name, buf = {}, None, []
    for line in open(path):
        line = line.rstrip()
        if line.startswith(">"):
            if name:
                seqs[name] = "".join(buf)
            name, buf = line[1:], []
        else:
            buf.append(line)
    if name:
        seqs[name] = "".join(buf)
    return seqs


def gc_fraction(seqs: dict[str, str]) -> pd.Series:
    """G+C over non-N bases (hg38 soft-masking: upper-case first)."""
    out = {}
    for k, s in seqs.items():
        s = s.upper()
        acgt = len(s) - s.count("N")
        out[k] = (s.count("G") + s.count("C")) / acgt if acgt else float("nan")
    return pd.Series(out, name="gc")


def markov_background(fasta: Path, out: Path, order: int) -> None:
    subprocess.run(["fasta-get-markov", "-m", str(order), "-dna", str(fasta), str(out)],
                   check=True, capture_output=True)


def _split_fasta(fasta: Path, k: int, outdir: Path) -> list[Path]:
    seqs = read_fasta(fasta)
    names = list(seqs)
    paths_ = []
    for i in range(k):
        p = outdir / f"chunk{i:02d}.fa"
        with open(p, "w") as fh:
            for n in names[i::k]:
                fh.write(f">{n}\n{seqs[n]}\n")
        paths_.append(p)
    return paths_


def run_fimo(fasta: Path, meme: Path, motif_ids: list[str], bgfile: Path, thresh: float,
             out_gz: Path, jobs: int) -> int:
    """Parallel FIMO over fasta chunks; writes all hits to out_gz. Returns number of hits."""
    tmp = out_gz.parent / "fimo_chunks"
    tmp.mkdir(exist_ok=True)
    chunks = _split_fasta(fasta, jobs, tmp)
    motif_args = [a for m in motif_ids for a in ("--motif", m)]

    def one(ch: Path) -> Path:
        out = ch.with_suffix(".tsv")
        with open(out, "w") as fh:
            subprocess.run(["fimo", "--text", "--skip-matched-sequence", "--verbosity", "1",
                            "--thresh", str(thresh), "--bgfile", str(bgfile), *motif_args,
                            str(meme), str(ch)], stdout=fh, check=True)
        return out

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        outs = list(pool.map(one, chunks))
    n = 0
    with gzip.open(out_gz, "wt") as dst:
        dst.write("\t".join(HIT_COLS) + "\n")
        for o in outs:
            for line in open(o):
                if line.startswith("motif_id") or line.startswith("#") or not line.strip():
                    continue
                f = line.rstrip("\n").split("\t")
                dst.write("\t".join(f[:8]) + "\n")      # drop q-value / matched-sequence columns
                n += 1
    for p in tmp.iterdir():
        p.unlink()
    tmp.rmdir()
    return n


def read_hits(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", dtype={"peak_id": str})
