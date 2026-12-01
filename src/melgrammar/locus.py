"""LINC00518 locus constants, the coordinate guard, and GENCODE GTF helpers.

Coordinate conventions used across the project:
  * config.yaml stores genome-browser coordinates: 1-based, inclusive (chr6:10,428,375-10,435,009).
  * BED and pyBigWig use 0-based, half-open intervals. A 1-based inclusive [s, e] is the
    0-based half-open [s - 1, e). Every crossing of that boundary goes through `to_bed()`.
  * GTF is 1-based inclusive, like the browser.
"""

from __future__ import annotations

import gzip
import re
from dataclasses import dataclass

import pandas as pd

from . import paths

HG38_CHR6_LENGTH = 170_805_979   # hg19 chr6 is 171,115,067
_GUARD = (10_400_000, 10_460_000)


@dataclass(frozen=True)
class Locus:
    chrom: str
    start: int        # 1-based inclusive
    end: int          # 1-based inclusive
    strand: str

    def to_bed(self) -> tuple[str, int, int]:
        """0-based half-open (BED / pyBigWig) interval."""
        return self.chrom, self.start - 1, self.end


def assert_linc00518(start: int, end: int) -> None:
    """Guards against the 10x anchor error (104,350,000) of an earlier notebook."""
    assert _GUARD[0] < start < end < _GUARD[1], \
        "LINC00518 locus is ~10.43 Mb on chr6 (hg38)"


def linc00518() -> Locus:
    c = paths.config()["linc00518"]
    assert_linc00518(c["start"], c["end"])
    assert_linc00518(c["plot_start"], c["plot_end"])
    assert_linc00518(c["orf_start"], c["orf_end"])
    return Locus(c["chrom"], c["start"], c["end"], c["strand"])


_ATTR = re.compile(r'(\S+) "([^"]*)"')


def read_gtf(feature: str | set[str], gene_names: set[str] | None = None,
             gtf_key: str = "gencode_gtf") -> pd.DataFrame:
    """Rows of a GENCODE GTF of the given feature type(s), attributes parsed.

    Coordinates are returned exactly as in the GTF (1-based inclusive).
    gene_names filters early (the full GTF has ~2M lines). gtf_key names the entry in
    config.yaml `references`: gencode_gtf (basic, default) or gencode_gtf_comprehensive.
    """
    feats = {feature} if isinstance(feature, str) else set(feature)
    gtf = paths.p(paths.config()["references"][gtf_key]["path"])
    rows = []
    with gzip.open(gtf, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[2] not in feats:
                continue
            if gene_names is not None:
                m = re.search(r'gene_name "([^"]+)"', f[8])
                if not m or m.group(1) not in gene_names:
                    continue
            attrs = dict(_ATTR.findall(f[8]))
            tags = re.findall(r'tag "([^"]+)"', f[8])
            rows.append({"chrom": f[0], "feature": f[2], "start": int(f[3]), "end": int(f[4]),
                         "strand": f[6], "gene_name": attrs.get("gene_name"),
                         "gene_id": attrs.get("gene_id"), "gene_type": attrs.get("gene_type"),
                         "transcript_id": attrs.get("transcript_id"),
                         "exon_number": attrs.get("exon_number"),
                         "canonical": "Ensembl_canonical" in tags})
    return pd.DataFrame(rows)


def tss_1based(start: int, end: int, strand: str) -> int:
    """TSS of a GTF transcript: its start on +, its END coordinate on - (1-based)."""
    return start if strand == "+" else end


def canonical_tss(genes: list[str]) -> pd.DataFrame:
    """One TSS per gene from its Ensembl_canonical transcript (GENCODE v48 basic)."""
    tx = read_gtf("transcript", set(genes))
    tx = tx[tx["canonical"]].copy()
    missing = set(genes) - set(tx["gene_name"])
    if missing:
        raise ValueError(f"no Ensembl_canonical transcript for {sorted(missing)}")
    tx["tss"] = [tss_1based(s, e, st) for s, e, st in zip(tx["start"], tx["end"], tx["strand"])]
    return tx[["gene_name", "transcript_id", "chrom", "strand", "start", "end", "tss"]] \
        .drop_duplicates("gene_name").set_index("gene_name").loc[genes].reset_index()


def promoter_bed(tss: pd.DataFrame, halfwidth: int) -> pd.DataFrame:
    """TSS +/- halfwidth as BED (0-based half-open). TSS base t (1-based) is BED [t-1, t)."""
    return pd.DataFrame({"chrom": tss["chrom"], "start": tss["tss"] - 1 - halfwidth,
                         "end": tss["tss"] + halfwidth, "name": tss["gene_name"]})


_CODON = {a + b + c: aa for (a, b, c), aa in zip(
    [(x, y, z) for x in "TCAG" for y in "TCAG" for z in "TCAG"],
    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")}


def revcomp(seq: str) -> str:
    return seq.upper().translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def translate(seq: str) -> str:
    return "".join(_CODON.get(seq[i:i + 3], "X") for i in range(0, len(seq) - 2, 3))
