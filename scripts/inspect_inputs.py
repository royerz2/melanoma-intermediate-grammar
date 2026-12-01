#!/usr/bin/env python
"""Describe every downloaded bigWig and peak file instead of assuming their format.

bigWigs: first chromosome names, presence of chr6 and its length (170,805,979 in hg38,
171,115,067 in hg19: this is the build check), genome-wide mean, and the mean signal over
LINC00518 (chr6:10,428,375-10,435,009, i.e. BED 10,428,374-10,435,009).
Peak files (.filt.bed and the BED form of each .bb): column count, first line, peak count,
width quantiles, and whether column 10 looks like a narrowPeak summit offset.

Usage: python scripts/inspect_inputs.py | tee results/inputs_inspection.txt
"""

from __future__ import annotations

import sys

import numpy as np
import pandas as pd
import pyBigWig

from melgrammar import locus, paths


def chrom_sizes() -> dict[str, int]:
    f = paths.p(paths.config()["references"]["hg38_chrom_sizes"]["path"])
    return dict(pd.read_csv(f, sep="\t", header=None).values)


def inspect_bigwig(path, ref_chr6: int, loc: locus.Locus) -> list[str]:
    errs = []
    with pyBigWig.open(str(path)) as bw:
        chroms = bw.chroms()
        hdr = bw.header()
        chr6 = chroms.get("chr6")
        mean_all = hdr["sumData"] / hdr["nBasesCovered"] if hdr["nBasesCovered"] else float("nan")
        c, s, e = loc.to_bed()
        locus_mean = bw.stats(c, s, e, type="mean")[0] if chr6 else None
        locus_max = bw.stats(c, s, e, type="max")[0] if chr6 else None
    print(f"{path.name}")
    print(f"  n_chroms={len(chroms)} first5={list(chroms)[:5]}")
    print(f"  chr6={'yes' if chr6 else 'NO'} len={chr6} hg38_len={ref_chr6} match={chr6 == ref_chr6}")
    print(f"  covered_bases={hdr['nBasesCovered']:,} mean_over_covered={mean_all:.4f} "
          f"max={hdr['maxVal']:.2f}")
    print(f"  LINC00518 mean={locus_mean} max={locus_max}")
    if chr6 != ref_chr6:
        errs.append(f"{path.name}: chr6 length {chr6} != hg38 {ref_chr6}")
    return errs


def inspect_peaks(path) -> None:
    with open(path) as fh:
        first = fh.readline().rstrip("\n")
    df = pd.read_csv(path, sep="\t", header=None, comment="#")
    w = (df[2] - df[1]).to_numpy()
    q = np.percentile(w, [0, 5, 50, 95, 100]).astype(int)
    summit = ""
    if df.shape[1] >= 10:
        off = df[9]
        inside = ((off >= 0) & (off < w)).mean()
        summit = f" col10_in_[0,width)={inside:.3f} col10_unique={off.nunique()}"
    print(f"{path.name}: ncol={df.shape[1]} n={len(df):,} chroms={df[0].nunique()} "
          f"width[min,5%,50%,95%,max]={q.tolist()}{summit}")
    print(f"  first: {first}")


def main() -> int:
    sizes = chrom_sizes()
    loc = locus.linc00518()
    df = paths.samples()
    errs = []
    print("=== bigWig signal files")
    for p in df["signal_path"]:
        errs += inspect_bigwig(p, sizes["chr6"], loc)
    print("\n=== peak files (.filt.bed)")
    for p in df["peaks_path"]:
        inspect_peaks(p)
    print("\n=== peak files (.bb -> bigBedToBed)")
    for p in df["peaks_bb_bed_path"]:
        inspect_peaks(p)
    print("\n=== build check:", "FAILED" if errs else f"all {len(df)} bigWigs have hg38 chr6 = {sizes['chr6']:,}")
    for e in errs:
        print("  ", e)
    return 1 if errs else 0


if __name__ == "__main__":
    sys.exit(main())
