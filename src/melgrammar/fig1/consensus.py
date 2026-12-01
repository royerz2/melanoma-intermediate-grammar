"""Consensus peak set from the 9 baseline peak files.

The hub peak files are BED3 (no summit, no score; see results/inputs_inspection.txt), so:
  * each peak is centred on its midpoint and resized to `peak_width` (500 bp);
  * peaks are scored by the mean signal of their OWN sample's bigWig over that window,
    converted to score-per-million within the sample (Corces et al. 2018 normalise MACS2
    scores the same way, so that a deeply sequenced sample does not win every overlap);
  * iterative non-overlapping selection: take the highest-scoring window genome-wide, drop
    every window overlapping it, repeat (Corces et al. 2018, Science, doi 10.1126/science.aav1898).
Windows on non-canonical contigs, past chromosome ends, or overlapping the ENCODE blacklist
(Amemiya et al. 2019) are removed before selection.

chrY is dropped because the cultures differ in sex and chrY peaks would separate lines by
sex, not state; chrM because mitochondrial reads dominate ATAC libraries and are not
chromatin; random/Un/alt contigs because reads there are ambiguously mapped.
"""

from __future__ import annotations

import bisect
from pathlib import Path

import numpy as np
import pandas as pd
import pybedtools

from .signal import average_over_bed


def read_bed3(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
    return df


def centre_resize(df: pd.DataFrame, width: int) -> pd.DataFrame:
    """Midpoint-centred fixed-width windows (0-based half-open in, 0-based half-open out)."""
    mid = (df["start"] + df["end"]) // 2
    out = df[["chrom"]].copy()
    out["start"] = mid - width // 2
    out["end"] = out["start"] + width
    return out


def filter_windows(df: pd.DataFrame, chroms: list[str], sizes: dict[str, int],
                   blacklist: Path) -> tuple[pd.DataFrame, dict[str, int]]:
    """Keep canonical chromosomes, in-bounds windows, no blacklist overlap. Returns counts dropped."""
    n0 = len(df)
    df = df[df["chrom"].isin(chroms)]
    n_chrom = n0 - len(df)
    in_bounds = (df["start"] >= 0) & (df["end"] <= df["chrom"].map(sizes))
    n_bounds = int((~in_bounds).sum())
    df = df[in_bounds].reset_index(drop=True)
    keep = pybedtools.BedTool.from_dataframe(df.assign(idx=np.arange(len(df)))) \
        .intersect(pybedtools.BedTool(str(blacklist)), v=True).to_dataframe(
            names=["chrom", "start", "end", "idx"])
    n_black = len(df) - len(keep)
    df = df.iloc[keep["idx"].to_numpy()].reset_index(drop=True)
    return df, {"noncanonical": n_chrom, "out_of_bounds": n_bounds, "blacklist": n_black}


def score_per_million(windows: pd.DataFrame, bigwig: Path) -> np.ndarray:
    w = windows.assign(name=[f"w{i}" for i in range(len(windows))])
    s = average_over_bed(bigwig, w, "mean0").to_numpy()
    return s / s.sum() * 1e6


def iterative_select(df: pd.DataFrame, width: int) -> pd.DataFrame:
    """Greedy best-first selection of non-overlapping equal-width windows.

    Two windows of equal width w overlap iff |start1 - start2| < w, so per chromosome we keep
    a sorted list of accepted starts and test only the two neighbours of each candidate.
    Ties in score are broken by coordinate so the result is deterministic.
    """
    order = df.sort_values(["score", "chrom", "start"], ascending=[False, True, True])
    kept: dict[str, list[int]] = {}
    keep_idx = []
    for idx, chrom, start in zip(order.index, order["chrom"], order["start"]):
        starts = kept.setdefault(chrom, [])
        i = bisect.bisect_left(starts, start)
        if i < len(starts) and starts[i] - start < width:
            continue
        if i > 0 and start - starts[i - 1] < width:
            continue
        starts.insert(i, start)
        keep_idx.append(idx)
    return df.loc[keep_idx]


def sort_bed(df: pd.DataFrame, chroms: list[str]) -> pd.DataFrame:
    rank = {c: i for i, c in enumerate(chroms)}
    return df.assign(_r=df["chrom"].map(rank)).sort_values(["_r", "start"]).drop(columns="_r") \
        .reset_index(drop=True)


def peak_ids(df: pd.DataFrame) -> pd.Series:
    """Stable id from coordinates (0-based start), independent of selection order."""
    return df["chrom"] + "_" + df["start"].astype(str) + "_" + df["end"].astype(str)
