"""Motif presence per region, co-occurrence, Fisher tests, bootstrap CIs, distances."""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

from .motifs import AP1, FAMILIES, MEL_MOTIF


def presence(hits: pd.DataFrame, motif_family: dict[str, str], peak_ids: pd.Index) -> pd.DataFrame:
    """peaks x families boolean: any matrix of the family has a hit in the region."""
    h = hits.assign(family=hits["motif_id"].map(motif_family))
    P = pd.crosstab(h["peak_id"], h["family"]) \
        .reindex(index=peak_ids, columns=list(FAMILIES), fill_value=0) > 0
    P["MEL+AP-1"] = (P[list(MEL_MOTIF)].any(axis=1)) & P[AP1]
    return P


def bootstrap_ci(x: np.ndarray, b: int, rng: np.random.Generator) -> tuple[float, float]:
    """Percentile 95% CI of the mean of a boolean vector."""
    if len(x) == 0:
        return (np.nan, np.nan)
    idx = rng.integers(0, len(x), size=(b, len(x)))
    m = x[idx].mean(axis=1)
    return float(np.quantile(m, 0.025)), float(np.quantile(m, 0.975))


def fisher(a: np.ndarray, b: np.ndarray) -> tuple[float, float]:
    """Two-sided Fisher exact test of hit rate in a vs b. Returns (odds ratio, p)."""
    table = [[int(a.sum()), int(len(a) - a.sum())], [int(b.sum()), int(len(b) - b.sum())]]
    res = fisher_exact(table)
    return float(res.statistic), float(res.pvalue)


def bh(p: pd.Series) -> pd.Series:
    q = pd.Series(np.nan, index=p.index)
    ok = p.notna()
    q[ok] = multipletests(p[ok], method="fdr_bh")[1]
    return q


def nearest_distances(hits: pd.DataFrame, motif_family: dict[str, str], peak_ids: pd.Index) -> pd.Series:
    """Per region with both a MEL-motif (SOXE or MITF/TFE) and an AP-1 hit: the smallest
    distance (bp) between their hit centres. Regions without both are absent."""
    h = hits[hits["peak_id"].isin(peak_ids)].assign(family=lambda d: d["motif_id"].map(motif_family))
    h = h.assign(centre=(h["start"] + h["stop"]) / 2)
    mel = h[h["family"].isin(MEL_MOTIF)].groupby("peak_id")["centre"].apply(np.asarray)
    ap1 = h[h["family"] == AP1].groupby("peak_id")["centre"].apply(np.asarray)
    both = mel.index.intersection(ap1.index)
    return pd.Series({p: float(np.min(np.abs(mel[p][:, None] - ap1[p][None, :]))) for p in both},
                     name="min_distance_bp")
