"""Region sets for the motif analysis, with rules fixed before looking at motif results.

All sets are subsets of the 500 bp consensus peaks, defined on the log2 + QN matrix:
  MEL         top N by  mean(MEL) - max(mean(INT), mean(MES))
  MES         top N by  mean(MES) - max(mean(MEL), mean(INT))
  INT         the Figure 1 set (residual > t in every intermediate line); all of it if < N
  INT-shared  top N by  min(mean(INT), mean(MES)) - mean(MEL)   (Wouters "cluster 6"-like)
Backgrounds: for each set, N peaks drawn from the consensus peaks outside every set, with
the same GC-content distribution (10 bins on the deciles of consensus GC). GC matching
matters because motif scanners call GC-rich motifs (SOX/TFAP2 differ from AP-1 in GC) more
often in GC-rich sequence; promoter-heavy sets would otherwise look enriched for GC-rich
motifs regardless of biology.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

SETS = ["MEL", "INT", "MES", "INT-shared"]


def define_sets(X: pd.DataFrame, mel: list[str], inter: list[str], mes: list[str],
                int_mask: np.ndarray, n: int) -> dict[str, pd.Index]:
    m_mel, m_int, m_mes = (X[g].mean(axis=1) for g in (mel, inter, mes))
    int_spec = (m_int - np.maximum(m_mel, m_mes))[int_mask]     # if > N, keep the N most specific
    return {
        "MEL": (m_mel - np.maximum(m_int, m_mes)).nlargest(n).index,
        "INT": int_spec.nlargest(n).index,
        "MES": (m_mes - np.maximum(m_mel, m_int)).nlargest(n).index,
        "INT-shared": (np.minimum(m_int, m_mes) - m_mel).nlargest(n).index,
    }


def gc_matched_background(gc: pd.Series, target: pd.Index, exclude: pd.Index, n: int,
                          edges: np.ndarray, rng: np.random.Generator) -> pd.Index:
    """n peaks outside `exclude` whose GC-bin proportions match those of `target`."""
    bins = pd.Series(np.digitize(gc.to_numpy(), edges[1:-1]), index=gc.index)
    want = bins.loc[target].value_counts(normalize=True)
    pool = bins.drop(exclude, errors="ignore")
    counts = np.round(want * n).astype(int)
    counts.iloc[0] += n - counts.sum()                       # rounding remainder
    picks = []
    for b, k in counts.items():
        cand = pool.index[pool.to_numpy() == b]
        picks.append(rng.choice(cand, size=k, replace=k > len(cand)))
    return pd.Index(np.concatenate(picks))


def gc_edges(gc: pd.Series, n_bins: int) -> np.ndarray:
    return np.quantile(gc.dropna(), np.linspace(0, 1, n_bins + 1))
