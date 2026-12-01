"""Normalisation of the peaks x samples signal matrix.

The hub bigWigs are already scaled by the authors with an undocumented factor, the samples
differ in depth and signal-to-noise, and MM099 was sequenced on a different instrument.
Quantile normalisation forces every sample onto the same distribution of peak signal, so
the mixture fit compares the *ranks* of peaks within a sample, not the hub's scale factors.
The cost: genuine global differences (one line being more open everywhere) are erased,
which is acceptable here because the question is about which peaks, not how much overall.
log2(x + 1) first, so the fit is not dominated by a handful of very high promoters.
"""

from __future__ import annotations

import numpy as np
import pandas as pd


def log2p1(X: pd.DataFrame) -> pd.DataFrame:
    return np.log2(X + 1.0)


def quantile_normalise(X: pd.DataFrame) -> pd.DataFrame:
    """Each column replaced by the mean sorted profile, at its own ranks (ties averaged)."""
    ref = np.sort(X.to_numpy(), axis=0).mean(axis=1)          # mean of k-th smallest values
    grid = np.arange(1, len(ref) + 1)
    out = {}
    for col in X.columns:
        r = X[col].rank(method="average").to_numpy()          # 1..n, ties get mean rank
        out[col] = np.interp(r, grid, ref)                    # tied ranks -> interpolated value
    return pd.DataFrame(out, index=X.index)
