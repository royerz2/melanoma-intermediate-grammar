"""The H1 test for one choice of lines and normalisation (Brief 3 steps 4-6).

Kept separate from the driver so that Brief 4's leave-one-line-out folds call exactly the
same code with one line removed.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable

import numpy as np
import pandas as pd

from . import mixture


@dataclass
class H1Result:
    t: float
    pure: dict[str, mixture.Fit]
    inter: dict[str, mixture.Fit]
    inter_mean: mixture.Fit
    ols: dict[str, dict[str, float]]
    mask: np.ndarray                     # peaks with residual > t in every intermediate line
    null: pd.DataFrame                   # all k-subsets of lines, observed vs independence
    mel: list[str] = field(default_factory=list)
    mes: list[str] = field(default_factory=list)
    inter_lines: list[str] = field(default_factory=list)

    @property
    def resid(self) -> dict[str, np.ndarray]:
        return {**{k: f.resid for k, f in self.pure.items()},
                **{k: f.resid for k, f in self.inter.items()}}

    @property
    def observed(self) -> int:
        return int(self.mask.sum())

    def empirical_p(self) -> float:
        """(1 + #other subsets with count >= observed) / (1 + #other subsets)."""
        other = self.null.loc[~self.null["is_target"], "observed"]
        return float((1 + (other >= self.observed).sum()) / (1 + len(other)))


def run_h1(X: pd.DataFrame, mel: list[str], inter: list[str], mes: list[str], q: float,
           on_threshold: Callable[[float], None] | None = None) -> H1Result:
    """Calibrate t on held-out pure lines, then (and only then) score the intermediates.

    `on_threshold` is called with t before any intermediate residual is computed; the driver
    uses it to write threshold.txt and log the ordering.
    """
    pure = mixture.heldout_fits(X, mel, mes)
    t = mixture.threshold(pure, q)
    if on_threshold:
        on_threshold(t)

    inter_fits = mixture.reference_fits(X, inter, mel, mes)
    m1, m2 = X[mel].mean(axis=1).to_numpy(), X[mes].mean(axis=1).to_numpy()
    inter_mean = mixture.fit_mixture(X[inter].mean(axis=1).to_numpy(), m1, m2)
    ols = {line: mixture.fit_ols(X[line].to_numpy(), m1, m2) for line in inter}
    ols["INT_mean"] = mixture.fit_ols(X[inter].mean(axis=1).to_numpy(), m1, m2)

    resid = {**{k: f.resid for k, f in pure.items()}, **{k: f.resid for k, f in inter_fits.items()}}
    mask = mixture.above_all(resid, inter, t)
    null = mixture.triple_null(resid, tuple(inter), t)
    return H1Result(t, pure, inter_fits, inter_mean, ols, mask, null, list(mel), list(mes), list(inter))


def fits_table(res: H1Result, normalisation: str, variant: str) -> pd.DataFrame:
    """One row per fitted line: reference set, a, R^2, peaks above t, OLS coefficients."""
    rows = []

    def ref(mel, mes):
        return f"MEL={'+'.join(mel)};MES={'+'.join(mes)}"

    for line, f in res.pure.items():
        mel = [m for m in res.mel if m != line]
        mes = [m for m in res.mes if m != line]
        rows.append({"line": line, "role": "pure_heldout", "reference_set": ref(mel, mes),
                     "a": f.a, "r2": f.r2, "n_peaks_above_t": int((f.resid > res.t).sum())})
    for line, f in res.inter.items():
        rows.append({"line": line, "role": "intermediate", "reference_set": ref(res.mel, res.mes),
                     "a": f.a, "r2": f.r2, "n_peaks_above_t": int((f.resid > res.t).sum()),
                     **{f"ols_{k}": v for k, v in res.ols[line].items()}})
    f = res.inter_mean
    rows.append({"line": "INT_mean", "role": "intermediate_mean", "reference_set": ref(res.mel, res.mes),
                 "a": f.a, "r2": f.r2, "n_peaks_above_t": int((f.resid > res.t).sum()),
                 **{f"ols_{k}": v for k, v in res.ols["INT_mean"].items()}})
    df = pd.DataFrame(rows)
    df.insert(0, "variant", variant)
    df.insert(0, "normalisation", normalisation)
    df["t"] = res.t
    return df
