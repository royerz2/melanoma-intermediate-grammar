"""Convex MEL/MES mixture fits, leave-one-line-out residuals, and the "all three" count.

Model: for a line L with profile y (one value per consensus peak, log2 normalised),
    y ~ a * MEL + (1 - a) * MES,   a in [0, 1],
where MEL and MES are the mean profiles of the reference lines. One global `a` per line.
The residual r = y - fit is positive where L is more accessible than any mixture of the
references predicts.

The threshold t is calibrated on pure lines only: each MEL or MES line is fitted against
references that exclude it, so its residuals show how far a line of a *known* state strays
from the mixture when it is not in the reference. Intermediate lines are scored against t.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations

import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar


@dataclass
class Fit:
    a: float
    r2: float
    fitted: np.ndarray
    resid: np.ndarray


def fit_mixture(y: np.ndarray, mel: np.ndarray, mes: np.ndarray) -> Fit:
    """Least-squares a in [0, 1] (bounded scalar minimisation; the loss is a convex quadratic)."""
    d = mel - mes

    def loss(a: float) -> float:
        return float(np.sum((y - mes - a * d) ** 2))

    a = float(minimize_scalar(loss, bounds=(0.0, 1.0), method="bounded",
                              options={"xatol": 1e-8}).x)
    fitted = mes + a * d
    resid = y - fitted
    r2 = 1.0 - np.sum(resid ** 2) / np.sum((y - y.mean()) ** 2)
    return Fit(a, float(r2), fitted, resid)


def fit_ols(y: np.ndarray, mel: np.ndarray, mes: np.ndarray) -> dict[str, float]:
    """Unconstrained y ~ b0 + b1*MEL + b2*MES. If b1 + b2 ~ 1 and b0 ~ 0, the convex model is fair."""
    X = np.column_stack([np.ones_like(y), mel, mes])
    b, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ b
    r2 = 1.0 - np.sum(resid ** 2) / np.sum((y - y.mean()) ** 2)
    return {"b0": float(b[0]), "b1": float(b[1]), "b2": float(b[2]), "r2": float(r2)}


def heldout_fits(X: pd.DataFrame, mel: list[str], mes: list[str]) -> dict[str, Fit]:
    """Each pure line fitted against references that exclude it (leave-one-line-out)."""
    out = {}
    for line in mel + mes:
        mel_ref = [m for m in mel if m != line]
        mes_ref = [m for m in mes if m != line]
        if not mel_ref or not mes_ref:
            raise ValueError(f"holding out {line} leaves an empty reference")
        out[line] = fit_mixture(X[line].to_numpy(), X[mel_ref].mean(axis=1).to_numpy(),
                                X[mes_ref].mean(axis=1).to_numpy())
    return out


def reference_fits(X: pd.DataFrame, lines: list[str], mel: list[str], mes: list[str]) -> dict[str, Fit]:
    """Lines that are in neither reference (the intermediates), fitted against all pure lines."""
    m1 = X[mel].mean(axis=1).to_numpy()
    m2 = X[mes].mean(axis=1).to_numpy()
    return {line: fit_mixture(X[line].to_numpy(), m1, m2) for line in lines}


def threshold(pure: dict[str, Fit], q: float) -> float:
    """t = q-quantile of residuals pooled over held-out pure lines."""
    return float(np.quantile(np.concatenate([f.resid for f in pure.values()]), q))


def above_all(resid: dict[str, np.ndarray], lines: tuple[str, ...] | list[str], t: float) -> np.ndarray:
    """Boolean mask: residual > t in every one of `lines`."""
    return np.logical_and.reduce([resid[line] > t for line in lines])


def triple_null(resid: dict[str, np.ndarray], target: tuple[str, ...], t: float) -> pd.DataFrame:
    """Peaks above t in all members, for every k-subset of lines (k = len(target)).

    Also gives the count expected if the k residual vectors were independent:
    n_peaks * prod_i P(r_i > t).
    """
    k = len(target)
    n = len(next(iter(resid.values())))
    rows = []
    for combo in combinations(sorted(resid), k):
        observed = int(above_all(resid, combo, t).sum())
        expected = n * float(np.prod([(resid[c] > t).mean() for c in combo]))
        rows.append({"lines": "+".join(combo), "observed": observed, "expected_indep": expected,
                     "is_target": set(combo) == set(target)})
    return pd.DataFrame(rows)
