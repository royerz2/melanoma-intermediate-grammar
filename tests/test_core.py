"""Unit tests for logic where a silent bug would change a conclusion. Run: pytest -q"""

import numpy as np
import pandas as pd
import pytest

from melgrammar import locus
from melgrammar.fig1 import consensus, mixture, normalise


def test_mixture_recovers_a_and_matches_closed_form():
    rng = np.random.default_rng(1)
    mel, mes = rng.normal(5, 2, 5000), rng.normal(5, 2, 5000)
    y = 0.3 * mel + 0.7 * mes + rng.normal(0, 0.1, 5000)
    f = mixture.fit_mixture(y, mel, mes)
    d = mel - mes
    closed = np.clip(np.dot(y - mes, d) / np.dot(d, d), 0, 1)
    assert abs(f.a - 0.3) < 0.01 and abs(f.a - closed) < 1e-6
    assert np.allclose(f.resid, y - f.fitted)


def test_mixture_is_bounded():
    mel, mes = np.arange(10.0), np.zeros(10)
    assert mixture.fit_mixture(2 * mel, mel, mes).a == pytest.approx(1.0, abs=1e-6)


def test_heldout_excludes_the_line():
    X = pd.DataFrame({"A": [1.0, 2, 3], "B": [1.0, 2, 4], "C": [5.0, 6, 5], "D": [4.0, 6, 5]})
    fits = mixture.heldout_fits(X, ["A", "B"], ["C", "D"])
    # A held out: MEL reference is B alone
    ref = mixture.fit_mixture(X["A"].to_numpy(), X["B"].to_numpy(), X[["C", "D"]].mean(axis=1).to_numpy())
    assert fits["A"].a == pytest.approx(ref.a)


def test_triple_null_counts():
    r = {"a": np.array([2, 2, 0]), "b": np.array([2, 0, 2]), "c": np.array([2, 2, 2]),
         "d": np.array([0, 0, 0])}
    null = mixture.triple_null(r, ("a", "b", "c"), t=1)
    row = null[null["is_target"]].iloc[0]
    assert row["observed"] == 1
    assert row["expected_indep"] == pytest.approx(3 * (2 / 3) * (2 / 3) * 1)
    assert len(null) == 4


def test_quantile_normalise_equalises_distributions():
    rng = np.random.default_rng(0)
    X = pd.DataFrame({"x": rng.exponential(1, 1000), "y": rng.exponential(3, 1000)})
    Q = normalise.quantile_normalise(X)
    assert np.allclose(np.sort(Q["x"]), np.sort(Q["y"]))
    assert (Q["x"].rank() == X["x"].rank()).all()          # order preserved


def test_iterative_select_keeps_best_non_overlapping():
    df = pd.DataFrame({"chrom": ["chr1"] * 4, "start": [0, 100, 499, 1000],
                       "end": [500, 600, 999, 1500], "score": [1.0, 5.0, 3.0, 2.0]})
    kept = consensus.iterative_select(df, 500)
    assert sorted(kept["start"]) == [100, 1000]             # 100 beats 0 and 499 (overlap < 500)


def test_centre_resize_width():
    out = consensus.centre_resize(pd.DataFrame({"chrom": ["chr1"], "start": [1000], "end": [1301]}), 500)
    assert (out["end"] - out["start"]).iloc[0] == 500 and out["start"].iloc[0] == 900


def test_locus_guard_catches_10x_error():
    locus.assert_linc00518(10_428_375, 10_435_009)
    with pytest.raises(AssertionError):
        locus.assert_linc00518(104_350_000, 104_356_000)


def test_tss_minus_strand_is_end():
    assert locus.tss_1based(100, 200, "-") == 200
    assert locus.tss_1based(100, 200, "+") == 100
    prom = locus.promoter_bed(pd.DataFrame({"chrom": ["chr6"], "tss": [200], "gene_name": ["g"]}), 10)
    # 1-based base 200 is BED [199, 200); +/-10 bp -> [189, 210)
    assert prom.iloc[0][["start", "end"]].tolist() == [189, 210]


def test_qn_project_reproduces_qn_for_existing_values():
    from melgrammar.fig3 import quant
    rng = np.random.default_rng(2)
    raw = pd.DataFrame({"a": rng.exponential(1, 500), "b": rng.exponential(4, 500)})
    log2 = normalise.log2p1(raw)
    qn = normalise.quantile_normalise(log2)
    proj = quant.qn_project(raw.iloc[[10, 200]], log2, qn)
    # max of a sample maps to the reference max; ordinary points land within one QN step
    top = quant.qn_project(raw.loc[[raw["a"].idxmax()]], log2, qn)
    assert top["a"].iloc[0] == pytest.approx(qn["a"].max())
    step = np.diff(np.sort(qn["a"])).max()
    assert np.allclose(proj, qn.iloc[[10, 200]], atol=step)


def test_fold_change_zero_hour_is_one():
    from melgrammar.fig3 import quant
    s = pd.DataFrame({"sample_id": ["x0", "x24", "y0", "y24"], "culture": ["X", "X", "Y", "Y"],
                      "timepoint_h": ["0", "24", "0", "24"]})
    kd = pd.DataFrame({"x0": [1.0, 0.0], "x24": [0.5, 0.0], "y0": [2.0, 1.0], "y24": [4.0, 1.0]})
    fc = quant.fold_change(kd, s, 0.1)
    assert list(fc.columns) == ["X_0h", "X_24h", "Y_0h", "Y_24h"]
    assert np.allclose(fc[["X_0h", "Y_0h"]], 1.0)
    assert fc.loc[0, "X_24h"] == pytest.approx(0.6 / 1.1)
