"""Figure 2 panels and the supplementary distance plot."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from ..fig1.figure import save  # noqa: E402

SET_COLOURS = {"MEL": "#1f77b4", "INT": "#d62728", "MES": "#2ca02c", "INT-shared": "#9467bd"}


def fig2(main: pd.DataFrame, enrich: pd.DataFrame, qvals: pd.DataFrame, folds: pd.DataFrame) -> plt.Figure:
    """main: set, n, frac, lo, hi, bg_frac, bg_lo, bg_hi (MEL+AP-1);
    enrich/qvals: family x set; folds: fold x set fractions."""
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.8), gridspec_kw={"width_ratios": [1, 1.3, 1.4]})

    # A. co-occurrence fraction per set, with its GC-matched background
    x = np.arange(len(main))
    for i, r in main.reset_index(drop=True).iterrows():
        c = SET_COLOURS[r["set"]]
        ax[0].bar(i - 0.2, r["frac"], 0.4, color=c, yerr=[[r["frac"] - r["lo"]], [r["hi"] - r["frac"]]],
                  capsize=3)
        ax[0].bar(i + 0.2, r["bg_frac"], 0.4, color=c, alpha=0.3, hatch="//",
                  yerr=[[r["bg_frac"] - r["bg_lo"]], [r["bg_hi"] - r["bg_frac"]]], capsize=3)
    ax[0].set_xticks(x, [f"{s}\n(n={n})" for s, n in zip(main["set"], main["n"])])
    ax[0].set_ylabel("fraction with (SOXE or MITF/TFE) AND AP-1")
    ax[0].set_title("A  solid: set; hatched: GC-matched bg", loc="left")

    # B. log2 enrichment over GC-matched background, family x set
    lim = np.nanmax(np.abs(enrich.to_numpy()))
    im = ax[1].imshow(enrich.to_numpy(), cmap="RdBu_r", vmin=-lim, vmax=lim, aspect="auto")
    ax[1].set_xticks(range(enrich.shape[1]), enrich.columns)
    ax[1].set_yticks(range(enrich.shape[0]), enrich.index)
    for i in range(enrich.shape[0]):
        for j in range(enrich.shape[1]):
            q = qvals.iat[i, j]
            star = "***" if q < 0.001 else "**" if q < 0.01 else "*" if q < 0.05 else ""
            ax[1].text(j, i, f"{enrich.iat[i, j]:.2f}{star}", ha="center", va="center", fontsize=7)
    fig.colorbar(im, ax=ax[1], label="log2(set rate / background rate)")
    ax[1].set_title("B  family hit rate vs GC-matched background (BH q)", loc="left")

    # C. leave-one-line-out
    for s in folds.columns:
        ax[2].plot(range(len(folds)), folds[s], marker="o", color=SET_COLOURS[s], label=s)
    ax[2].set_xticks(range(len(folds)), folds.index, rotation=45, ha="right")
    ax[2].set_ylabel("fraction with MEL motif AND AP-1")
    ax[2].set_title("C  leave-one-line-out folds", loc="left")
    ax[2].legend(fontsize=8)

    fig.tight_layout()
    return fig


def from_tables(outdir: Path) -> plt.Figure:
    """Figure 2 from committed tables in results/fig2_cooccurrence/."""
    main = pd.read_csv(outdir / "cooccurrence_main.tsv", sep="\t")
    enrich = pd.read_csv(outdir / "enrichment_log2.tsv", sep="\t", index_col=0)
    q = pd.read_csv(outdir / "enrichment_q.tsv", sep="\t", index_col=0)
    long = pd.read_csv(outdir / "lolo_folds.tsv", sep="\t")
    order = list(dict.fromkeys(long["fold"]))
    folds = long.pivot(index="fold", columns="set", values="frac").loc[order, list(main["set"])]
    return fig2(main, enrich, q, folds)


def distance_plot(dist: dict[str, pd.Series], stem: Path) -> None:
    fig, ax = plt.subplots(figsize=(5, 3.8))
    for s, d in dist.items():
        if len(d):
            v = np.sort(d.to_numpy())
            ax.step(v, np.arange(1, len(v) + 1) / len(v), where="post", color=SET_COLOURS[s],
                    label=f"{s} (n={len(v)}, median {np.median(v):.0f} bp)")
    ax.set_xlabel("distance between nearest MEL-motif and AP-1 hits (bp)")
    ax.set_ylabel("cumulative fraction of regions")
    ax.legend(fontsize=7)
    fig.tight_layout()
    save(fig, stem)
