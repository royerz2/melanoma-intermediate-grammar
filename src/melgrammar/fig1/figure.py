"""Figure 1 panels and the supplementary correlation heatmap."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import seaborn as sns  # noqa: E402

STATE_COLOURS = {"melanocyte_like": "#1f77b4", "intermediate": "#d62728", "mesenchymal_like": "#2ca02c"}
STATE_SHORT = {"melanocyte_like": "MEL", "intermediate": "INT", "mesenchymal_like": "MES"}


def save(fig: plt.Figure, stem: Path) -> None:
    fig.savefig(stem.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(stem.with_suffix(".png"), dpi=200, bbox_inches="tight")
    plt.close(fig)


def panel_tables(observed: np.ndarray, fitted: np.ndarray, resid: dict[str, np.ndarray],
                 bins_2d: int = 80, bins_1d: int = 200) -> tuple[pd.DataFrame, pd.DataFrame]:
    """The binned data panels A and B draw, small enough to commit.

    A: 2-D histogram of (fitted, observed) for the mean intermediate profile.
    B: residual density per line on a shared grid.
    """
    lim = (min(fitted.min(), observed.min()), max(fitted.max(), observed.max()))
    H, xe, ye = np.histogram2d(fitted, observed, bins=bins_2d, range=[lim, lim])
    xc, yc = (xe[:-1] + xe[1:]) / 2, (ye[:-1] + ye[1:]) / 2
    ii, jj = np.nonzero(H)
    hist2d = pd.DataFrame({"fitted": xc[ii], "observed": yc[jj], "count": H[ii, jj].astype(int)})
    lo, hi = np.percentile(np.concatenate(list(resid.values())), [0.1, 99.9])
    edges = np.linspace(lo, hi, bins_1d + 1)
    dens = pd.DataFrame({line: np.histogram(r, bins=edges, density=True)[0] for line, r in resid.items()})
    dens.insert(0, "residual", (edges[:-1] + edges[1:]) / 2)
    return hist2d, dens


def from_tables(outdir: Path, state: dict[str, str], pure_lines: set[str],
                normalisation: str = "log2_qn", variant: str = "all_lines") -> plt.Figure:
    """Figure 1 from committed tables in results/fig1_mixture/."""
    hist2d = pd.read_csv(outdir / "fig1_panelA_hist2d.tsv", sep="\t")
    dens = pd.read_csv(outdir / "fig1_panelB_residual_density.tsv", sep="\t")
    null = pd.read_csv(outdir / f"triple_null_{normalisation}_{variant}.tsv", sep="\t")
    fits = pd.read_csv(outdir / "mixture_fits.tsv", sep="\t")
    m = fits[(fits["normalisation"] == normalisation) & (fits["variant"] == variant)
             & (fits["line"] == "INT_mean")].iloc[0]
    a, r2, t = m["a"], m["r2"], m["t"]

    fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))

    # A. observed vs fitted for the mean intermediate profile (2-D histogram, log colour)
    sc = ax[0].scatter(hist2d["fitted"], hist2d["observed"], c=np.log10(hist2d["count"]), s=6,
                       marker="s", cmap="viridis", linewidths=0)
    lim = [min(hist2d["fitted"].min(), hist2d["observed"].min()),
           max(hist2d["fitted"].max(), hist2d["observed"].max())]
    ax[0].plot(lim, lim, color="k", lw=0.8, ls="--")
    ax[0].set_xlabel("mixture fit  a·MEL + (1−a)·MES")
    ax[0].set_ylabel("observed INT (mean of 3 lines)")
    ax[0].set_title(f"A  a = {a:.3f},  R² = {r2:.3f}", loc="left")
    fig.colorbar(sc, ax=ax[0], label="log10 peaks per bin")

    # B. residual densities: held-out pure lines (dotted) vs intermediate lines (solid)
    for line in dens.columns[1:]:
        ls = "-" if state[line] == "intermediate" else ":"
        ax[1].plot(dens["residual"], dens[line].replace(0, np.nan), ls=ls, lw=1.3,
                   color=STATE_COLOURS[state[line]], label=f"{line} ({STATE_SHORT[state[line]]})")
    ax[1].axvline(t, color="k", lw=1)
    ax[1].set_yscale("log")
    ax[1].text(t, 2e-4, f" t = {t:.2f}", va="bottom")
    ax[1].set_xlabel("residual (observed − mixture fit)")
    ax[1].set_ylabel("density")
    ax[1].set_title("B  residuals; dotted = pure line held out", loc="left")
    ax[1].legend(fontsize=7, ncol=2, loc="lower left")

    # C. peaks above t in all three lines: intermediate triple vs every other triple
    other = null[~null["is_target"]].copy()
    other["pure"] = other["lines"].map(lambda s: set(s.split("+")) <= pure_lines)
    obs = int(null.loc[null["is_target"], "observed"].iloc[0])
    rng = np.random.default_rng(0)
    for is_pure, colour, lab in [(False, "grey", "triples incl. ≥1 INT line"),
                                 (True, "black", "pure-line triples")]:
        sub = other[other["pure"] == is_pure]
        ax[2].scatter(rng.uniform(-0.25, 0.25, len(sub)), sub["observed"], s=14, color=colour,
                      alpha=0.7, label=lab)
    ax[2].scatter([0], [obs], s=90, marker="D", color=STATE_COLOURS["intermediate"],
                  label=f"MM057+MM074+MM087 ({obs})", zorder=3)
    ax[2].set_xlim(-1, 1)
    ax[2].set_xticks([])
    ax[2].set_yscale("symlog", linthresh=10)
    ax[2].set_ylim(0, max(obs, other["observed"].max()) * 3)
    ax[2].set_ylabel("peaks with residual > t in all 3 lines")
    ax[2].set_title(f"C  intermediate triple vs {len(other)} other triples", loc="left")
    ax[2].legend(fontsize=7, loc="upper left")
    fig.tight_layout()
    return fig


def correlation_heatmap(X: pd.DataFrame, state: dict[str, str], stem: Path) -> pd.DataFrame:
    rho = X.corr(method="spearman")
    colours = [STATE_COLOURS[state[c]] for c in rho.columns]
    g = sns.clustermap(rho, cmap="mako", annot=True, fmt=".2f", row_colors=colours,
                       col_colors=colours, figsize=(7.5, 7))
    g.fig.suptitle("Spearman correlation, 9 baseline lines (log2 + QN)", y=1.02)
    g.savefig(stem.with_suffix(".pdf"), bbox_inches="tight")
    g.savefig(stem.with_suffix(".png"), dpi=200, bbox_inches="tight")
    plt.close(g.fig)
    return rho
