"""Figure 3 quantification panels."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from ..fig1.figure import STATE_COLOURS, STATE_SHORT, save  # noqa: E402

TIMES = [0, 24, 48, 72]
# Promoter controls for the knockdown. MEL: SOX10-dependent melanocytic genes, expected to
# close (MITF-M is added from config.yaml `controls`). MES: expected not to close, or to open.
MEL_CONTROLS = ["TYR", "MLANA", "PMEL"]
MES_CONTROLS = ["AXL", "SERPINE1"]


def quant_figure(long: pd.DataFrame, fc: pd.DataFrame, gw_q: pd.DataFrame, locus_regions: list[str],
                 mel_ctrl: list[str], mes_ctrl: list[str], rna: pd.DataFrame | None) -> plt.Figure:
    ncol = 4 if rna is not None else 3
    fig, ax = plt.subplots(1, ncol, figsize=(5 * ncol, 4.6))

    # A. baseline: one dot per line, grouped by region and state (n = 1 per line: no test)
    regs = locus_regions
    states = ["melanocyte_like", "intermediate", "mesenchymal_like"]
    for i, reg in enumerate(regs):
        for j, st in enumerate(states):
            v = long[(long["region"] == reg) & (long["state"] == st)]
            x = i + (j - 1) * 0.25
            ax[0].scatter(np.full(len(v), x), v["log2_qn"], color=STATE_COLOURS[st], s=22,
                          label=STATE_SHORT[st] if i == 0 else None)
            ax[0].hlines(v["log2_qn"].mean(), x - 0.1, x + 0.1, color=STATE_COLOURS[st])
    labels = ["promoter" if r.endswith("promoter") else f"peak {r.split('_')[1]}" for r in regs]
    ax[0].set_xticks(range(len(regs)), labels, rotation=45, ha="right", fontsize=7)
    ax[0].set_ylabel("accessibility (log2 + QN, Figure 1 scale)")
    ax[0].set_title("A  baseline, one dot per culture", loc="left")
    ax[0].legend(fontsize=8)

    # B. fold change vs 0 h, per knockdown line
    for k, line in enumerate(["MM057", "MM087"]):
        a = ax[1 + k]
        cols = [f"{line}_{t}h" for t in TIMES]
        a.fill_between(TIMES, gw_q.loc[0.05, cols], gw_q.loc[0.95, cols], color="grey", alpha=0.25,
                       label="genome-wide 5-95%")
        a.plot(TIMES, gw_q.loc[0.5, cols], color="grey", lw=1, ls="--", label="genome-wide median")
        for reg in regs:
            prom = reg.endswith("promoter")
            a.plot(TIMES, fc.loc[reg, cols], color="#d62728", lw=2.5 if prom else 0.8,
                   alpha=1 if prom else 0.6, label="LINC00518 promoter" if prom else None)
        for g in mel_ctrl:
            a.plot(TIMES, fc.loc[g, cols], color=STATE_COLOURS["melanocyte_like"], lw=1, marker=".",
                   label="MEL controls" if g == mel_ctrl[0] else None)
        for g in mes_ctrl:
            a.plot(TIMES, fc.loc[g, cols], color=STATE_COLOURS["mesenchymal_like"], lw=1, marker=".",
                   label="MES controls" if g == mes_ctrl[0] else None)
        a.axhline(1, color="k", lw=0.5)
        a.set_yscale("log", base=2)
        a.set_xticks(TIMES)
        a.set_xlabel("hours after SOX10 knockdown")
        a.set_ylabel("fold change vs 0 h (RIP_norm signal)")
        a.set_title(f"{'BC'[k]}  {line}; thin red = peaks in window", loc="left")
        if k == 0:
            a.legend(fontsize=7)

    # D. RNA-seq log2 fold change at 72 h (GSE134432)
    if rna is not None:
        a = ax[3]
        for j, line in enumerate(rna.columns):
            hl = line in ("MM057", "MM087")
            a.scatter(rna[line], np.arange(len(rna)) + (j - len(rna.columns) / 2) * 0.06, s=26 if hl else 12,
                      color="#d62728" if hl else "grey", label=("MM057/MM087" if line == "MM057" else
                                                                "other lines" if j == 0 else None))
        a.axvline(0, color="k", lw=0.5)
        a.set_yticks(range(len(rna)), rna.index)
        a.invert_yaxis()
        a.set_xlabel("RNA log2 fold change, SOX10-KD vs NTC, 72 h")
        a.set_title("D  GSE134432 bulk RNA-seq", loc="left")
        a.legend(fontsize=7)

    fig.tight_layout()
    return fig


def from_tables(outdir: Path, mel_ctrl: list[str], mes_ctrl: list[str]) -> plt.Figure:
    """Figure 3 quantification from committed tables in results/fig3_locus/."""
    long = pd.read_csv(outdir / "locus_signal.tsv", sep="\t")
    fc = pd.read_csv(outdir / "kd_foldchange.tsv", sep="\t", index_col=0)
    gw_q = pd.read_csv(outdir / "kd_genomewide_quantiles.tsv", sep="\t", index_col=0)
    rna_f = outdir / "rna_sox10kd_log2fc.tsv"
    rna = pd.read_csv(rna_f, sep="\t", index_col=0) if rna_f.exists() else None
    regions = list(dict.fromkeys(long["region"]))
    return quant_figure(long, fc, gw_q, regions, mel_ctrl, mes_ctrl, rna)
