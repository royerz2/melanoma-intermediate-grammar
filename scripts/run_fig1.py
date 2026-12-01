#!/usr/bin/env python
"""Figure 1 (Brief 3): is intermediate accessibility a convex mixture of MEL and MES?

Steps
 1. consensus peaks       -> data/processed/consensus_peaks.bed
 2. signal matrix         -> data/processed/baseline_signal_raw.tsv  (mean0, peaks x 9)
 3. log2(x+1), then QN    -> data/processed/baseline_signal_log2{,_qn}.tsv
 4-6. H1 test             -> threshold.txt (written before intermediates are scored),
                             mixture_fits.tsv, triple_null_*.tsv, intermediate_specific_peaks.bed
 7. variants: without QN, and without MM099 (batch)
plus sanity checks: 9x9 Spearman + clustermap, TYR/MLANA/AXL promoter signal.

Usage: python scripts/run_fig1.py [--jobs 8]
"""

from __future__ import annotations

import argparse
import sys

import numpy as np
import pandas as pd
import pybedtools

from melgrammar import locus, paths, provenance
from melgrammar.fig1 import analysis, consensus, figure, normalise, signal

STAGE = "fig1_mixture"


def build_consensus(run, A, sizes, blacklist, jobs) -> pd.DataFrame:
    bl = paths.baseline()
    pooled = []
    for _, row in bl.iterrows():
        w = consensus.centre_resize(consensus.read_bed3(row["peaks_path"]), A["peak_width"])
        n_in = len(w)
        w, dropped = consensus.filter_windows(w, A["canonical_chroms"], sizes, blacklist)
        w["score"] = consensus.score_per_million(w, row["signal_path"])
        w["sample"] = row["culture"]
        pooled.append(w)
        run.log(f"{row['culture']}: {n_in:,} peaks -> {len(w):,} windows after filters (dropped {dropped})")
    allw = pd.concat(pooled, ignore_index=True)
    sel = consensus.iterative_select(allw, A["peak_width"])
    sel = consensus.sort_bed(sel, A["canonical_chroms"])
    sel.insert(3, "peak_id", consensus.peak_ids(sel))
    run.log(f"iterative selection: {len(allw):,} pooled windows -> {len(sel):,} consensus peaks")
    return sel


def check_consensus(bed: pd.DataFrame, blacklist) -> dict:
    widths = (bed["end"] - bed["start"]).unique().tolist()
    n_black = len(pybedtools.BedTool.from_dataframe(bed[["chrom", "start", "end"]])
                  .intersect(pybedtools.BedTool(str(blacklist)), u=True))
    contrib = bed["sample"].value_counts().to_dict()
    print(f"consensus peaks: {len(bed):,}; widths {widths}; blacklist overlaps {n_black}")
    print(f"  peaks contributed per sample (winner of overlap): {contrib}")
    if not 50_000 <= len(bed) <= 500_000:
        print(f"  WARNING: {len(bed):,} outside the expected 50k-500k range")
    assert widths == [500] and n_black == 0
    return {"n_consensus": len(bed), "blacklist_overlaps": n_black, "winner_counts": contrib}


def sanity_correlation(X: pd.DataFrame, state: dict, outdir) -> dict:
    rho = figure.correlation_heatmap(X, state, outdir / "figS1_spearman")
    rho.round(4).to_csv(outdir / "spearman_9x9.tsv", sep="\t")
    print("Spearman (log2 + QN):\n" + rho.round(3).to_string())
    groups = {s: [c for c in X.columns if state[c] == s] for s in set(state.values())}

    def mean_rho(g1, g2):
        vals = [rho.loc[a, b] for a in groups[g1] for b in groups[g2] if a != b]
        return float(np.mean(vals))

    within_mel = mean_rho("melanocyte_like", "melanocyte_like")
    within_mes = mean_rho("mesenchymal_like", "mesenchymal_like")
    mel_mes = mean_rho("melanocyte_like", "mesenchymal_like")
    print(f"mean rho within MEL {within_mel:.3f}, within MES {within_mes:.3f}, MEL-MES {mel_mes:.3f}")
    return {"rho_within_mel": within_mel, "rho_within_mes": within_mes, "rho_mel_mes": mel_mes,
            "mel_coherent": within_mel > mel_mes}


def marker_promoters(A, state, outdir) -> pd.DataFrame:
    """Raw hub signal (mean0) over TSS +/- 500 bp of TYR, MLANA (MEL) and AXL (MES).

    TSS from the Ensembl_canonical transcript in GENCODE v48 (GTF is 1-based; converted to
    BED in locus.promoter_bed). Raw signal is fine here: the check is MEL vs MES at one locus.
    """
    tss = locus.canonical_tss(["TYR", "MLANA", "AXL"])
    prom = locus.promoter_bed(tss, A["promoter_halfwidth"])
    bws = dict(zip(paths.baseline()["culture"], paths.baseline()["signal_path"]))
    M = signal.signal_matrix(bws, prom).T                          # lines x genes
    M.columns = prom["name"].tolist()
    long = M.reset_index().melt(id_vars="index", var_name="gene", value_name="mean0") \
        .rename(columns={"index": "line"})
    long["state"] = long["line"].map(state)
    summ = long.groupby(["gene", "state"])["mean0"].mean().unstack()
    print("Promoter signal (raw mean0, TSS +/- 500 bp):")
    print(tss[["gene_name", "transcript_id", "chrom", "strand", "tss"]].to_string(index=False))
    print(M.round(3).to_string())
    print(summ.round(3).to_string())
    long.to_csv(outdir / "marker_promoters.tsv", sep="\t", index=False)
    ok = (summ.loc["TYR", "melanocyte_like"] > summ.loc["TYR", "mesenchymal_like"]
          and summ.loc["MLANA", "melanocyte_like"] > summ.loc["MLANA", "mesenchymal_like"]
          and summ.loc["AXL", "mesenchymal_like"] > summ.loc["AXL", "melanocyte_like"])
    print(f"known biology check (TYR, MLANA MEL>MES; AXL MES>MEL): {'PASS' if ok else 'FAIL'}")
    return ok


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=8)
    args = ap.parse_args()

    run = provenance.start(STAGE)
    cfg, A = paths.config(), paths.config()["analysis"]
    outdir, proc = paths.results_dir(STAGE), paths.cfg_path("processed")
    proc.mkdir(parents=True, exist_ok=True)
    sizes = dict(pd.read_csv(paths.p(cfg["references"]["hg38_chrom_sizes"]["path"]), sep="\t",
                             header=None).values)
    blacklist = paths.p(cfg["references"]["blacklist"]["path"])
    state = paths.state_of()
    MEL, INT, MES = (cfg["states"][k] for k in ("melanocyte_like", "intermediate", "mesenchymal_like"))
    summary: dict = {}

    # 1. consensus peaks
    bed = build_consensus(run, A, sizes, blacklist, args.jobs)
    bed.to_csv(proc / "consensus_peaks.bed", sep="\t", header=False, index=False,
               float_format="%.4f")
    summary["consensus"] = check_consensus(bed, blacklist)

    # 2. signal matrix
    bws = dict(zip(paths.baseline()["culture"], paths.baseline()["signal_path"]))
    raw = signal.signal_matrix(bws, bed.rename(columns={"peak_id": "name"}), jobs=args.jobs)
    assert raw.shape == (len(bed), 9) and not raw.isna().any().any()
    raw.to_csv(proc / "baseline_signal_raw.tsv", sep="\t", float_format="%.5f")
    print(f"signal matrix: {raw.shape[0]:,} peaks x {raw.shape[1]} samples, NaN = 0")
    print(raw.describe().T[["mean", "50%", "max"]].round(3).to_string())

    # 3. normalisation
    log2 = normalise.log2p1(raw)
    qn = normalise.quantile_normalise(log2)
    log2.to_csv(proc / "baseline_signal_log2.tsv", sep="\t", float_format="%.5f")
    qn.to_csv(proc / "baseline_signal_log2_qn.tsv", sep="\t", float_format="%.5f")

    summary["correlation"] = sanity_correlation(qn, state, outdir)
    summary["known_biology_pass"] = bool(marker_promoters(A, state, outdir))

    # 4-7. H1 in four settings; the first is the main analysis.
    settings = [("log2_qn", "all_lines", qn, MES), ("log2", "all_lines", log2, MES),
                ("log2_qn", "no_MM099", qn.drop(columns="MM099"), [m for m in MES if m != "MM099"]),
                ("log2", "no_MM099", log2.drop(columns="MM099"), [m for m in MES if m != "MM099"])]
    tables, results = [], {}
    for norm, variant, X, mes in settings:
        key = f"{norm}/{variant}"

        def on_t(t, key=key):
            run.log(f"[{key}] threshold t = {t:.4f} fixed from held-out pure lines; "
                    f"intermediate residuals not yet computed")
            if key == "log2_qn/all_lines":
                (outdir / "threshold.txt").write_text(
                    f"{t:.6f}\n# {A['residual_quantile']} quantile of residuals pooled over the 6 "
                    f"held-out pure lines (log2 + QN, all lines). Written before intermediate "
                    f"residuals were computed; see run_info.txt events.\n")

        res = analysis.run_h1(X, MEL, INT, mes, A["residual_quantile"], on_threshold=on_t)
        run.log(f"[{key}] intermediate residuals computed")
        results[key] = res
        tables.append(analysis.fits_table(res, norm, variant))
        res.null.to_csv(outdir / f"triple_null_{norm}_{variant}.tsv", sep="\t", index=False,
                        float_format="%.3f")
        exp = float(res.null.loc[res.null["is_target"], "expected_indep"].iloc[0])
        nt = res.null[~res.null["is_target"]]
        other = nt["observed"]
        pure_only = nt[nt["lines"].map(lambda s: set(s.split("+")) <= set(MEL) | set(mes))]
        top = nt.sort_values("observed", ascending=False).iloc[0]
        summary[key] = {"t": res.t, "a_int_mean": res.inter_mean.a, "r2_int_mean": res.inter_mean.r2,
                        "observed": res.observed, "expected_indep": exp,
                        "other_subsets_median": float(other.median()), "other_subsets_max": int(other.max()),
                        "other_subsets_top": top["lines"], "n_other_subsets": int(len(other)),
                        "pure_only_subsets_max": int(pure_only["observed"].max()),
                        "n_pure_only_subsets": int(len(pure_only)), "empirical_p": res.empirical_p()}
        print(f"[{key}] t={res.t:.3f} a(INT mean)={res.inter_mean.a:.3f} R2={res.inter_mean.r2:.3f} "
              f"observed={res.observed} expected_indep={exp:.1f} other subsets: median "
              f"{other.median():.0f}, max {other.max()} ({top['lines']}) (n={len(other)}); "
              f"pure-only max {pure_only['observed'].max()} (n={len(pure_only)}); "
              f"empirical p={res.empirical_p():.3f}")

    fits = pd.concat(tables, ignore_index=True)
    fits.to_csv(outdir / "mixture_fits.tsv", sep="\t", index=False, float_format="%.4f")

    main_res = results["log2_qn/all_lines"]
    spec = bed.loc[main_res.mask, ["chrom", "start", "end", "peak_id"]]
    spec.to_csv(outdir / "intermediate_specific_peaks.bed", sep="\t", header=False, index=False)
    print(f"intermediate_specific_peaks.bed: {len(spec)} peaks")
    # Descriptive: are the intermediate-specific peaks also in excess in any held-out pure line?
    ov = pd.DataFrame({"line": list(main_res.pure),
                       "state": [state[l] for l in main_res.pure],
                       "frac_of_int_specific_above_t": [float((f.resid[main_res.mask] > main_res.t).mean())
                                                        for f in main_res.pure.values()],
                       "frac_of_all_peaks_above_t": [float((f.resid > main_res.t).mean())
                                                     for f in main_res.pure.values()]})
    ov.to_csv(outdir / "intermediate_specific_overlap.tsv", sep="\t", index=False, float_format="%.4f")
    print("INT-specific peaks also above t in held-out pure lines:\n" + ov.round(3).to_string(index=False))
    summary["int_specific_overlap_pure"] = dict(zip(ov["line"], ov["frac_of_int_specific_above_t"].round(4)))

    hist2d, dens = figure.panel_tables(qn[INT].mean(axis=1).to_numpy(), main_res.inter_mean.fitted,
                                       main_res.resid)
    hist2d.to_csv(outdir / "fig1_panelA_hist2d.tsv", sep="\t", index=False, float_format="%.4f")
    dens.to_csv(outdir / "fig1_panelB_residual_density.tsv", sep="\t", index=False, float_format="%.5g")
    figure.save(figure.from_tables(outdir, state, set(MEL) | set(MES)), outdir / "fig1")
    run.finish(summary)
    return 0


if __name__ == "__main__":
    sys.exit(main())
