#!/usr/bin/env python
"""Figure 2 (Brief 4): do intermediate-specific regions combine MEL and AP-1 motifs (H3)?

 1. JASPAR matrices by TF name -> families               motif_ids_used.tsv
 2. One FIMO scan of all consensus peaks (cached)        data/processed/fimo_hits.tsv.gz
 3. Region sets (rules in fig2/regions.py) + GC-matched backgrounds, N = 2000
 4. Co-occurrence (SOXE or MITF/TFE) AND AP-1, Fisher tests, bootstrap CIs, BH
 5. Leave-one-line-out: 10 folds (all lines, then each line dropped; log2 + QN redone on the
    remaining 8 lines, threshold t and the INT set recomputed as in Figure 1)
 6. Distance between nearest MEL-motif and AP-1 hits
 Sensitivity: N = 1000 and 5000.

Usage: python scripts/run_fig2.py [--jobs 16] [--rescan]
"""

from __future__ import annotations

import argparse
import sys

import numpy as np
import pandas as pd

from melgrammar import paths, provenance
from melgrammar.fig1 import analysis, normalise
from melgrammar.fig2 import figure, motifs, regions, scan, stats

STAGE = "fig2_cooccurrence"
FOLD_ALL = "all lines"


def load_bed() -> pd.DataFrame:
    return pd.read_csv(paths.cfg_path("processed") / "consensus_peaks.bed", sep="\t", header=None,
                       names=["chrom", "start", "end", "peak_id", "score", "sample"])


def do_scan(run, A, bed, sel, jobs, rescan) -> tuple[pd.DataFrame, pd.Series]:
    proc = paths.cfg_path("processed")
    fa, bed4 = proc / "consensus_peaks.fa", proc / "consensus_peaks.bed4"
    bg, hits_gz = proc / "consensus_markov.bg", proc / "fimo_hits.tsv.gz"
    meme = paths.p(paths.config()["references"]["jaspar_meme"]["path"])
    if rescan or not fa.exists():
        bed[["chrom", "start", "end", "peak_id"]].to_csv(bed4, sep="\t", header=False, index=False)
        scan.write_fasta(bed4, paths.cfg_path("hg38_fa"), fa)
    seqs = scan.read_fasta(fa)
    gc = scan.gc_fraction(seqs).reindex(bed["peak_id"])
    if rescan or not hits_gz.exists():
        scan.markov_background(fa, bg, A["markov_order"])
        run.log(f"FIMO: {len(seqs):,} regions x {len(sel)} matrices, p < {A['fimo_thresh']}, {jobs} chunks")
        n = scan.run_fimo(fa, meme, sel["motif_id"].tolist(), bg, A["fimo_thresh"], hits_gz, jobs)
        run.log(f"FIMO done: {n:,} hits")
    else:
        run.log(f"using cached {hits_gz.relative_to(paths.ROOT)} (pass --rescan to redo)")
    return scan.read_hits(hits_gz), gc


def build_sets(X, lines, int_mask, gc, edges, n, seed):
    """Region sets + one GC-matched background per set."""
    mel, inter, mes = lines
    sets = regions.define_sets(X, mel, inter, mes, int_mask, n)
    union = pd.Index(np.unique(np.concatenate([s.to_numpy() for s in sets.values()])))
    rng = np.random.default_rng(seed)
    bgs = {k: regions.gc_matched_background(gc, v, union, n, edges, rng) if len(v) else pd.Index([])
           for k, v in sets.items()}
    return sets, bgs


def cooc_table(P, sets, bgs, B, seed) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    for s in regions.SETS:
        x = P.loc[sets[s], "MEL+AP-1"].to_numpy()
        b = P.loc[bgs[s], "MEL+AP-1"].to_numpy()
        lo, hi = stats.bootstrap_ci(x, B, rng)
        blo, bhi = stats.bootstrap_ci(b, B, rng)
        rows.append({"set": s, "n": len(x), "frac": x.mean() if len(x) else np.nan, "lo": lo, "hi": hi,
                     "bg_frac": b.mean() if len(b) else np.nan, "bg_lo": blo, "bg_hi": bhi})
    return pd.DataFrame(rows)


def tests(P, sets, bgs) -> pd.DataFrame:
    """Every family (and MEL+AP-1) x set vs its background, plus INT vs MEL and INT vs MES."""
    rows = []
    for col in P.columns:
        for s in regions.SETS:
            if not len(sets[s]):
                continue
            a, b = P.loc[sets[s], col].to_numpy(), P.loc[bgs[s], col].to_numpy()
            orr, p = stats.fisher(a, b)
            rows.append({"feature": col, "comparison": f"{s} vs bg", "rate_a": a.mean(), "rate_b": b.mean(),
                         "odds_ratio": orr, "p": p})
        for other in ("MEL", "MES"):
            if len(sets["INT"]):
                a, b = P.loc[sets["INT"], col].to_numpy(), P.loc[sets[other], col].to_numpy()
                orr, p = stats.fisher(a, b)
                rows.append({"feature": col, "comparison": f"INT vs {other}", "rate_a": a.mean(),
                             "rate_b": b.mean(), "odds_ratio": orr, "p": p})
    df = pd.DataFrame(rows)
    df["q_bh"] = stats.bh(df["p"])
    return df


def fold_lines(drop: str | None, cfg) -> tuple[list[str], list[str], list[str]]:
    return tuple([c for c in cfg["states"][k] if c != drop]
                 for k in ("melanocyte_like", "intermediate", "mesenchymal_like"))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--rescan", action="store_true")
    args = ap.parse_args()

    run = provenance.start(STAGE)
    cfg, A = paths.config(), paths.config()["analysis"]
    outdir = paths.results_dir(STAGE)
    (outdir / "region_sets").mkdir(exist_ok=True)
    N, B, seed = A["region_set_n"], A["bootstrap"], A["seed"]
    summary: dict = {}

    # 1. motifs
    meme = paths.p(cfg["references"]["jaspar_meme"]["path"])
    print("JASPAR matrices selected:")
    sel = motifs.select(meme)
    sel.to_csv(outdir / "motif_ids_used.tsv", sep="\t", index=False)
    summary["n_matrices"] = sel["family"].value_counts().to_dict()
    missing = [f for f in motifs.FAMILIES if f not in set(sel["family"])]
    summary["families_missing"] = missing
    fam_of = dict(zip(sel["motif_id"], sel["family"]))

    # 2. scan
    bed = load_bed()
    hits, gc = do_scan(run, A, bed, sel, args.jobs, args.rescan)
    ids = pd.Index(bed["peak_id"])
    P = stats.presence(hits, fam_of, ids)
    edges = regions.gc_edges(gc, A["gc_bins"])
    print(f"hits: {len(hits):,}; regions with >=1 hit: {hits['peak_id'].nunique():,} / {len(ids):,}")
    print("genome-wide (all consensus peaks) family hit rates:\n" + P.mean().round(3).to_string())

    # 3-4. main analysis: all lines, log2 + QN (as in Figure 1), Figure 1's INT set
    qn = pd.read_csv(paths.cfg_path("processed") / "baseline_signal_log2_qn.tsv", sep="\t", index_col=0)
    log2 = pd.read_csv(paths.cfg_path("processed") / "baseline_signal_log2.tsv", sep="\t", index_col=0)
    int_bed = pd.read_csv(paths.results_dir("fig1_mixture") / "intermediate_specific_peaks.bed", sep="\t",
                          header=None, names=["chrom", "start", "end", "peak_id"])
    int_mask = qn.index.isin(int_bed["peak_id"])
    lines = fold_lines(None, cfg)
    sets, bgs = build_sets(qn, lines, int_mask, gc, edges, N, seed)
    for s in regions.SETS:
        bed.set_index("peak_id").loc[sets[s], ["chrom", "start", "end"]].reset_index() \
            [["chrom", "start", "end", "peak_id"]].to_csv(outdir / "region_sets" / f"{s}.bed", sep="\t",
                                                           header=False, index=False)
        bed.set_index("peak_id").loc[bgs[s], ["chrom", "start", "end"]].reset_index() \
            [["chrom", "start", "end", "peak_id"]].to_csv(outdir / "region_sets" / f"{s}_bg.bed", sep="\t",
                                                           header=False, index=False)
        print(f"set {s:10s} n={len(sets[s]):5d}  GC median {gc[sets[s]].median():.3f}  "
              f"bg n={len(bgs[s])} GC median {gc[bgs[s]].median():.3f}")
    if len(sets["INT"]) < N:
        print(f"NOTE: INT set has {len(sets['INT'])} peaks (< N = {N}); all are used")
    summary["set_sizes"] = {s: len(v) for s, v in sets.items()}

    hpr = pd.concat([P.loc[sets[s]].assign(set=s, gc=gc[sets[s]]) for s in regions.SETS] +
                    [P.loc[bgs[s]].assign(set=f"{s}_bg", gc=gc[bgs[s]]) for s in regions.SETS])
    hpr.index.name = "peak_id"
    hpr.astype({c: int for c in P.columns}).to_csv(outdir / "hits_per_region.tsv", sep="\t", float_format="%.4f")

    main_cooc = cooc_table(P, sets, bgs, B, seed)
    st = tests(P, sets, bgs)
    st.to_csv(outdir / "stats.tsv", sep="\t", index=False, float_format="%.4g")
    main_cooc.to_csv(outdir / "cooccurrence_main.tsv", sep="\t", index=False, float_format="%.4f")
    print("MEL-motif AND AP-1 co-occurrence (N = %d):\n%s" % (N, main_cooc.round(3).to_string(index=False)))
    print(st[st["feature"] == "MEL+AP-1"].round(4).to_string(index=False))

    # positive / negative controls
    rate = pd.DataFrame({s: P.loc[sets[s]].mean() for s in regions.SETS})
    print("family hit rate per set:\n" + rate.round(3).to_string())
    ctrl = {
        "SOXE_MEL>MES": bool(rate.loc["SOXE", "MEL"] > rate.loc["SOXE", "MES"]),
        "MITF/TFE_MEL>MES": bool(rate.loc["MITF/TFE", "MEL"] > rate.loc["MITF/TFE", "MES"]),
        "AP-1_MES>MEL": bool(rate.loc["AP-1", "MES"] > rate.loc["AP-1", "MEL"]),
        "TEAD_MES>MEL": bool(rate.loc["TEAD", "MES"] > rate.loc["TEAD", "MEL"]) if "TEAD" in rate.index else None,
    }
    ctcf = rate.loc["CTCF"].dropna()
    ctrl["CTCF_max/min"] = float(ctcf.max() / ctcf.min())
    ctrl["CTCF_within_1.5x"] = bool(ctrl["CTCF_max/min"] <= 1.5)
    print(f"controls: {ctrl}")
    summary["controls"] = ctrl
    rate.to_csv(outdir / "family_rates.tsv", sep="\t", float_format="%.4f")

    fam_rows = [f for f in rate.index]
    enrich = pd.DataFrame({s: np.log2((P.loc[sets[s]].mean() + 1e-3) / (P.loc[bgs[s]].mean() + 1e-3))
                           for s in regions.SETS if len(sets[s])}).loc[fam_rows]
    q = st[st["comparison"].str.endswith("vs bg")].assign(set=lambda d: d["comparison"].str.replace(" vs bg", "")) \
        .pivot(index="feature", columns="set", values="q_bh").loc[fam_rows, enrich.columns]

    # sensitivity to N
    sens = []
    for n in [N] + A["region_set_n_sensitivity"]:
        s_, b_ = build_sets(qn, lines, int_mask, gc, edges, n, seed)
        sens.append(cooc_table(P, s_, b_, B, seed).assign(N=n))
    sens = pd.concat(sens)
    sens.to_csv(outdir / "sensitivity_N.tsv", sep="\t", index=False, float_format="%.4f")
    print("N sensitivity:\n" + sens.pivot(index="N", columns="set", values="frac").round(3).to_string())

    # 5. leave-one-line-out
    fold_rows = []
    all_lines = sum(lines, [])
    for drop in [None] + all_lines:
        mel, inter, mes = fold_lines(drop, cfg)
        X = qn if drop is None else normalise.quantile_normalise(log2.drop(columns=drop))
        if drop is None:
            mask = int_mask
        else:
            res = analysis.run_h1(X, mel, inter, mes, A["residual_quantile"])
            mask = res.mask
        s_, b_ = build_sets(X, (mel, inter, mes), mask, gc, edges, N, seed)
        c = cooc_table(P, s_, b_, B, seed)
        label = FOLD_ALL if drop is None else f"-{drop}"
        fold_rows.append(c.assign(fold=label))
        f = dict(zip(c["set"], c["frac"]))
        run.log(f"fold {label}: INT n={len(s_['INT'])} frac MEL={f['MEL']:.3f} INT={f['INT']:.3f} "
                f"MES={f['MES']:.3f} INT-shared={f['INT-shared']:.3f}")
    folds_long = pd.concat(fold_rows)
    folds_long.to_csv(outdir / "lolo_folds.tsv", sep="\t", index=False, float_format="%.4f")
    folds = folds_long.pivot(index="fold", columns="set", values="frac") \
        .loc[[FOLD_ALL] + [f"-{d}" for d in all_lines], regions.SETS]
    h3_every_fold = bool(((folds["INT"] > folds["MEL"]) & (folds["INT"] > folds["MES"])).all())
    print("leave-one-line-out co-occurrence:\n" + folds.round(3).to_string())
    print(f"H3 criterion (INT > MEL and INT > MES in every fold): {h3_every_fold}")
    summary["h3_int_gt_both_every_fold"] = h3_every_fold
    summary["main_cooccurrence"] = main_cooc.set_index("set")[["n", "frac", "lo", "hi", "bg_frac"]] \
        .round(4).to_dict(orient="index")

    # 6. distances
    dist = {s: stats.nearest_distances(hits, fam_of, sets[s]) for s in ("MEL", "INT", "MES")}
    pd.concat({s: d for s, d in dist.items()}).rename_axis(["set", "peak_id"]).to_csv(
        outdir / "motif_distances.tsv", sep="\t")
    for s, d in dist.items():
        print(f"distance MEL-motif to AP-1, {s}: n={len(d)} median={d.median() if len(d) else np.nan:.0f} bp")
    figure.distance_plot(dist, outdir / "figS2_distance")

    enrich.to_csv(outdir / "enrichment_log2.tsv", sep="\t", float_format="%.4f")
    q.to_csv(outdir / "enrichment_q.tsv", sep="\t", float_format="%.4g")
    figure.save(figure.from_tables(outdir), outdir / "fig2")
    run.finish(summary)
    return 0


if __name__ == "__main__":
    sys.exit(main())
