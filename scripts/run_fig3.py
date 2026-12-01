#!/usr/bin/env python
"""Figure 3 (Brief 5): LINC00518 accessibility across states and over SOX10 knockdown (H5).

 0. Coordinate guard (the earlier 104,350,000 anchor was a 10x error) and GTF check of
    ENST00000496285's exons against chr6:10,428,375-10,435,009.
 1. pyGenomeTracks over chr6:10,415,000-10,450,000: genes, 9 baseline bigWigs (shared
    y-axis) + peaks, 8 SOX10-KD bigWigs (their own shared y-axis), ORF highlighted.
 2. Quantification: promoter (TSS +/- 500 bp) and consensus peaks in the window.
    Baseline on the Figure 1 log2 + QN scale; SOX10-KD as fold change vs 0 h, against the
    genome-wide distribution over consensus peaks and control promoters.
 3. Optional: GSE134432 bulk RNA-seq, NTC vs SOX10-KD at 72 h (if downloaded with --only extra).

Usage: python scripts/run_fig3.py
"""

from __future__ import annotations

import sys

import numpy as np
import pandas as pd
import pyfaidx

from melgrammar import locus, paths, provenance
from melgrammar.fig1 import signal
from melgrammar.fig1.figure import save
from melgrammar.fig3 import figure, quant, tracks

STAGE = "fig3_locus"
C = paths.config()["linc00518"]
locus.assert_linc00518(C["start"], C["end"])        # 10.40 Mb < locus < 10.46 Mb
locus.assert_linc00518(C["plot_start"], C["plot_end"])
LOC = locus.linc00518()

MEL_CONTROLS = ["TYR", "MLANA", "PMEL"]              # SOX10-dependent: expected to close
MES_CONTROLS = ["AXL", "SERPINE1"]                   # expected not to close, or to open
RNA_GENES = ["LINC00518", "SOX10", "MITF", "TYR", "MLANA", "PMEL", "AXL", "SERPINE1"]


def gtf_check(run) -> pd.Series:
    """ENST00000496285 from the comprehensive v48 GTF (it is not tagged 'basic')."""
    ex = locus.read_gtf({"transcript", "exon"}, {C["gene_name"]}, gtf_key="gencode_gtf_comprehensive")
    ex = ex[ex["transcript_id"].str.startswith(C["transcript_id"])]
    if ex.empty:
        raise SystemExit(f"{C['transcript_id']} not found in the comprehensive GTF")
    tx = ex[ex["feature"] == "transcript"].iloc[0]
    exons = ex[ex["feature"] == "exon"].sort_values("start")
    print(f"GTF {tx['transcript_id']} ({tx['gene_name']}) {tx['chrom']}:{tx['start']:,}-{tx['end']:,} "
          f"strand {tx['strand']} (GTF 1-based inclusive; BED start = {tx['start'] - 1:,})")
    print(exons[["exon_number", "chrom", "start", "end", "strand"]].to_string(index=False))
    inside = bool(((exons["start"] >= C["start"]) & (exons["end"] <= C["end"])
                   & (exons["chrom"] == C["chrom"])).all())
    print(f"all exons inside config locus {C['chrom']}:{C['start']:,}-{C['end']:,}: {inside}")
    assert inside and tx["strand"] == C["strand"]
    for s, e in zip(exons["start"], exons["end"]):
        locus.assert_linc00518(s, e)

    # ORF check against the genome: which reading of the configured coordinates encodes LLMRPLRIK?
    fa = pyfaidx.Fasta(str(paths.cfg_path("hg38_fa")))
    for label, s1 in [("as given (1-based)", C["orf_start"]), ("start + 1 (if given 0-based)", C["orf_start"] + 1)]:
        seq = fa[C["chrom"]][s1 - 1:C["orf_end"]].seq              # pyfaidx slice is 0-based half-open
        print(f"ORF {label}: {C['chrom']}:{s1:,}-{C['orf_end']:,} ({len(seq)} nt), minus-strand "
              f"translation {locus.translate(locus.revcomp(seq))}")
    run.log("GTF check passed")
    return tx


def regions(tx, bed, A) -> pd.DataFrame:
    """Promoter + consensus peaks in the plot window, as BED (0-based half-open)."""
    tss = locus.tss_1based(tx["start"], tx["end"], tx["strand"])   # minus strand: TSS = transcript END
    print(f"LINC00518 TSS (minus strand = transcript end): {C['chrom']}:{tss:,} (1-based)")
    prom = locus.promoter_bed(pd.DataFrame({"chrom": [C["chrom"]], "tss": [tss],
                                            "gene_name": ["LINC00518_promoter"]}), A["promoter_halfwidth"])
    w0, w1 = C["plot_start"] - 1, C["plot_end"]                     # browser -> BED
    pk = bed[(bed["chrom"] == C["chrom"]) & (bed["start"] < w1) & (bed["end"] > w0)]
    pk = pk.assign(name=pk["peak_id"])[["chrom", "start", "end", "name"]]
    out = pd.concat([prom, pk], ignore_index=True)
    print(f"locus regions: promoter + {len(pk)} consensus peaks in the window")
    return out


def control_promoters(A) -> pd.DataFrame:
    """TYR, MLANA, PMEL, AXL, SERPINE1 canonical TSS; MITF = the TSS most accessible in MEL."""
    tss = locus.canonical_tss(MEL_CONTROLS + MES_CONTROLS)
    prom = locus.promoter_bed(tss, A["promoter_halfwidth"])
    mitf = quant.mitf_promoter_candidates()
    mprom = locus.promoter_bed(mitf.assign(gene_name=[f"MITF_{t}" for t in mitf["transcript_id"]]),
                               A["promoter_halfwidth"]).drop_duplicates("name")
    bl = paths.baseline()
    mel = bl[bl["state"] == "melanocyte_like"]
    sig = signal.signal_matrix(dict(zip(mel["culture"], mel["signal_path"])), mprom).mean(axis=1)
    print("MITF TSS candidates (mean MEL raw signal, TSS +/- 500 bp):")
    print(pd.concat([mitf.set_index("transcript_id")["tss"],
                     sig.rename(lambda s: s.replace("MITF_", ""))], axis=1).round(3).to_string())
    best = sig.idxmax()
    print(f"MITF promoter used: {best}")
    return pd.concat([prom, mprom[mprom["name"] == best].assign(name="MITF")], ignore_index=True)


def main() -> int:
    run = provenance.start(STAGE)
    A = paths.config()["analysis"]
    outdir = paths.results_dir(STAGE)
    trk = paths.cfg_path("processed") / "fig3_tracks"
    trk.mkdir(parents=True, exist_ok=True)
    state = paths.state_of()
    S = paths.samples()
    bl = paths.baseline()
    kd = S[S["condition"] == "SOX10_KD"].reset_index(drop=True)
    summary: dict = {}

    tx = gtf_check(run)
    bed = pd.read_csv(paths.cfg_path("processed") / "consensus_peaks.bed", sep="\t", header=None,
                      names=["chrom", "start", "end", "peak_id", "score", "sample"])

    # 1. tracks
    w0, w1 = C["plot_start"] - 1, C["plot_end"]
    gtf_gz = paths.p(paths.config()["references"]["gencode_gtf"]["path"])
    n_gtf = tracks.subset_gtf(gtf_gz, C["chrom"], C["plot_start"], C["plot_end"], trk / "genes_window.gtf",
                              extra_gz=paths.p(paths.config()["references"]["gencode_gtf_comprehensive"]["path"]),
                              extra_transcript=C["transcript_id"])
    print(f"GTF lines in window: {n_gtf}")
    assert n_gtf > 0, "empty gene track: coordinates are wrong"
    (trk / "orf.bed").write_text(f"{C['chrom']}\t{C['orf_start'] - 1}\t{C['orf_end']}\tLLMRPLRIK\n")
    order = paths.config()["states"]
    base_tracks = []
    for st in ("melanocyte_like", "intermediate", "mesenchymal_like"):
        for c in order[st]:
            r = bl[bl["culture"] == c].iloc[0]
            pk = trk / f"{c}_peaks_window.bed"
            tracks.subset_bed(r["peaks_path"], C["chrom"], w0, w1, pk)
            base_tracks.append({"title": f"{c} ({tracks.STATE_SHORT[st]})", "bw": r["signal_path"],
                                "colour": tracks.STATE_COLOURS[st], "peaks": pk})
    kd_tracks = [{"title": f"{r['culture']} SOX10-KD {r['timepoint_h']}h", "bw": r["signal_path"],
                  "colour": tracks.KD_COLOURS[int(r["timepoint_h"])]} for _, r in kd.iterrows()]
    base_max = tracks.window_max([t["bw"] for t in base_tracks], C["chrom"], w0, w1)
    kd_max = tracks.window_max([t["bw"] for t in kd_tracks], C["chrom"], w0, w1)
    print(f"shared y-axis max: baseline {base_max} (hub_baseline units), SOX10-KD {kd_max} (RIP_norm units)")
    ini = outdir / "tracks.ini"
    tracks.write_ini(ini, trk / "genes_window.gtf", trk / "orf.bed", base_tracks, kd_tracks, base_max, kd_max)
    region = f"{C['chrom']}:{C['plot_start']}-{C['plot_end']}"
    for ext in ("pdf", "png"):
        tracks.render(ini, region, outdir / f"fig3_tracks.{ext}")
    run.log(f"tracks rendered for {region}")

    # 2a. baseline quantification on the Figure 1 scale
    loc_reg = regions(tx, bed, A)
    log2 = pd.read_csv(paths.cfg_path("processed") / "baseline_signal_log2.tsv", sep="\t", index_col=0)
    qn = pd.read_csv(paths.cfg_path("processed") / "baseline_signal_log2_qn.tsv", sep="\t", index_col=0)
    raw_loc = signal.signal_matrix(dict(zip(bl["culture"], bl["signal_path"])), loc_reg)
    base = quant.qn_project(raw_loc, log2, qn)
    long = base.reset_index().melt(id_vars="peak_id", var_name="line", value_name="log2_qn") \
        .rename(columns={"peak_id": "region"})
    long["state"] = long["line"].map(state)
    long["raw_mean0"] = raw_loc.reset_index().melt(id_vars="peak_id")["value"].to_numpy()
    long.to_csv(outdir / "locus_signal.tsv", sep="\t", index=False, float_format="%.4f")
    means = long.groupby(["region", "state"])["log2_qn"].mean().unstack()[list(order)]
    print("baseline log2+QN, per line:\n" + base.round(2).to_string())
    print("state means:\n" + means.round(2).to_string())
    prom = "LINC00518_promoter"
    summary["baseline_promoter_state_means"] = means.loc[prom].round(3).to_dict()

    # 2b. SOX10 knockdown
    ctrl = control_promoters(A)
    allreg = pd.concat([loc_reg, ctrl, bed.assign(name=bed["peak_id"])[["chrom", "start", "end", "name"]]],
                       ignore_index=True).drop_duplicates("name")
    kd_raw = signal.signal_matrix(dict(zip(kd["sample_id"], kd["signal_path"])), allreg, jobs=8)
    fc = quant.fold_change(kd_raw, kd, A["kd_pseudocount"])
    assert fc.shape[1] == 8 and np.allclose(fc.filter(like="_0h"), 1.0)
    named = list(loc_reg["name"]) + list(ctrl["name"])
    fc.loc[named].to_csv(outdir / "kd_foldchange.tsv", sep="\t", float_format="%.4f")
    gw = fc.loc[bed["peak_id"]]
    gw_q = gw.quantile([0.05, 0.25, 0.5, 0.75, 0.95])
    gw_q.to_csv(outdir / "kd_genomewide_quantiles.tsv", sep="\t", float_format="%.4f")
    print("fold change vs 0 h (locus + controls):\n" + fc.loc[named].round(3).to_string())
    print("genome-wide quantiles over consensus peaks:\n" + gw_q.round(3).to_string())

    # Percentile of the locus fold change at 72 h among (a) all consensus peaks and (b) peaks
    # accessible at 0 h; (b) matters because 0 h libraries have lower background (config.yaml).
    pct = []
    for line in ("MM057", "MM087"):
        col, base_col = f"{line}_72h", f"{line}_SOX10_KD_0h"
        b0 = kd_raw.loc[bed["peak_id"], base_col]
        acc = b0 >= b0.quantile(A["kd_accessible_quantile"])
        for reg in loc_reg["name"]:
            v = fc.loc[reg, col]
            pct.append({"region": reg, "line": line, "fc_72h": v,
                        "pct_all_peaks": float((gw[col] <= v).mean() * 100),
                        "pct_accessible_peaks": float((gw.loc[acc.to_numpy(), col] <= v).mean() * 100),
                        "n_accessible_peaks": int(acc.sum())})
    pct = pd.DataFrame(pct)
    pct.to_csv(outdir / "locus_percentile_72h.tsv", sep="\t", index=False, float_format="%.3f")
    print("locus fold change at 72 h, genome-wide percentile:\n" + pct.round(2).to_string(index=False))
    pp = pct[pct["region"] == prom].set_index("line")
    summary["promoter_fc_72h"] = {l: float(fc.loc[prom, f"{l}_72h"]) for l in ("MM057", "MM087")}
    summary["promoter_percentile_72h_all"] = pp["pct_all_peaks"].round(2).to_dict()
    summary["promoter_percentile_72h_accessible"] = pp["pct_accessible_peaks"].round(2).to_dict()

    mel_ok = {g: bool(all(fc.loc[g, f"{l}_72h"] < 1 for l in ("MM057", "MM087"))) for g in MEL_CONTROLS}
    print(f"positive controls decrease 0->72 h in both lines: {mel_ok}")
    summary["mel_controls_decrease"] = mel_ok
    if not all(mel_ok.values()):
        print("WARNING: a MEL control promoter does not close; check the KD time course before interpreting")

    # 3. optional RNA-seq panel
    rna = None
    rna_path = paths.p(paths.config()["extras"]["gse134432_sox10kd_rnaseq"]["path"])
    if rna_path.exists():
        counts = pd.read_csv(rna_path, sep="\t", index_col=0)
        lines = sorted({c.split("_")[0] for c in counts.columns})
        rna = pd.DataFrame({l: np.log2((counts[f"{l}_SOX10KD_72h"] + 1) / (counts[f"{l}_NTC_72h"] + 1))
                            for l in lines}).loc[RNA_GENES]
        rna.to_csv(outdir / "rna_sox10kd_log2fc.tsv", sep="\t", float_format="%.3f")
        print("GSE134432 RNA-seq log2((KD+1)/(NTC+1)) at 72 h:\n" + rna.round(2).to_string())
        summary["rna_linc00518_log2fc"] = rna.loc["LINC00518"].round(3).to_dict()
    else:
        print(f"RNA-seq panel skipped: {rna_path.relative_to(paths.ROOT)} not downloaded (--only extra)")

    save(figure.from_tables(outdir, MEL_CONTROLS + ["MITF"], MES_CONTROLS), outdir / "fig3_quant")
    run.finish(summary)
    return 0


if __name__ == "__main__":
    sys.exit(main())
