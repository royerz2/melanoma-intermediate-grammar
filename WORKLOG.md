# Work log

Dated, append-only record of what was run, where, at which commit, and what came out.
Numbers here are copied from command output, never written from expectation. Newest entry
at the bottom. Hosts: `rig` = minderbroedersserver (Ubuntu 26.04, 16 cores, 30 GB RAM,
RTX 5060 Ti), `vsc` = KU Leuven Tier-2, `laptop` = M2 MacBook.

## 2026-12-01 — Brief 1: scaffold, environment

- Checked the track hub before writing `config/samples.tsv`: `hg38/trackDB.txt` lists the
  9 baseline bigWigs `bw/{MM}_BL.bw` and 8 `bw/SOX10_KD/{MM}_SOX10_KD_{t}h.RIP_norm.bw`;
  `culture_cohort` labels are MM001/MM011/MM031 = melanocyte_like, MM057/MM074/MM087 =
  intermediate, MM029/MM047/MM099 = mesenchymal_like. Directory listings of `hg38/bb/` and
  `hg38/bb/SOX10_KD/` contain the `.bb` and `.filt.bed` files named in samples.tsv.
- HEAD-checked all 5 reference URLs (HTTP 200). GENCODE v48 MD5SUMS lists
  `gencode.v48.basic.annotation.gtf.gz` = `a8ac6cd463006654d253fd8cb29d1913`.
- rig: `/mnt/nvme` is NTFS (ntfs3); Miniforge install there failed on symlink creation.
  Installed Miniforge (mamba 2.9.0, conda 26.9.4) in `~/miniforge3` on ext4 instead; repo at
  `~/melanoma-intermediate-grammar`.
- rig: `mamba env create -f environment.yml` succeeded first time. Smoke test: `ok`, FIMO
  5.5.9, bedtools v2.31.1, samtools 1.23; bigWigAverageOverBed, bigBedToBed, pyGenomeTracks,
  fasta-get-markov on PATH. `environment.lock.yml` exported (linux-64, --no-builds).
- VSC: not yet checked. `scripts/vsc_check.sh` must be run by the user on a login node and
  `config/vsc.env` filled from it (no VSC login from this session).
- Deviation from Brief 1: cluster/partition are not edited into each Slurm script; they are
  passed by `scripts/submit.sh` from `config/vsc.env` (`#SBATCH` lines cannot read variables).

## 2026-12-01 — Brief 2: download, checksums, inspection

- rig: `python scripts/download.py --dry-run`: 56 targets, 3.20 GB (GENCODE size unknown:
  EBI returns no Content-Length on HEAD).
- rig: first full download (git 2308d4b + uncommitted download.py): all 56 files fetched
  (one UCSC TLS drop on hg38.fa.gz at 716 MB, resumed by the retry loop), then crashed
  writing the manifest: `'path' is both an index level and a column label` (pandas 3.1).
  Fixed in download.py; manifest not yet written, so checksums still to be recorded.
- Hub peak files are BED3: `MM001_BL_peaks.filt.bed` and `MM001_BL_peaks.bb` (bigBedToBed)
  both have 155,438 rows x 3 columns, no summit, no score. Consequences for Brief 3: peaks
  are midpoint-centred; the Corces iterative selection ranks windows by their own sample's
  mean bigWig signal (score per million) instead of MACS2 significance.
- GENCODE v48: `ENST00000496285` is absent from `gencode.v48.basic.annotation.gtf.gz` (0
  matches). It is LINC00518-206 in the comprehensive `gencode.v48.annotation.gtf.gz`:
  chr6:10,429,255-10,435,017 (-), exons 10,434,513-10,435,017 / 10,434,248-10,434,426 /
  10,429,255-10,430,313. The brief's locus chr6:10,428,375-10,435,009 differs (TSS 8 bp,
  3' end 880 bp). Decision: GTF is authoritative; config locus set to the v48 coordinates;
  comprehensive GTF added as a 6th reference (manifest now 57 rows, not 56).
- ORF chr6:10,434,515-10,434,542 is 28 nt inclusive while described as 27 nt; run_fig3.py
  now translates both readings from hg38 and prints which encodes LLMRPLRIK.
- GSE134432 has `GSE134432_bulkRNASeq_SOX10KD_normalized_counts.tsv.gz` (genes x 12: NTC vs
  SOX10KD at 72 h for MM001, MM011, MM031, MM057, MM074, MM087; LINC00518 row present).
  Added as an opt-in download (`--only extra`) for the optional Figure 3 RNA panel.
- Environment: unpinned solve gave pyGenomeTracks 3.3 (2020) with matplotlib 3.10; pinned
  `pygenometracks>=3.9` (resolves 3.9 + matplotlib 3.8.4). Commit fa7bb45.

## 2026-12-01 — Brief 3: debug run on the rig (not the reported result)

Run before checksums were recorded, to find bugs. Parameters were fixed in config.yaml
before this run and were not changed after it. Key numbers (to be confirmed by the VSC run):
- Consensus: 473,151 peaks, all 500 bp, 0 blacklist overlaps (inside 50k-500k, near the top:
  ~155k peaks per sample, no replicate filter; median mean0 per peak 0.03-0.06).
- Spearman (log2+QN): mean within MEL 0.529, within MES 0.733, MEL-MES 0.308.
- Marker promoters (raw mean0, state means): TYR MEL 0.313 / INT 0.427 / MES 0.043;
  MLANA 0.275 / 0.175 / 0.009; AXL 0.044 / 0.082 / 1.194. Check PASS.
- H1, log2+QN, all lines: t = 0.618; INT mean a = 0.825, R2 = 0.779; 642 peaks above t in
  all 3 INT lines vs 1.6 expected under independence; other 83 triples median 4, max 627
  (MM011+MM057+MM087); empirical p = 0.012 (INT triple ranks first).
  log2 without QN: INT triple 631, but MM011+MM057+MM074 = 724 (INT triple ranks second).
  No MM099: 688 vs max 658 (QN). Single-line fits: INT R2 0.59-0.73 vs held-out MEL
  0.50-0.71; peaks above t per INT line 5.9k-9.5k vs held-out MEL 5.2k-11.0k.
- Reading: the excess is shared across INT lines, and comparably shared between two INT
  lines and MM011. Added descriptive outputs (overlap of the INT set with each held-out
  pure line's excess; max over pure-only triples) to make this explicit. No threshold changed.
- SOX10-KD QC (20k random consensus peaks): median mean0 at 0 h 0.055 (MM057) / 0.060
  (MM087) vs 0.18-0.28 at 24-72 h; 99th percentile ~4.5-5.4 at every time point. The 0 h
  libraries have lower background. Set `kd_pseudocount: 1.0` and added a second genome-wide
  comparator (peaks >= 90th percentile of 0 h signal) before computing any locus fold change.

## 2026-12-01 — Decision: production runs on the VSC

User decision: run Briefs 2-5 on the VSC rather than the rig. Code pushed; the VSC runs
are the reported results. Figure 2 and Figure 3 have not completed a run anywhere yet.

## 2026-12-01/02 — VSC setup (tier2-p-login-1, user vsc39629)

- First attempt: commands pasted line by line without the setup step; Miniforge and the
  env did not exist, every command failed, nothing was submitted. Added
  `scripts/vsc_setup.sh` (set -e, idempotent).
- `vsc_setup.sh` run 1: Miniforge installed in `$VSC_DATA/miniforge3`; env creation failed
  with `mamba: command not found` (conda.sh only puts conda on PATH). Fixed (390afc9).
- Run 2: mamba solved the env (402 packages, 519 MB) then failed in the transaction with
  `St12system_error: Resource temporarily unavailable` (login-node per-user thread cap);
  SSH session was dropped. Switched to conda (libmamba solver) with
  `CONDA_FETCH_THREADS=2`; script now rebuilds an env that does not import; run with nohup
  (de0aec3).

## 2026-12-02 — rig test runs of Briefs 2, 3, 5 (git 17ab5a1 + fixes below)

- Download pass 2: 57 targets, gencode.v48.annotation.gtf.gz fetched; publisher MD5 OK for
  both GENCODE files; 57 sha256 recorded; 17 .bb converted; hg38.fa indexed (455 seqs).
  `--only extra`: 1 recorded (58 rows). Pass 3: `57 verified, 0 recorded, 0 MISMATCHED`.
- inspect_inputs: all 17 bigWigs chr6 = 170,805,979 (hg38). Baseline peak widths
  149-2,244 bp, median 225-287, 95th pct <= 736: midpoint 500 bp windows cover most peaks.
- Figure 1 re-run reproduces the debug numbers exactly (642 peaks, t = 0.618). New outputs:
  max over the 20 pure-only triples = 19 (QN) / 44 (no QN). Fraction of the 642 INT-specific
  peaks also above t in each held-out pure line: MM011 0.344 (all peaks: 0.023), MM031 0.170
  (0.011), MM001 0.039 (0.013), MM099 0.050, MM047 0.005, MM029 0.002.
- Figure 3 first complete run:
  - ENST00000496285.7 exons all inside chr6:10,429,255-10,435,017. ORF: both readings
    (28 nt as given, 27 nt from +1) translate to LLMRPLRIK on the minus strand.
  - Tracks render; gene model visible; 17 GTF transcripts in window.
  - Bug: "most MEL-accessible MITF TSS" chose MITF-A (ENST00000642352, chr3:69,739,482,
    MEL mean 0.700) over MITF-M (chr3:69,936,5xx, 0.257); MITF then did not close (0.91-1.11).
    MITF-M identified in the GTF as ENST00000394351 (CDS 1,257 nt = 419 aa, MANE Plus
    Clinical); now named in config.yaml `controls`. Re-run: MITF-M 72 h FC 0.419 (MM057),
    0.464 (MM087).
  - ACCEPTANCE CHECK FAILS for MLANA in MM087: 72 h FC 1.019 (MM057 0.884). TYR 0.721/0.693,
    PMEL 0.866/0.851 pass. MLANA promoter is barely accessible in MM087 at baseline (raw
    mean0 0.082, lowest of the INT lines) and GSE134432 RNA shows MLANA -3.37 log2 at 72 h in
    MM087, so the knockdown itself worked; the ATAC readout at that promoter is near
    background, where the 0 h background shift dominates. Reported to user, not hidden.
  - LINC00518 promoter 72 h FC 0.426 (MM057), 0.552 (MM087); percentile among all consensus
    peaks 1.5 / 2.4, among peaks accessible at 0 h 15.2 / 23.8. Peak chr6_10434611_10435111
    (over the TSS): 0.317 / 0.443, percentiles 0.6 / 1.3 (all), 6.3 / 13.0 (accessible).
  - RNA (GSE134432, 72 h log2 KD/NTC): LINC00518 -2.87 (MM057), -2.63 (MM087); range
    -0.70 to -3.17 across all 6 lines.
- Figure fixes: Figure 1 panel C y-limit clipped the INT triple; panel B label overlapped the
  legend. KD track height increased.

## 2026-12-02 — VSC setup complete (tier2-p-login-2, de0aec3)

- `vsc_setup.sh` with conda + 2 fetch threads succeeded: smoke test `ok`, FIMO 5.5.9,
  pyGenomeTracks 3.9, pytest 11 passed.
- `vsc_check.sh`: account lp_edu_comparativegenomics on wice and mindwell. course_I0U29a_4
  on wice only: 2026-12-08 13:00-17:00, nodes l33c20n[2,4],l33c22n1 (216 cores), partition
  batch. course_I0U29a_4_gpu on wice: 13:30-16:30, node k28g27, partition gpu_a100. (The
  brief said 14-16h.) Outbound HTTPS from the login node: hub.txt HTTP 200.
- Quota: $VSC_DATA 22.5 of 76.8 GB used; $VSC_HOME 2.2 of 3.1 GB.
- config/vsc.env: CLUSTER=wice, CPU_PARTITION=batch, GPU_PARTITION=gpu_a100.

## 2026-12-02 — rig test run of Brief 4 (Figure 2)

- Run 1 crashed after FIMO writing background BEDs (`KeyError: ['peak_id']`: the background
  index has no name). Fixed; run 2 used the cached scan.
- JASPAR: every family has >= 1 matrix (SOXE 2, MITF/TFE 2, AP-1 30, NFAT 1, RXR 2, EGR 1,
  TFAP2 3, TEAD 1, CTCF 3; 45 total).
- FIMO 473,151 regions x 45 matrices in 2 min 43 s on 16 chunks: 4,253,054 hits; 438,674
  regions with >= 1 hit. Genome-wide family rates: AP-1 0.479, CTCF 0.447, TFAP2 0.375.
- Sets: MEL/MES/INT-shared n = 2000; INT n = 642 (all of Figure 1's set). GC medians set vs
  bg: 0.496/0.496, 0.439/0.438, 0.522/0.522, 0.470/0.470.
- Positive controls pass: SOXE 0.098 MEL vs 0.044 MES; MITF/TFE 0.175 vs 0.068; AP-1 0.834
  MES vs 0.407 MEL; TEAD 0.239 vs 0.156. CTCF max/min across sets 1.55 (criterion ~1.5:
  marginal fail; INT 0.327 vs MES 0.508).
- MEL-motif AND AP-1: MEL 0.112 [0.098, 0.126] (bg 0.060), INT 0.109 [0.084, 0.131] (bg 0.086,
  q = 0.14), MES 0.096 (bg 0.067), INT-shared 0.113 (bg 0.073). INT vs MEL OR 0.97 p = 0.89;
  INT vs MES OR 1.15 p = 0.36. N sensitivity (1000/2000/5000): INT 0.109 throughout; MEL
  0.127/0.112/0.109; MES 0.093/0.096/0.092.
- Leave-one-line-out: INT > MEL and INT > MES in 5 of 10 folds; fails in all lines, -MM001,
  -MM074, -MM029, -MM047. [Miscounted: it is 4 of 10, -MM099 also fails; see VSC run 2.] INT set size per fold 393-2000 (-MM011: 1,615; -MM074: 2,000 cap).
  H3 criterion: False.
- INT set vs its background (log2, BH q): AP-1 +0.53 (***), MITF/TFE -0.71 (*), RXR -0.62
  (***), SOXE +0.33 (n.s.), NFAT +0.16 (n.s.), EGR +0.29 (n.s.).
- Distance nearest MEL-motif to AP-1 hit: medians MEL 92 bp (n = 225), INT 98 (70), MES 86 (193).

## 2026-12-02 — VSC production run 1 (wice, de28227)

- Jobs: 63045137 10_fig1 COMPLETED 00:02:30 (MaxRSS 2.28 GB); 63045138 20_fig2 COMPLETED
  00:05:58 (1.21 GB); 63045139 30_fig3 OUT_OF_MEMORY after 00:01:15 (4.44 GB in an 8 GB
  job): run_fig3.py hard-coded 8 concurrent bigWigAverageOverBed processes in a 2-CPU job.
- Fix: `--jobs` from SLURM_CPUS_PER_TASK; 30_fig3.slurm now 4 CPUs, 16 GB. rig check with
  --jobs 4: exit 0, 47 s, largest process 2.09 GB.
- A local VSC commit (faad5c7, not pushed) had author email "<your GitHub email>" (a
  placeholder from the instructions) and partial Figure 3 output; to be redone after the
  Figure 3 re-run.

## 2026-12-02 — VSC production run 2 and results (laptop, 7da9e1e)

- Jobs on wice: 63045137 10_fig1 and 63045138 20_fig2 (de28227, run 1 above); 63051864
  30_fig3 (b2c0fa8) COMPLETED 00:01:30, MaxRSS 398 MB. User committed results/ on the VSC
  as 7da9e1e and pushed.
- Inputs: fingerprint of config/manifest.tsv (sha256 of sorted path + sha256 columns) is
  30415336c1067484 on both the VSC (committed manifest) and the rig: identical downloads.
- Outputs: VSC run_info summaries match the rig for all three figures; rig and VSC
  lolo_folds.tsv identical. Numbers as in the rig entries above (642 peaks, t = 0.618,
  p = 0.012; MEL+AP-1 INT 0.109, q = 0.14; promoter 72 h FC 0.426 / 0.552).
- Correction: Figure 2 leave-one-line-out passes in 4 of 10 folds (-MM011, -MM031, -MM057,
  -MM087), not 5; the -MM099 fold has INT 0.1095 < MEL 0.1115. The rig entry was a miscount,
  not a different result. H3 criterion was False either way.
- Wrote results/fig{1,2,3}*/summary.md from the committed tables (each number re-read from
  the .tsv / run_info.txt before writing). Verdicts: H1 not rejected (shared INT excess of
  642 peaks, a third also open in MM011; ranks 2nd without QN); H3 rejected; H5 supported,
  with the MLANA/MM087 control failure and CTCF 1.55x stated.
- 7da9e1e carries author email "<your GitHub email>" (repo-local git config on the VSC);
  fixing it needs a force-push, left to the user.

## 2026-12-02 — submission notebook (rig, 4a862b6)

- notebooks/melanoma_intermediate_grammar.ipynb: 49 cells (22 code, each <= 30 lines and
  after a markdown cell). Redraws Figures 1-3 from committed tables via the from_tables()
  functions; tracks, Spearman clustermap and distance plot shown from committed PNGs
  (they need data/). Citations checked on PubMed (Atak 2021, Mauduit 2021, SCENIC+ 2023,
  CREsted 2026) plus Wouters 2020, Gambi 2022, Corces 2018.
- First execution failed in the import cell: matplotlib 3.8.4 calls
  IPython.core.pylabtools.backend2gui, removed in IPython 9. matplotlib cannot be upgraded
  (pyGenomeTracks 3.9 requires matplotlib < 3.9), so environment.yml pins ipython<9; rig env
  downgraded 9.19.1 -> 8.37.0 (+ decorator 5.3.2, pickleshare 0.7.5), lock file updated to
  match the rig env exactly. The VSC env needs the same downgrade.
- Second issue: report.show() relied on IPython's figure formatter, which is not registered
  under the Agg backend; figures now go through PNG bytes.
- Rig: `jupyter nbconvert --execute --inplace` on a clean checkout of 4a862b6: 4.0 s,
  0 errors, 6 images; header prints commit 4a862b6, matplotlib 3.8.4, pygenometracks 3.9,
  fimo 5.5.9. pytest 11 passed. Rig results from the de28227 runs backed up to
  ~/rig_backup_de28227 before the rig checkout was fast-forwarded to origin/main.
- Pending: "Restart kernel and run all" on VSC JupyterLab (Open OnDemand, kernel melgrammar),
  after `conda install -n melgrammar -c conda-forge "ipython<9"` there.
- VSC (user, 2 Dec): unset the repo-local user.email, pulled, installed ipython<9, ran
  "Restart kernel and run all" in JupyterLab: reported done. Output not seen here.
- config.yaml: comment on peak_width corrected (midpoint-, not summit-centred); no value changed.


## 2026-12-03 — notebook review (laptop + rig, 60aa1c3)

Read the notebook as an examiner would. Changes, no numbers changed:
- Figure 1: "how it could fail" now quotes the pre-registered H1 criterion (reproducible,
  high in all 3 INT, low in MEL and MES, beyond held-out lines) and checks each part: the
  642 set fails "low in MEL" (a third above t in MM011) and is only partly reproducible
  (2nd without QN). Before, the notebook paraphrased the criterion as a trio ranking.
- Figure 2: criterion stated as in the brief (INT > MEL and > MES in all 9 folds; the GC
  background comparison is extra). Fold count written as "4 of the 9 folds, and not with all
  lines" (was "4 of 10", which mixed the all-lines analysis in with the folds); same fix in README and
  fig2 summary.md. RXR depletion now set against the RXRG signature of Wouters 2020.
- Figure 3: "direct SOX10 target" removed; MITF RNA also falls (-2.35, -2.00 log2), so the
  knockdown cannot separate direct from MITF-mediated effects (also added to fig3
  summary.md). The MITF-A -> MITF-M control change after a test run is now disclosed.
- Limitations: no longer claims leave-one-line-out for every figure; says how each figure
  handles line identity. Note that AGENTS.md asks for 9-fold leave-one-line-out for every
  intermediate-state claim, which only Figure 2 has.
- Notebook header ignores changes under notebooks/ when marking -dirty (provenance.git_hash
  `ignore`); scripts unchanged.
- Rig: executed in place on a clean checkout of 60aa1c3: 0 errors, 6 images, pytest 11 passed.

## 2026-12-03 — Stage 4 step 0: GSE210745 inspection (rig, 1ffb5d4)

- Brief 7 step 0 moved before the oral at the user's request; no modelling.
- `python scripts/download.py --only extra`: 4 GSE210745 processed files downloaded,
  sha256 recorded (manifest 62 rows); GSE134432 file verified. Fragments not downloaded.
- `python scripts/inspect_gse210745.py` (7 s): cell metadata = 936 units over 9 lines (MM001
  148, MM011 106, MM029 44, MM031 64, MM047 100, MM057 94, MM074 152, MM087 112, MM099 116),
  one state per line (same labels as the hub). Accessibility 936 x 288,643 regions and
  expression 936 x 17,085 genes share the 936 IDs. Accessibility values all multiples of 0.2
  (67.7 % of non-zero values non-integer). Count matrix 5,509 barcodes x 360,300 regions in two
  groups (MMlines_7 3,531; MMlines_4 1,978), no line in any barcode name; all 288,643
  accessibility regions are in it. MM050, MM116 absent from the metadata.
- SCENIC+ methods (PMC10482700): the 936 are pseudo-multiome metacells (cells sampled per
  annotation label, RNA and imputed ATAC averaged); scATAC cells were assigned to lines with
  demuxlet on BAMs, and that assignment is not on GEO. MM050/MM116 states: not in the
  SCENIC+ or Atak 2021 main text (supplementary tables not checked).
- Verdict: per-cell line labels are not public. Recommended next: ask the authors for the
  scATAC demuxlet barcode -> line table. Inferring lines from accessibility is circular for
  this question. Report: results/stage4_crested/summary.md. Stopped as the brief asks.
- Notebook Section 8 updated with this outcome and the SCENIC+ "intermediate sub-state of
  MEL" statement.
