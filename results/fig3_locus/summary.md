# Figure 3: LINC00518 accessibility across states and after SOX10 knockdown (H5)

Source: VSC job 63051864 (wice, commit b2c0fa8; first attempt 63045139 was killed for
memory), `run_info.txt`, `locus_signal.tsv`, `kd_foldchange.tsv`,
`locus_percentile_72h.tsv`, `rna_sox10kd_log2fc.tsv`.

The locus was checked against GENCODE v48 rather than taken from the task brief:
ENST00000496285 (LINC00518-206) is in the comprehensive annotation only, at
chr6:10,429,255-10,435,017 on the minus strand (the brief had 10,428,375-10,435,009), all
exons lie inside that interval ("GTF check passed" in `run_info.txt`), and the ORF
coordinates translate to LLMRPLRIK from the hg38 sequence under both the 27- and 28-nt
readings (printed by the same code on the rig; WORKLOG, 2 Dec). At baseline the promoter (TSS ± 500 bp, on the Figure 1 log2 + QN scale)
averages 1.30 in MEL, 0.97 in intermediate and 0.25 in MES lines; with one sample per
culture these are shown as points and not tested. After SOX10 knockdown the promoter falls
to 0.43 (MM057) and 0.55 (MM087) of its 0 h signal by 72 h, which is in the bottom 1.5% and
2.4% of all consensus peaks, and in the bottom 15% and 24% of peaks that were accessible at
0 h; the peak over the TSS falls to 0.32 and 0.44 (bottom 6% and 13% of accessible peaks).
That is as strong as the MITF-M promoter (0.42, 0.46) and stronger than TYR (0.72, 0.69)
and PMEL (0.87, 0.85), while the MES controls AXL (1.21, 1.28) and SERPINE1 (1.28, 1.59)
open. One positive control fails: MLANA closes in MM057 (0.88) but not in MM087 (1.02). Its
promoter is near background in MM087 at baseline (raw signal 0.082), and the RNA-seq shows
MLANA mRNA down 3.4 log2 units in MM087, so we read this as a weak ATAC readout rather
than a failed knockdown. In the same RNA-seq (GSE134432, 72 h), LINC00518 falls by 2.87 and
2.63 log2 units in MM057 and MM087, and by 0.70 to 3.17 across all six lines tested.

Verdict: H5 is supported. LINC00518 is accessible in MEL and intermediate lines, low in MES,
and its promoter closes after SOX10 knockdown about as much as MITF-M's. Whether SOX10
acts directly or through MITF (whose RNA falls 2.4 and 2.0 log2) the knockdown cannot say.

Caveat: the 0 h knockdown libraries have lower background than 24-72 h (genome-wide median
fold change 1.08-1.15 at later times), which is why fold changes use a pseudocount of 1 and
are also ranked against peaks accessible at 0 h. Baseline and knockdown tracks are
normalised differently by the hub and are never compared on one axis.
