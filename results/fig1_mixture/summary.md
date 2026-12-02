# Figure 1: is intermediate accessibility a MEL/MES mixture? (H1)

Source: VSC job 63045137 (wice, commit de28227), `run_info.txt`, `mixture_fits.tsv`,
`triple_null_*.tsv`, `intermediate_specific_overlap.tsv`.

Over 473,151 consensus peaks (log2 + quantile normalisation), the mean intermediate profile
is fitted best by 0.825 × MEL + 0.175 × MES (R² = 0.779); the unconstrained fit gives
intercept 0.010 and coefficients 0.794 (MEL) and 0.154 (MES), so the convex model is not
forcing a bad fit. Line by line, the intermediates fit the mixture about as well as a MEL
line fits a reference that excludes it: R² 0.59–0.73 for MM057, MM074 and MM087 against
0.50–0.71 for held-out MM001, MM011 and MM031, and 5,884–9,538 peaks above the threshold
(t = 0.618, the 99th percentile of held-out pure-line residuals, written before any
intermediate line was scored) against 5,247–10,991. What sets the intermediates apart is
that their excess is shared: 642 peaks exceed t in all three lines, against 1.6 expected if
the lines were independent and at most 19 for any triple of pure lines, and the
intermediate triple ranks first of all 84 triples (p = 1/84 = 0.012). The competitors are
not pure-line triples but two intermediates plus MM011 (627 peaks for MM011 + MM057 +
MM087), and 34% of the 642 peaks also exceed t in held-out MM011 (2.3% of all peaks do),
17% in MM031, and under 5% in each MES line. The ranking is not robust to normalisation:
without quantile normalisation the intermediate triple has 631 peaks and ranks second,
behind MM011 + MM057 + MM074 (724; p = 0.024); without MM099 it keeps first place (688 vs
658; p = 0.018), and without both it is second again (1,336 vs 1,436 for MM011 + MM057 +
MM074; p = 0.036).

Verdict: H1 is not rejected. Most intermediate accessibility is a MEL-leaning mixture, and
the small shared excess (0.14% of peaks) is not "low in both MEL and MES": a third of it is
also open in MM011, so it looks like a programme shared by the intermediates and part of
the melanocytic group rather than an intermediate-only grammar. Figure 2 asks whether these
642 regions carry a distinct motif combination.

Checks: 0 consensus peaks overlap the blacklist; Spearman within MEL 0.529,
within MES 0.733, MEL–MES 0.308; promoter signal TYR and MLANA MEL > MES, AXL MES > MEL
(`marker_promoters.tsv`). Limitations: one sample per culture; peaks are midpoint-centred
because the hub peak files carry no summits.
