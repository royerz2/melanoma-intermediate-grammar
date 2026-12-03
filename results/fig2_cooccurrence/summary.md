# Figure 2: do intermediate-specific regions combine MEL and AP-1 motifs? (H3)

Source: VSC job 63045138 (wice, commit de28227), `run_info.txt`, `stats.tsv`,
`lolo_folds.tsv`, `enrichment_log2.tsv`, `enrichment_q.tsv`, `sensitivity_N.tsv`.

The scan behaves as expected on the pure states (fraction of regions with a hit, MEL-specific
vs MES-specific): SOXE 0.098 vs 0.045 and MITF/TFE 0.175 vs 0.068, while AP-1 (0.407 vs
0.834) and TEAD (0.156 vs 0.239) go the other way. CTCF, the state-independent control, varies 1.55-fold
across sets, slightly over the 1.5-fold criterion (lowest in the intermediate set, 0.327).
A MEL motif (SOXE or MITF/TFE) and an AP-1 motif co-occur in 10.9% of the 642
intermediate-specific regions (95% CI 8.4–13.1%), 11.3% of MEL-specific, 9.7% of
MES-specific and 11.3% of intermediate-shared regions. The intermediate set does not differ
from the MEL set (odds ratio 0.97, p = 0.89) or the MES set (1.15, p = 0.36), and is not
enriched over its GC-matched background (8.7%; BH q = 0.14), whereas the MEL, MES and
intermediate-shared sets all are (q ≤ 0.002). Leaving out one line at a time, the
intermediate set beats both pure sets in 4 of the 9 folds (without MM011, MM031, MM057 or
MM087), not in the other 5, and not in the all-lines analysis (H3 required all 9); its size ranges from
393 to 2,000 regions across folds. Against its background the intermediate set is enriched
for AP-1 (log2 0.53, q < 1e-4) and depleted of MITF/TFE (−0.71, q = 0.014) and RXR (−0.62,
q = 0.0003); SOXE (+0.33), NFAT (+0.16) and EGR (+0.29) are not significant, so the
NFATC2/RXRG/EGR3 signature reported for intermediate cells is not seen in these regions.
NFAT (+0.41, q = 0.0002) and EGR (+0.41, q = 0.0005) are enriched in the larger
intermediate-shared set (open in intermediate and MES lines), not in the intermediate-specific one.
Where both motifs occur, the nearest MEL-motif to AP-1 distance is similar in the MEL, INT
and MES sets (medians 92, 98 and 86 bp; 225, 70 and 193 regions).

Verdict: H3 is rejected. The regions that distinguish intermediate lines look like
AP-1-driven, MITF-depleted regions, not a new combination of MEL and AP-1 sites.

Limitations: the intermediate set has 642 regions (N = 2,000 for the others), so its CI is
about twice as wide; the AP-1 family has 30 JASPAR matrices, which inflates its absolute
hit rate (hence comparisons only between sets and against GC-matched backgrounds).
