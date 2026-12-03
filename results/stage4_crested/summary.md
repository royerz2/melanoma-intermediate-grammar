# Stage 4, step 0: what GSE210745 provides

Source: `scripts/inspect_gse210745.py` on the rig (commit 1ffb5d4), `run_info.txt`; the four
processed GEO files (sha256 in `config/manifest.tsv`); methods of Bravo González-Blas et al.
2023 (SCENIC+, *Nat Methods*, doi:10.1038/s41592-023-01938-4), read on PubMed Central.

**What the files contain.** The cell metadata has 936 rows, which are not single cells. They
are the "936 pseudo-multiome cells" of SCENIC+ Fig. 4a: metacells built, per the methods, "by
sampling a predefined number of cells from each data modality within the same cell-type
annotation label and averaging the raw gene expression and imputed chromatin-accessibility
data". The region accessibility matrix (288,643 regions) and the expression matrix (17,085
genes) use exactly these 936 IDs. Their accessibility values all fall on multiples of 0.2
(67.7 % of non-zero values are not integers), consistent with averages over 5 cells. Each
metacell carries a line (9 lines, 44 to 152 metacells per line) and a state that is constant
within a line (MEL: MM001, MM011, MM031; INT: MM057, MM074, MM087; MES: MM029, MM047, MM099).
These are the same labels as the bulk hub. Because the RNA and the ATAC halves of a metacell
come from different cells, a metacell's expression cannot be used to assign a state to its
ATAC cells.

The fragment count matrix has real single cells: 5,509 barcodes x 360,300 regions, in two
groups (`MMlines_7`, 3,531 barcodes; `MMlines_4`, 1,978). Every region of the accessibility
matrix is among them. No column name, and no other public file, says which line a barcode
belongs to. The authors did assign them, with demuxlet on BAM files using genotypes from
bulk ATAC (SCENIC+ methods, "Cell line annotation of scATAC-seq and scRNA-seq cells"), but
that table is not on GEO. The group names fit the two 10x runs (run 1: 7 lines, MM050,
MM099, MM116, MM001, MM011, MM057, MM087; run 2: 4 lines, MM031, MM074, MM047, MM029). This
is an inference from the names; no file states it.

**MM050 and MM116** are in the run 1 fragments only. The SCENIC+ analysis uses nine lines,
and neither the SCENIC+ nor the Atak 2021 main text gives them a state. Supplementary tables
were not checked. Their labels are only needed if we use the fragments.

**Which of the brief's options this is.** Neither (a) nor (b) as written:
- (a') The labelled data are 936 metacells with state per line. That gives more units than
  bulk (9 samples) but the same 9 lines with the same state labels, so it does not separate
  state from line identity, the limitation Stage 4 was meant to remove.
- (b) The per-barcode line assignments exist (demuxlet output) but are unpublished. Asking
  the authors, who are in the Aerts lab, is the cheapest route to per-cell labels.
- (c) Re-running demuxlet needs reads, which the fragment files do not contain: the scATAC
  BAMs (or SRA reads) and bulk genotypes. That is large.
- (d) Assigning barcodes to lines by matching each cell's accessibility to the 9 line
  profiles is possible (all 288,643 regions are shared, and the run each barcode came from
  gives a partial check). But it uses accessibility to label cells whose accessibility we
  then model. An intermediate-like cell in a MEL line could be pulled to an INT line, which
  is the very confound in question. Not recommended for this question.

**Context worth keeping.** SCENIC+ describes the intermediate state as "the intermediate
sub-state of MEL governed by the MEL TFs supplemented with SOX6, EGR3 and ETV4". That is an
independent analysis that also places the intermediate lines inside the melanocytic
programme, as our Figure 1 does.

Stopped here, as the brief asks: no modelling until the label question is settled.
