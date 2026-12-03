# melanoma-intermediate-grammar

Melanoma cultures fall into melanocytic (MEL), intermediate (INT) and mesenchymal-like (MES)
states. This project asks whether the intermediate state has its own DNA-sequence grammar
in its accessible chromatin, or whether its accessibility is just a dosage mixture of the
MEL and MES grammars. The null hypothesis, that it is a mixture, is the one we try hardest
to confirm, with thresholds calibrated on held-out pure lines before the intermediate lines
are looked at.

## Data

Bulk Omni-ATAC-seq of 9 short-term melanoma cultures, 3 per state, one sample each
(Wouters et al. 2020, *Nat Cell Biol*, doi:10.1038/s41556-020-0547-3), plus a SOX10
knockdown time course (0/24/48/72 h) in MM057 and MM087. Files come in hg38 from the Aerts
lab track hub, <https://ucsctracks.aertslab.org/papers/wouters_human_melanoma>; state labels
are the hub's own `culture_cohort` subgroups in `hg38/trackDB.txt`.

| state | cultures |
|---|---|
| melanocyte_like (MEL) | MM001, MM011, MM031 |
| intermediate (INT) | MM057, MM074, MM087 |
| mesenchymal_like (MES) | MM029, MM047, MM099 |

`config/samples.tsv` lists all 17 tracks (9 baseline, 8 SOX10-KD) with their URLs.
References are hg38 FASTA and chrom sizes (UCSC), GENCODE v48 basic and comprehensive (the latter only for ENST00000496285, which is not tagged basic), the ENCODE blacklist v2
(Amemiya et al. 2019) and JASPAR 2024 CORE vertebrates non-redundant. Every downloaded
file is recorded in `config/manifest.tsv` with its sha256.

## Layout

```
config/       config.yaml (URLs, paths, fixed analysis parameters), samples.tsv, manifest.tsv
src/melgrammar/  library code; paths.py resolves everything relative to the repo root
scripts/      entry points (download, inspect, run_fig1..3, VSC helpers)
slurm/        one job script per stage; submit with scripts/submit.sh
notebooks/    the submission notebook (renders from committed result tables)
data/         raw/, ref/, processed/  (gitignored, re-created by scripts/download.py)
results/      one folder per figure: tables, figures, summary.md, run_info.txt
logs/         job logs (gitignored)
WORKLOG.md    dated record of every run: host, commit, command, key numbers
```

## Environment

```bash
mamba env create -f environment.yml          # installs src/melgrammar in editable mode
conda activate melgrammar
pytest -q                                    # unit tests
```

`environment.lock.yml` records the exact versions the results were produced with
(linux-64). Recreate from it with `mamba env create -f environment.lock.yml && pip install -e .`.
MEME and the UCSC tools have no native osx-arm64 builds; on Apple Silicon use
`CONDA_SUBDIR=osx-64` or run on Linux.

## Running

Each stage is one script; the Slurm file runs the same command.

| stage | command | job script | output |
|---|---|---|---|
| download + checksums | `python scripts/download.py` | `slurm/00_download.slurm` | `data/`, `config/manifest.tsv` |
| input inspection | `python scripts/inspect_inputs.py` | (in 00) | `results/inputs_inspection.txt` |
| Figure 1: mixture test | `python scripts/run_fig1.py` | `slurm/10_fig1.slurm` | `results/fig1_mixture/` |
| Figure 2: motif co-occurrence | `python scripts/run_fig2.py` | `slurm/20_fig2.slurm` | `results/fig2_cooccurrence/` |
| Figure 3: LINC00518 locus | `python scripts/run_fig3.py` | `slurm/30_fig3.slurm` | `results/fig3_locus/` |

Locally (or on any Linux machine), run the commands in order. Without Slurm the job
scripts also run directly: `CONDA_BASE=~/miniforge3 bash slurm/10_fig1.slurm`.

### On the VSC (KU Leuven)

```bash
# once, on a login node
cd $VSC_DATA && git clone https://github.com/<user>/melanoma-intermediate-grammar.git
cd melanoma-intermediate-grammar
nohup bash scripts/vsc_setup.sh > logs/vsc_setup.txt 2>&1 &   # Miniforge, env, kernel, tests, cluster report; tail -f logs/vsc_setup.txt
# then put CLUSTER / CPU_PARTITION / GPU_PARTITION from that report into config/vsc.env
```

Data: run `python scripts/download.py --dry-run` on the login node first. If compute nodes
have no outbound internet (test with the `srun` line `vsc_check.sh` prints), download on the
login node with `nice -n 19 python scripts/download.py` (3.2 GB, ~40 min at the hub's
speed); otherwise `scripts/submit.sh slurm/00_download.slurm`.

Jobs: `scripts/submit.sh slurm/10_fig1.slurm`. The account (`lp_edu_comparativegenomics`),
cluster and partition come from `config/vsc.env`. The course reservation exists only on
8 Dec 2026 (CPU 13:00-17:00, GPU 13:30-16:30 on wice): submit with
`RESERVE=1 scripts/submit.sh ...` in that window only.

## Known limitations

- **n = 1 per culture, 3 cultures per state.** Per-line values are plotted, not tested as
  if they were replicates. Every claim about "the intermediate state" is repeated leaving
  out each of the 9 lines. A held-out-chromosome split would not detect a result driven by
  cell-line identity rather than state.
- **Batch.** MM099 (MES) was sequenced on a NovaSeq, the other 8 on a NextSeq. Figure 1 is
  repeated without MM099, and leave-one-line-out covers it for Figures 2-3.
- **Two normalisations on the hub.** The 9 baseline bigWigs and the 8 SOX10-KD bigWigs
  (`RIP_norm`) are scaled differently and are never put on one axis or in one matrix.
- **MM074** has two GEO replicates but one hub bigWig and one peak file; it is one sample.
- **Peak files are BED3** (no summits, no scores); consensus peaks are midpoint-centred
  and ranked by their own sample's signal (see `src/melgrammar/fig1/consensus.py`).

## Results

Production runs on the VSC (wice, 2 Dec 2026), identical to the test runs on the rig. Each
figure folder has a `summary.md` with the numbers; `WORKLOG.md` has every run.

| | hypothesis | verdict |
|---|---|---|
| Figure 1 | intermediate accessibility is a MEL/MES mixture (H1) | not rejected: 0.82 MEL + 0.18 MES, R² 0.78; a shared excess of 642 regions is also open in MEL line MM011 and is not robust to normalisation |
| Figure 2 | intermediate-specific regions combine MEL and AP-1 motifs (H3) | rejected: co-occurrence equals the MEL set (OR 0.97, p = 0.89), INT above both pure sets in only 4 of 9 leave-one-line-out folds |
| Figure 3 | LINC00518 is accessible in MEL/INT and closes after SOX10 knockdown (H5) | supported: promoter at 0.43 / 0.55 of 0 h after 72 h, like MITF-M; one control (MLANA in MM087) fails |

The notebook `notebooks/melanoma_intermediate_grammar.ipynb` tells the story and redraws
every figure from the committed tables in a few seconds; it needs the environment but not
`data/`. Open it in JupyterLab with the `melgrammar` kernel and run all. Stage 4 (a
sequence model with an intermediate class on GSE210745 scATAC) is not started.

## License

MIT (see `LICENSE`).
