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
