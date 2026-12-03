#!/usr/bin/env python
"""Stage 4, step 0: what do the GSE210745 processed files label, and at what resolution?

Stage 4 depends on single-cell data in which cells carry a line (and ideally a state)
label. GEO has two pooled 10x runs demultiplexed by genotype and four processed files.
This script reads only headers, ID columns and a sample of values; it fits nothing.

Questions, in the order the brief asks them:
  1. Does any file label individual cells by line?
  2. Are the labelled units single cells, or aggregates (pseudobulk / metacells)?
  3. Is the state label per cell or per line?
  4. Which lines are present (the fragments also contain MM050 and MM116)?

Inputs: config.yaml `extras: gse210745_*` (python scripts/download.py --only extra).
Output: results/stage4_crested/run_info.txt (summary holds every number printed here).
"""

from __future__ import annotations

import collections
import gzip
import sys

import numpy as np
import pandas as pd

from melgrammar import paths, provenance

STAGE = "stage4_crested"
FILES = ("cell_metadata", "fragment_counts", "region_accessibility", "gene_expression")


def header(path) -> list[str]:
    """Column names after the index column."""
    with gzip.open(path, "rt") as fh:
        return fh.readline().rstrip("\n").split("\t")[1:]


def row_ids(path) -> list[str]:
    """The index column (region IDs), without the header."""
    with gzip.open(path, "rt") as fh:
        next(fh)
        return [line.split("\t", 1)[0] for line in fh]


def main() -> int:
    run = provenance.start(STAGE)
    ex = paths.config()["extras"]
    f = {k: paths.p(ex[f"gse210745_{k}"]["path"]) for k in FILES}

    # 1-3. The metadata: one row per labelled unit, with line and state.
    meta = pd.read_csv(f["cell_metadata"], sep="\t", index_col=0)
    per_line = meta.groupby(["MMline", "lineState"]).size().rename("units").reset_index()
    print(per_line.to_string(index=False))
    states_per_line = int(meta.groupby("MMline")["lineState"].nunique().max())
    run.log(f"metadata: {len(meta)} units, {meta['MMline'].nunique()} lines, "
            f"max states per line = {states_per_line}")

    # The accessibility and expression matrices use the same unit IDs?
    acc_cols, expr_ids = header(f["region_accessibility"]), \
        pd.read_csv(f["gene_expression"], sep="\t", usecols=[0]).iloc[:, 0].tolist()
    same_ids = acc_cols == meta.index.tolist() == expr_ids
    acc_regions = row_ids(f["region_accessibility"])
    run.log(f"accessibility: {len(acc_cols)} units x {len(acc_regions):,} regions; "
            f"expression: {len(expr_ids)} units x {len(header(f['gene_expression'])):,} genes; "
            f"same IDs as metadata in the same order: {same_ids}")

    # 2. Single cells hold integer counts; an average of k cells moves in steps of 1/k.
    acc = pd.read_csv(f["region_accessibility"], sep="\t", index_col=0, nrows=5000).to_numpy()
    nz = acc[acc > 0]
    step5 = bool(np.allclose(nz * 5, np.round(nz * 5)))
    frac_nonint = float(np.mean(nz != np.round(nz)))
    run.log(f"accessibility values (5,000 regions): {frac_nonint:.1%} of non-zero values are "
            f"not integers; all are multiples of 0.2: {step5}")

    # 1. The count matrix: real barcodes, but which line is each barcode?
    bc = header(f["fragment_counts"])
    groups = collections.Counter(c.split("___")[-1] for c in bc)
    cnt_regions = row_ids(f["fragment_counts"])
    shared = len(set(acc_regions) & set(cnt_regions))
    run.log(f"fragment_counts: {len(bc):,} barcodes x {len(cnt_regions):,} regions; "
            f"suffix groups {dict(groups)}; a line label in the column name: "
            f"{any(l in c for c in bc for l in meta['MMline'].unique())}")
    # If cells must be matched to the labelled units, the two matrices need common regions.
    run.log(f"regions in both the accessibility and the count matrix: {shared:,}")

    summary = {
        "units_per_line": {r.MMline: int(r.units) for r in per_line.itertuples()},
        "state_per_line": dict(meta.groupby("MMline")["lineState"].first()),
        "n_units": len(meta), "max_states_per_line": states_per_line,
        "matrices_share_unit_ids": bool(same_ids),
        "accessibility_nonint_fraction": round(frac_nonint, 4), "accessibility_steps_of_0.2": step5,
        "count_matrix_barcodes": len(bc), "count_matrix_groups": dict(groups),
        "regions_accessibility": len(acc_regions), "regions_count_matrix": len(cnt_regions),
        "regions_shared": shared,
        "lines_absent_from_metadata": sorted({"MM050", "MM116"} - set(meta["MMline"])),
    }
    run.finish(summary)
    return 0


if __name__ == "__main__":
    sys.exit(main())
