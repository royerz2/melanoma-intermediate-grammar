"""Helpers for the submission notebook: provenance header, tables, run records."""

from __future__ import annotations

import pandas as pd
import yaml

from . import paths, provenance


def header() -> None:
    """Commit hash and the key package versions, printed at the top of the notebook."""
    print(f"repository: {paths.ROOT.name}   commit: {provenance.git_hash()}")
    for k, v in provenance.versions().items():
        print(f"  {k:15s} {v}")


def samples_table() -> pd.DataFrame:
    df = paths.samples()
    return df[["sample_id", "culture", "state", "condition", "timepoint_h", "normalisation"]]


def manifest_summary() -> pd.DataFrame:
    """Manifest rows grouped by kind, with total size."""
    m = pd.read_csv(paths.cfg_path("manifest"), sep="\t")
    kind = m["path"].str.extract(r"(\.bw|\.bb|\.filt\.bed|data/ref|data/raw/geo)")[0] \
        .replace({".bw": "bigWig", ".bb": "peaks (.bb)", ".filt.bed": "peaks (.filt.bed)",
                  "data/ref": "reference", "data/raw/geo": "GEO (optional)"})
    return m.assign(kind=kind, MB=m["bytes"] / 1e6).groupby("kind") \
        .agg(files=("path", "size"), total_MB=("MB", "sum")).round(1)


def run_info(stage: str) -> dict:
    with open(paths.results_dir(stage) / "run_info.txt") as fh:
        return yaml.safe_load(fh)


def events(stage: str) -> None:
    for e in run_info(stage)["events"]:
        print(e)
