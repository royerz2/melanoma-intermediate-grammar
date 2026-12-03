"""Helpers for the submission notebook: provenance header, tables, run records.

Everything here reads committed files (config/, results/); nothing touches data/, so the
notebook runs on any checkout without the 3 GB download.
"""

from __future__ import annotations

import io

import matplotlib.pyplot as plt
import pandas as pd
import yaml
from IPython.display import Image, display

from . import paths, provenance

STATES = ("melanocyte_like", "intermediate", "mesenchymal_like")
H1_VARIANTS = ["log2_qn/all_lines", "log2/all_lines", "log2_qn/no_MM099", "log2/no_MM099"]


def header() -> None:
    """Commit hash and the key package versions, printed at the top of the notebook."""
    commit = provenance.git_hash(ignore=("notebooks",))   # running the notebook edits the notebook
    print(f"repository: {paths.ROOT.name}   commit: {commit}")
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


def table(stage: str, name: str, **kw) -> pd.DataFrame:
    """A committed result table, results/<stage>/<name>.tsv."""
    return pd.read_csv(paths.results_dir(stage) / f"{name}.tsv", sep="\t", **kw)


def show(fig: plt.Figure) -> None:
    """Display a figure built by a from_tables() function, then free it.

    The figure modules select the Agg backend (they also run headless under Slurm), which
    has no inline display, so the figure is rendered to PNG here and shown as an image.
    """
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=110, bbox_inches="tight")
    plt.close(fig)
    display(Image(data=buf.getvalue()))


def png(stage: str, name: str, width: int = 900) -> Image:
    """A committed PNG, for figures that need data/ to redraw (tracks, clustermap)."""
    return Image(filename=str(paths.results_dir(stage) / f"{name}.png"), width=width)


def h1_table() -> pd.DataFrame:
    """Figure 1 test under each normalisation / line-set variant, from run_info.txt."""
    s = run_info("fig1_mixture")["summary"]
    rows = []
    for key in H1_VARIANTS:
        r, (norm, lines) = s[key], key.split("/")
        n = r["n_other_subsets"] + 1
        rows.append({"normalisation": norm, "lines": lines, "t": r["t"],
                     "INT mean a": r["a_int_mean"], "INT mean R2": r["r2_int_mean"],
                     "INT triple": r["observed"], "expected if independent": r["expected_indep"],
                     "best other triple": f'{r["other_subsets_max"]} ({r["other_subsets_top"]})',
                     "max pure-only triple": r["pure_only_subsets_max"],
                     "rank": f'{round(r["empirical_p"] * n)} of {n}', "p": r["empirical_p"]})
    return pd.DataFrame(rows).round(3)


def fig2_folds() -> pd.DataFrame:
    """MEL+AP-1 co-occurrence per leave-one-line-out fold; H3 needs INT above MEL and MES."""
    f = table("fig2_cooccurrence", "lolo_folds")
    order = list(dict.fromkeys(f["fold"]))
    wide = f.pivot(index="fold", columns="set", values="frac").loc[order]
    wide.insert(0, "INT n", f[f["set"] == "INT"].set_index("fold").loc[order, "n"])
    wide["INT > MEL and MES"] = (wide["INT"] > wide["MEL"]) & (wide["INT"] > wide["MES"])
    return wide.round(4)
