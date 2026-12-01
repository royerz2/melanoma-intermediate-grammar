"""Repository-relative paths, config and sample table.

Everything that touches the filesystem goes through this module so that the same code
runs on a laptop, the rig and the VSC without absolute paths. The repository root is the
directory that contains config/config.yaml; set MELGRAMMAR_ROOT to override.
"""

from __future__ import annotations

import os
from functools import lru_cache
from pathlib import Path

import pandas as pd
import yaml


def _find_root() -> Path:
    if os.environ.get("MELGRAMMAR_ROOT"):
        return Path(os.environ["MELGRAMMAR_ROOT"]).resolve()
    # Editable install: src/melgrammar/paths.py -> repo root is two levels above src/.
    for start in (Path(__file__).resolve().parent, Path.cwd().resolve()):
        for d in (start, *start.parents):
            if (d / "config" / "config.yaml").is_file():
                return d
    raise FileNotFoundError("config/config.yaml not found; set MELGRAMMAR_ROOT")


ROOT = _find_root()


@lru_cache(maxsize=1)
def config() -> dict:
    with open(ROOT / "config" / "config.yaml") as fh:
        return yaml.safe_load(fh)


def p(rel: str | os.PathLike) -> Path:
    """Absolute path for a repository-relative path."""
    return ROOT / rel


def cfg_path(key: str) -> Path:
    """Absolute path for an entry of `paths:` in config.yaml."""
    return p(config()["paths"][key])


def results_dir(stage: str) -> Path:
    d = cfg_path("results") / stage
    d.mkdir(parents=True, exist_ok=True)
    return d


def hub_local(url: str) -> Path:
    """Local mirror path of a track-hub URL (same relative path as on the server)."""
    base = config()["hub"]["base_url"].rstrip("/") + "/"
    if not url.startswith(base):
        raise ValueError(f"not a hub URL: {url}")
    return cfg_path("raw_hub") / url[len(base):]


def bb_as_bed(bb_path: Path) -> Path:
    """Where bigBedToBed writes the BED version of a hub .bb file."""
    return cfg_path("peaks_bed") / (bb_path.stem + ".bed")


@lru_cache(maxsize=1)
def samples() -> pd.DataFrame:
    """config/samples.tsv plus local paths for every URL column."""
    df = pd.read_csv(cfg_path("samples"), sep="\t", dtype={"timepoint_h": "string"})
    df["signal_path"] = df["signal_url"].map(hub_local)
    df["peaks_path"] = df["peaks_url"].map(hub_local)
    df["peaks_bb_path"] = df["peaks_bb_url"].map(hub_local)
    df["peaks_bb_bed_path"] = df["peaks_bb_path"].map(bb_as_bed)
    return df


def baseline() -> pd.DataFrame:
    """The 9 baseline samples in config order (MEL, INT, MES)."""
    df = samples()
    return df[df["condition"] == "baseline"].reset_index(drop=True)


def state_of() -> dict[str, str]:
    """culture -> state (melanocyte_like / intermediate / mesenchymal_like)."""
    return {c: s for s, cs in config()["states"].items() for c in cs}
