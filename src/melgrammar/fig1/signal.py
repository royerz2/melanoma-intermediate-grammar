"""Average bigWig signal over BED regions with UCSC bigWigAverageOverBed.

`mean0` is used throughout: the mean over all bases of the region, counting bases with no
data as 0. `mean` (bases with data only) would inflate regions with sparse coverage.
"""

from __future__ import annotations

import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd


def write_bed4(bed: pd.DataFrame, path: Path) -> None:
    """BED4 (chrom, start, end, name). bigWigAverageOverBed needs unique names."""
    if not bed["name"].is_unique:
        raise ValueError("region names must be unique")
    bed[["chrom", "start", "end", "name"]].to_csv(path, sep="\t", header=False, index=False)


def average_over_bed(bigwig: Path, bed: pd.DataFrame, stat: str = "mean0") -> pd.Series:
    """Signal per region, indexed by region name, in the order of `bed`."""
    with tempfile.TemporaryDirectory() as tmp:
        b = Path(tmp) / "r.bed"
        o = Path(tmp) / "o.tab"
        write_bed4(bed, b)
        subprocess.run(["bigWigAverageOverBed", str(bigwig), str(b), str(o)], check=True,
                       capture_output=True)
        # columns: name size covered sum mean0 mean
        tab = pd.read_csv(o, sep="\t", header=None,
                          names=["name", "size", "covered", "sum", "mean0", "mean"])
    return tab.set_index("name")[stat].reindex(bed["name"])


def signal_matrix(bigwigs: dict[str, Path], bed: pd.DataFrame, jobs: int = 4,
                  stat: str = "mean0") -> pd.DataFrame:
    """regions x samples matrix; columns in the order of `bigwigs`."""
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        cols = list(pool.map(lambda p: average_over_bed(p, bed, stat), bigwigs.values()))
    X = pd.concat(cols, axis=1)
    X.columns = list(bigwigs)
    X.index.name = "peak_id"
    return X
