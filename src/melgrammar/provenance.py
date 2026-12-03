"""Run provenance: who ran what, where, at which commit, with which versions.

Every stage script calls `start(stage)` first and `finish(...)` last. The record goes to
results/<stage>/run_info.txt (committed), so each committed result table can be traced to
a commit, host and parameter set. Logs of the run itself go to logs/ (not committed).
"""

from __future__ import annotations

import datetime as _dt
import platform
import shutil
import subprocess
import sys
from importlib import metadata
from pathlib import Path

import yaml

from . import paths

_PACKAGES = ["numpy", "pandas", "scipy", "statsmodels", "matplotlib", "pyBigWig",
             "pybedtools", "pyfaidx", "pygenometracks"]
_TOOLS = {"bedtools": ["bedtools", "--version"], "fimo": ["fimo", "--version"],
          "samtools": ["samtools", "--version"]}


def git_hash(ignore: tuple[str, ...] = ()) -> str:
    """Short commit hash, with -dirty if tracked files differ from it.

    `ignore`: paths whose changes do not count as dirty (the notebook passes its own folder,
    because executing it rewrites the tracked .ipynb without changing the code it ran).
    """
    try:
        h = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=paths.ROOT,
                           capture_output=True, text=True, check=True).stdout.strip()
        spec = ["--", "."] + [f":(exclude){p}" for p in ignore] if ignore else []
        dirty = subprocess.run(["git", "status", "--porcelain", "--untracked-files=no"] + spec,
                               cwd=paths.ROOT, capture_output=True, text=True).stdout.strip()
        return h + ("-dirty" if dirty else "")
    except (subprocess.CalledProcessError, FileNotFoundError):
        return "nogit"


def versions() -> dict[str, str]:
    out = {"python": platform.python_version()}
    for pkg in _PACKAGES:
        try:
            out[pkg] = metadata.version(pkg)
        except metadata.PackageNotFoundError:
            out[pkg] = "absent"
    for name, cmd in _TOOLS.items():
        if shutil.which(cmd[0]):
            r = subprocess.run(cmd, capture_output=True, text=True)
            out[name] = (r.stdout or r.stderr).strip().splitlines()[0]
    return out


class Run:
    """Collects a run record and writes it on finish()."""

    def __init__(self, stage: str):
        self.stage = stage
        self.started = _dt.datetime.now().isoformat(timespec="seconds")
        self.events: list[str] = []
        self.header = {
            "stage": stage,
            "command": " ".join(sys.argv),
            "host": platform.node(),
            "git": git_hash(),
            "started": self.started,
        }
        print(" ".join(f"{k}={v}" for k, v in self.header.items()), flush=True)

    def log(self, msg: str) -> None:
        """Timestamped event, printed and kept for run_info.txt (used to prove ordering)."""
        line = f"[{_dt.datetime.now().isoformat(timespec='seconds')}] {msg}"
        self.events.append(line)
        print(line, flush=True)

    def finish(self, summary: dict | None = None, outdir: Path | None = None) -> Path:
        rec = dict(self.header)
        rec["finished"] = _dt.datetime.now().isoformat(timespec="seconds")
        rec["analysis_params"] = paths.config()["analysis"]
        rec["versions"] = versions()
        rec["events"] = self.events
        if summary:
            rec["summary"] = summary
        outdir = outdir or paths.results_dir(self.stage)
        out = outdir / "run_info.txt"
        with open(out, "w") as fh:
            yaml.safe_dump(rec, fh, sort_keys=False, width=100)
        print(f"run record -> {out.relative_to(paths.ROOT)}", flush=True)
        return out


def start(stage: str) -> Run:
    return Run(stage)
