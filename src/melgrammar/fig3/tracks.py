"""pyGenomeTracks configuration for the LINC00518 window.

Baseline (hub_baseline) and SOX10-KD (RIP_norm) bigWigs are normalised differently, so each
group gets its own shared y-axis maximum; the two groups are never on one scale.
"""

from __future__ import annotations

import gzip
import subprocess
from pathlib import Path

import numpy as np
import pyBigWig

from .. import paths

STATE_COLOURS = {"melanocyte_like": "#1f77b4", "intermediate": "#d62728", "mesenchymal_like": "#2ca02c"}
STATE_SHORT = {"melanocyte_like": "MEL", "intermediate": "INT", "mesenchymal_like": "MES"}
KD_COLOURS = {0: "#fdae6b", 24: "#f16913", 48: "#d94801", 72: "#7f2704"}


def window_max(bigwigs: list[Path], chrom: str, start0: int, end: int, nbins: int = 700) -> float:
    """Largest binned mean over the window across a group of bigWigs (shared y-axis max)."""
    m = 0.0
    for bw in bigwigs:
        with pyBigWig.open(str(bw)) as f:
            v = np.array(f.stats(chrom, start0, end, type="mean", nBins=nbins), dtype=float)
        m = max(m, np.nanmax(v))
    return float(np.ceil(m * 1.05 * 10) / 10)


def subset_gtf(gtf_gz: Path, chrom: str, start1: int, end1: int, out: Path,
               extra_gz: Path | None = None, extra_transcript: str | None = None) -> int:
    """GTF lines overlapping [start1, end1] (both 1-based inclusive, like the GTF).

    Optionally appends one transcript from a second GTF (ENST00000496285 is only in the
    comprehensive annotation, the gene track otherwise uses 'basic').
    """
    n = 0
    with open(out, "w") as dst:
        with gzip.open(gtf_gz, "rt") as src:
            for line in src:
                if line.startswith("#"):
                    continue
                f = line.split("\t", 5)
                if f[0] == chrom and int(f[3]) <= end1 and int(f[4]) >= start1:
                    dst.write(line)
                    n += 1
        if extra_gz and extra_transcript:
            with gzip.open(extra_gz, "rt") as src:
                for line in src:
                    if f'transcript_id "{extra_transcript}' in line and "\tgene\t" not in line:
                        dst.write(line)
                        n += 1
    return n


def subset_bed(bed: Path, chrom: str, start0: int, end: int, out: Path) -> int:
    n = 0
    with open(bed) as src, open(out, "w") as dst:
        for line in src:
            f = line.split("\t")
            if f[0] == chrom and int(f[1]) < end and int(f[2]) > start0:
                dst.write("\t".join(f[:3]).rstrip("\n") + "\n")
                n += 1
    return n


def rel(p: Path) -> str:
    return str(p.relative_to(paths.ROOT))


def write_ini(out: Path, genes_gtf: Path, orf_bed: Path, baseline: list[dict], kd: list[dict],
              base_max: float, kd_max: float) -> None:
    """baseline / kd: dicts with keys title, bw, colour (and peaks for baseline)."""
    parts = ["[x-axis]\nwhere = top\nfontsize = 9\n",
             f"[genes]\nfile = {rel(genes_gtf)}\nfile_type = gtf\ntitle = GENCODE v48 basic + ENST00000496285\n"
             "prefered_name = gene_name\nmerge_transcripts = false\nheight = 4\nfontsize = 8\n"
             "style = UCSC\n",
             f"[ORF]\nfile = {rel(orf_bed)}\ntitle = LLMRPLRIK ORF\ncolor = black\nheight = 0.4\n"
             "display = collapsed\nlabels = false\n",
             "[spacer]\nheight = 0.3\n"]
    for t in baseline:
        parts.append(f"[{t['title']}]\nfile = {rel(t['bw'])}\ntitle = {t['title']}\ncolor = {t['colour']}\n"
                     f"min_value = 0\nmax_value = {base_max}\nheight = 1.2\nnumber_of_bins = 700\n"
                     "nans_to_zeros = true\nsummary_method = mean\nshow_data_range = true\n")
        parts.append(f"[{t['title']} peaks]\nfile = {rel(t['peaks'])}\ncolor = {t['colour']}\n"
                     "height = 0.25\ndisplay = collapsed\nlabels = false\nborder_color = none\n")
    parts.append("[spacer]\nheight = 0.6\n")
    for t in kd:
        parts.append(f"[{t['title']}]\nfile = {rel(t['bw'])}\ntitle = {t['title']}\ncolor = {t['colour']}\n"
                     f"min_value = 0\nmax_value = {kd_max}\nheight = 1.3\nnumber_of_bins = 700\n"
                     "nans_to_zeros = true\nsummary_method = mean\nshow_data_range = true\n")
    parts.append(f"[ORF highlight]\nfile = {rel(orf_bed)}\ntype = vlines\n")
    out.write_text("\n".join(parts))


def render(ini: Path, region: str, out: Path) -> None:
    subprocess.run(["pyGenomeTracks", "--tracks", str(ini), "--region", region, "--outFileName",
                    str(out), "--width", "28", "--dpi", "200", "--trackLabelFraction", "0.18"],
                   check=True, cwd=paths.ROOT)
