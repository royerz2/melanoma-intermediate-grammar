"""Quantification at LINC00518 and control promoters, baseline and SOX10 knockdown."""

from __future__ import annotations

import numpy as np
import pandas as pd

from .. import locus


def qn_project(raw: pd.DataFrame, log2_ref: pd.DataFrame, qn_ref: pd.DataFrame) -> pd.DataFrame:
    """Put new regions on the Figure 1 log2 + QN scale.

    For each sample, the new region's log2(x + 1) is located in that sample's empirical
    distribution over consensus peaks (its quantile) and replaced by the QN reference value
    at that quantile: exactly what quantile normalisation does to a value already in the matrix.
    """
    ref_sorted = np.sort(qn_ref.iloc[:, 0].to_numpy())        # identical in every QN column
    out = {}
    for col in raw.columns:
        s = np.sort(log2_ref[col].to_numpy())
        q = np.searchsorted(s, np.log2(raw[col].to_numpy() + 1.0), side="right") / len(s)
        out[col] = np.quantile(ref_sorted, np.clip(q, 0, 1))
    return pd.DataFrame(out, index=raw.index)


def fold_change(kd: pd.DataFrame, samples: pd.DataFrame, pseudocount: float) -> pd.DataFrame:
    """(x_t + c) / (x_0 + c) per culture; columns ordered culture, time. 0 h is exactly 1."""
    cols = {}
    for culture, grp in samples.groupby("culture", sort=True):
        grp = grp.assign(t=grp["timepoint_h"].astype(int)).sort_values("t")
        base = kd[grp.iloc[0]["sample_id"]]
        assert grp.iloc[0]["t"] == 0
        for _, r in grp.iterrows():
            cols[f"{culture}_{r['t']}h"] = (kd[r["sample_id"]] + pseudocount) / (base + pseudocount)
    return pd.DataFrame(cols)


def transcript_tss(transcript_id: str, gene: str) -> pd.DataFrame:
    """TSS (1-based) of one named transcript from the basic GTF, in canonical_tss() format."""
    tx = locus.read_gtf("transcript", {gene})
    tx = tx[tx["transcript_id"].str.startswith(transcript_id + ".")]
    if len(tx) != 1:
        raise ValueError(f"{transcript_id} ({gene}) not found once in the GTF")
    tx = tx.assign(tss=[locus.tss_1based(s, e, st) for s, e, st in zip(tx["start"], tx["end"], tx["strand"])])
    return tx[["gene_name", "transcript_id", "chrom", "strand", "start", "end", "tss"]].reset_index(drop=True)
