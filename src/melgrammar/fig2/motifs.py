"""Select JASPAR matrices by TF name and group them into motif families.

Matching is on the JASPAR name, case-insensitive, after removing "(var.N)" suffixes.
A heterodimer (A::B) belongs to a family only if every partner does, so FOS::JUN is AP-1
but BATF::JUN is not. FOSB is accepted inside AP-1 heterodimers (FOSB::JUN, FOSB::JUNB)
because it is a FOS-family member; the brief's list names FOS::JUN heterodimers generally.
"""

from __future__ import annotations

import re
from pathlib import Path

import pandas as pd

FAMILIES: dict[str, set[str]] = {
    "SOXE": {"SOX10", "SOX9"},
    "MITF/TFE": {"MITF", "TFE3"},
    "AP-1": {"FOS", "FOSB", "FOSL1", "FOSL2", "JUN", "JUNB", "JUND"},
    "NFAT": {"NFATC2"},
    "RXR": {"RXRG"},
    "EGR": {"EGR3"},
    "TFAP2": {"TFAP2A"},
    "TEAD": {"TEAD1"},
    "CTCF": {"CTCF"},
}
# FOSB alone is not in the brief's list; allow it only as a heterodimer partner.
_MONOMER_EXCLUDE = {"FOSB"}

MEL_MOTIF = ("SOXE", "MITF/TFE")      # "MEL motif" = either family
AP1 = "AP-1"


def read_meme_motifs(meme: Path) -> pd.DataFrame:
    rows = []
    for line in open(meme):
        if line.startswith("MOTIF"):
            _, mid, *name = line.split()
            rows.append({"motif_id": mid, "name": name[0] if name else mid})
    return pd.DataFrame(rows)


def _family(name: str) -> str | None:
    parts = [re.sub(r"\(var\.\d+\)", "", p).upper() for p in name.split("::")]
    for fam, members in FAMILIES.items():
        if all(p in members for p in parts):
            if len(parts) == 1 and parts[0] in _MONOMER_EXCLUDE:
                return None
            return fam
    return None


def select(meme: Path) -> pd.DataFrame:
    """motif_id, name, family for every selected matrix. Prints families with zero matrices."""
    m = read_meme_motifs(meme)
    m["family"] = m["name"].map(_family)
    sel = m.dropna(subset=["family"]).sort_values(["family", "name", "motif_id"]).reset_index(drop=True)
    for fam in FAMILIES:
        n = int((sel["family"] == fam).sum())
        print(f"  {fam:9s} {n:2d} matrices: {', '.join(sel.loc[sel.family == fam, 'name'] + ' ' + sel.loc[sel.family == fam, 'motif_id'])}"
              if n else f"  {fam:9s}  0 matrices  <-- MISSING")
    return sel
