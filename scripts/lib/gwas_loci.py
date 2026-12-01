"""Shared locus and P-value helpers for Stage 4 (used by 04b, 04c, 04d).

Kept in one place so that our loci, the known answer's loci and the
literature loci are all defined by exactly the same rule.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats

LN10 = np.log(10)


def mlog10p_from_z(z: np.ndarray) -> np.ndarray:
    """-log10 two-sided P from Z, via the log normal tail: exact even where P underflows to 0."""
    return -(stats.norm.logsf(np.abs(z)) + np.log(2)) / LN10


def define_loci(sig: pd.DataFrame, window: int, mhc: dict, chrom: str = "Chromosome",
                pos: str = "Position", score: str = "MLOG10P") -> pd.DataFrame:
    """Distance-window loci. Adds column `locus` to a copy of `sig` and returns it.

    All significant variants inside the extended MHC form locus 0. Then,
    repeatedly, the most significant unassigned variant becomes a lead and
    every unassigned significant variant within +/- window on its
    chromosome joins its locus. Rows come back sorted by descending score,
    so the first row of each locus is its lead.
    """
    s = sig.sort_values(score, ascending=False).copy()
    s["locus"] = -1
    k = 0
    in_mhc = ((s[chrom] == mhc["chr"]) & s[pos].between(mhc["start"], mhc["end"])).to_numpy()
    if in_mhc.any():
        s.loc[in_mhc, "locus"] = k
        k += 1
    c, p = s[chrom].to_numpy(), s[pos].to_numpy()
    loc = s["locus"].to_numpy().copy()
    for i in range(len(s)):
        if loc[i] >= 0:
            continue
        member = (loc < 0) & (c == c[i]) & (np.abs(p - p[i]) <= window)
        loc[member] = k
        k += 1
    s["locus"] = loc
    return s


def overlaps(a_chr, a_start, a_end, b: pd.DataFrame, window: int) -> pd.Series:
    """Rows of b (chr/start/end) whose span, padded by window, overlaps [a_start, a_end]."""
    return (b["chr"] == a_chr) & (b["start"] - window <= a_end) & (b["end"] + window >= a_start)
