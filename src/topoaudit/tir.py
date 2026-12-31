"""Terminal inverted repeat detection by shared k-mers on a common diagonal.

A terminal inverted repeat (TIR) is the hallmark of an invertron-type linear
replicon: the 5' end of the molecule is the reverse complement of its 3' end.
Exact comparison of the two ends fails on real TIRs, which carry substitutions
and short indels, so the two terminal windows are compared through shared
k-mers.  Matches that fall on a common diagonal (a constant offset between the
two ends) are chained, and the TIR length is the extent of that chain measured
from the terminus.
"""
from __future__ import annotations

import numpy as np

from .features import encode, revcomp


def _kmer_codes(arr: np.ndarray, k: int):
    """2-bit rolling codes for every k-mer, and a mask of unambiguous ones."""
    n = len(arr) - k + 1
    if n <= 0:
        return np.empty(0, np.uint64), np.empty(0, bool)
    v = (arr.astype(np.uint64) & np.uint64(3))
    code = np.zeros(n, np.uint64)
    for t in range(k):
        code = (code << np.uint64(2)) | v[t:t + n]
    valid = (arr < 4).astype(np.int16)
    ok = np.convolve(valid, np.ones(k, np.int16), "valid") == k
    return code, ok


def terminal_inverted_repeat(seq: str, k: int = 16, window: int = 20_000,
                             band: int = 300, max_gap: int = 300,
                             anchor: int = 150) -> int:
    """Length of the terminal inverted repeat of *seq*, in base pairs.

    The first *window* bases and the reverse complement of the last *window*
    bases are compared.  Shared k-mers whose diagonal offset lies within
    *band* of the dominant offset are chained; the chain must start within
    *anchor* bases of the terminus and may not contain a gap longer than
    *max_gap*.  Returns 0 when no such chain exists.
    """
    w = min(window, len(seq) // 2)
    if w < k + anchor:
        return 0
    left = encode(seq[:w])
    right = encode(revcomp(seq[-w:]))
    lc, lok = _kmer_codes(left, k)
    rc, rok = _kmer_codes(right, k)
    li = np.flatnonzero(lok)
    rj = np.flatnonzero(rok)
    if li.size == 0 or rj.size == 0:
        return 0
    lcv, rcv = lc[li], rc[rj]
    order = np.argsort(lcv, kind="stable")
    lcs, lis = lcv[order], li[order]
    pos = np.searchsorted(lcs, rcv)
    pos_ok = (pos < lcs.size)
    pos_clipped = np.where(pos_ok, np.minimum(pos, lcs.size - 1), 0)
    hit = pos_ok & (lcs[pos_clipped] == rcv)
    if not hit.any():
        return 0
    j = rj[hit]
    i = lis[pos_clipped[hit]]
    d = i.astype(np.int64) - j.astype(np.int64)
    keep = np.abs(d) <= band * 4
    if not keep.any():
        return 0
    j, d = j[keep], d[keep]
    offset = band * 4
    counts = np.bincount(d + offset, minlength=2 * offset + 1)
    # dominant diagonal, smoothed over the band so indels do not split it
    smooth = np.convolve(counts, np.ones(2 * band + 1, np.int64), "same")
    best = int(np.argmax(smooth)) - offset
    sel = np.sort(j[np.abs(d - best) <= band])
    if sel.size == 0 or sel[0] > anchor:
        return 0
    gaps = np.diff(sel)
    brk = np.flatnonzero(gaps > max_gap)
    end = int(sel[brk[0]]) if brk.size else int(sel[-1])
    return end + k
