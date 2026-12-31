"""Terminal-structure features used to call replicon topology from sequence.

Three families of feature are computed, all of them from the sequence ends:

``tir_len``
    Length of the terminal inverted repeat: the longest prefix of the
    sequence that is the reverse complement of the corresponding suffix,
    allowing a bounded mismatch rate.  Invertron-type linear replicons
    (Streptomyces, Rhodococcus, Mycobacterium) carry one; circular
    replicons have no privileged start point and so have none.

``hp5_stem`` / ``hp3_stem``
    Length of the longest hairpin stem anchored at the 5' and the 3'
    terminus.  Replicons closed by covalently closed hairpin telomeres
    (Borrelia, and the left end of pELF1) fold back on themselves at the
    very end of the molecule.

``gc`` and ``length`` are retained as covariates so that a classifier can
be checked for dependence on composition rather than on structure.
"""
from __future__ import annotations

import numpy as np

# A=0 C=1 G=2 T=3; complementary bases sum to 3.  Anything else -> 4 (never pairs).
_CODE = np.full(256, 4, dtype=np.int8)
for _b, _v in zip(b"ACGTacgt", [0, 1, 2, 3, 0, 1, 2, 3]):
    _CODE[_b] = _v

_COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def encode(seq: str) -> np.ndarray:
    """Encode a DNA string as int8 codes (A0 C1 G2 T3, other 4)."""
    return _CODE[np.frombuffer(seq.encode("ascii", "replace"), dtype=np.uint8)]


def revcomp(seq: str) -> str:
    return seq.translate(_COMP)[::-1]


def gc_fraction(seq: str) -> float:
    counts = np.bincount(encode(seq), minlength=5)
    acgt = counts[:4].sum()
    return float((counts[1] + counts[2]) / acgt) if acgt else float("nan")


def terminal_inverted_repeat(seq: str, max_len: int = 50_000,
                             max_mismatch_rate: float = 0.05,
                             max_run: int = 8) -> int:
    """Length of the terminal inverted repeat at the ends of *seq*.

    The prefix ``seq[:k]`` is compared with ``revcomp(seq[-k:])``.  The
    returned length is the largest ``k`` reached before either the
    cumulative mismatch rate exceeds *max_mismatch_rate* or *max_run*
    consecutive mismatches occur, whichever comes first.
    """
    k = min(max_len, len(seq) // 2)
    if k < 4:
        return 0
    left = encode(seq[:k])
    right = encode(revcomp(seq[-k:]))
    match = (left == right) & (left < 4)
    if not match[0]:
        return 0
    mismatch = ~match
    # stop at the first run of max_run consecutive mismatches
    if mismatch.any():
        runs = np.convolve(mismatch.astype(np.int16), np.ones(max_run, np.int16), "valid")
        bad = np.flatnonzero(runs == max_run)
        limit = int(bad[0]) if bad.size else k
    else:
        limit = k
    cum = np.cumsum(mismatch[:limit])
    idx = np.arange(1, limit + 1)
    ok = np.flatnonzero(cum <= max_mismatch_rate * idx)
    return int(ok[-1] + 1) if ok.size else 0


def _anchored_hairpin_batch(windows: np.ndarray, anchor: int,
                            min_loop: int, max_loop: int) -> np.ndarray:
    """Longest hairpin stem anchored within *anchor* bases of position 0.

    *windows* is an (n, w) int8 array whose column 0 is the terminus.
    Returns an (n,) int32 array of stem lengths.
    """
    n, w = windows.shape
    best = np.zeros(n, dtype=np.int32)
    prev = np.zeros((n, w), dtype=np.int32)      # stem run ending at (i-1, k+1)
    for i in range(w):
        base = windows[:, i][:, None]
        pairs = (base + windows == 3)            # Watson-Crick complementarity
        shifted = np.zeros((n, w), dtype=np.int32)
        shifted[:, :-1] = prev[:, 1:]            # run coming from (i-1, k+1)
        cur = np.where(pairs, shifted + 1, 0)
        lo = i + min_loop + 1
        hi = min(w, i + max_loop + 2)
        if lo < hi:
            seg = cur[:, lo:hi]
            # the outer end of the stem is at i - seg + 1; require it near the terminus
            outer_ok = (i - seg + 1) <= anchor
            best = np.maximum(best, np.where(outer_ok, seg, 0).max(axis=1))
        prev = cur
    return best


def hairpin_scores(seqs, window: int = 250, anchor: int = 30,
                   min_loop: int = 3, max_loop: int = 30):
    """Anchored hairpin stem lengths at the 5' and 3' ends of each sequence.

    Returns two arrays, ``(hp5, hp3)``.  Sequences shorter than ``2*window``
    are padded with a non-pairing code, so no spurious stem is reported.
    """
    seqs = list(seqs)
    n = len(seqs)
    five = np.full((n, window), 4, dtype=np.int8)
    three = np.full((n, window), 4, dtype=np.int8)
    for i, s in enumerate(seqs):
        w = min(window, len(s))
        five[i, :w] = encode(s[:w])
        # for the 3' end, reverse-complement so that column 0 is the terminus
        three[i, :w] = encode(revcomp(s[-w:]))
    return (_anchored_hairpin_batch(five, anchor, min_loop, max_loop),
            _anchored_hairpin_batch(three, anchor, min_loop, max_loop))


FEATURE_NAMES = ["tir_len", "hp_max", "hp_both", "log10_length", "gc"]


def assemble_feature_matrix(tir, hp5, hp3, length, gc) -> np.ndarray:
    """Build the design matrix in the fixed order of ``FEATURE_NAMES``."""
    tir = np.asarray(tir, dtype=float)
    hp5 = np.asarray(hp5, dtype=float)
    hp3 = np.asarray(hp3, dtype=float)
    return np.column_stack([
        np.log10(tir + 1.0),
        np.log10(np.maximum(hp5, hp3) + 1.0),
        np.log10(np.minimum(hp5, hp3) + 1.0),
        np.log10(np.asarray(length, dtype=float)),
        np.asarray(gc, dtype=float),
    ])
