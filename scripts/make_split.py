#!/usr/bin/env python3
"""Draw the stratified training / held-out split of the ground-truth set.

One third of each topology-by-taxon stratum is held out, with a fixed seed, so
the script always returns the split stored in ``data/split.tsv``.
"""
from __future__ import annotations

import argparse
import csv
import random

SEED = 20261222


def draw_split(rows, seed: int = SEED) -> dict:
    """accession -> 'train' or 'heldout', in the order of *rows*."""
    strata = {}
    for r in rows:
        strata.setdefault((r["topology"], r["taxon_group"]), []).append(r["accession"])
    rng = random.Random(seed)
    split = {}
    for _key, accessions in sorted(strata.items()):
        accessions = sorted(accessions)
        rng.shuffle(accessions)
        n_hold = max(1, round(len(accessions) / 3))
        for i, acc in enumerate(accessions):
            split[acc] = "heldout" if i < n_hold else "train"
    return {r["accession"]: split[r["accession"]] for r in rows}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--ground-truth", default="data/ground_truth.tsv")
    ap.add_argument("--out", required=True)
    args = ap.parse_args(argv)
    with open(args.ground_truth) as fh:
        split = draw_split(list(csv.DictReader(fh, delimiter="\t")))
    with open(args.out, "w") as fh:
        fh.write("accession\tsplit\n")
        fh.writelines(f"{a}\t{s}\n" for a, s in split.items())
    print(f"wrote {args.out}: {len(split)} replicons")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
