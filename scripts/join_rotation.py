#!/usr/bin/env python3
"""Join the deposited and the rotated scan of the same records.

``scripts/rotation_control.py --write-fasta`` writes every circular-asserted
complete record rotated by half its length; ``topoaudit`` is then run on that
file exactly as on the deposited sequences. This script puts the two call
tables side by side, one row per record, which is what Figure 2a and Table S5
read.

Usage
-----
    python scripts/join_rotation.py \\
        --deposited results/refseq_calls.tsv \\
        --rotated results/refseq_rotated_calls.tsv \\
        --accessions results/circular_asserted_complete.txt \\
        --out results/refseq_rotation_full_comparison.tsv

Output columns: accession, then ``_dep`` and ``_rot`` for tir_len,
terminal_protein_bits, telomere_resolvase_bits, terminus_homology_bits,
terminus_homology_match and call.
"""
from __future__ import annotations

import argparse
import os

import pandas as pd

PAIRED = ["tir_len", "terminal_protein_bits", "telomere_resolvase_bits",
          "terminus_homology_bits", "terminus_homology_match", "call"]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--deposited", required=True)
    ap.add_argument("--rotated", required=True)
    ap.add_argument("--accessions", required=True,
                    help="the records the control covers, one accession per line")
    ap.add_argument("--out", required=True)
    args = ap.parse_args(argv)

    os.makedirs(os.path.dirname(os.path.abspath(args.out)) or ".", exist_ok=True)
    with open(args.accessions) as fh:
        want = {line.strip() for line in fh if line.strip()}

    dep = pd.read_csv(args.deposited, sep="\t", low_memory=False)
    rot = pd.read_csv(args.rotated, sep="\t", low_memory=False)
    dep = dep[dep["accession"].isin(want)]
    rot = rot[rot["accession"].isin(want)]

    cols = ["accession", "length"] + PAIRED
    merged = dep[cols].merge(rot[["accession"] + PAIRED], on="accession",
                             suffixes=("_dep", "_rot"), how="inner")
    merged.to_csv(args.out, sep="\t", index=False)

    missing = len(want) - len(merged)
    print(f"wrote {args.out}: {len(merged)} records scored both ways")
    if missing:
        print(f"{missing} of the {len(want)} target records are missing from one of "
              "the two scans (records shorter than 2 kb are not scored)")
    for name, col in (("terminal inverted repeat >= 20 bp", "tir_len"),
                      ("terminal protein >= 100 bits", "terminal_protein_bits"),
                      ("terminus homology >= 200 bits", "terminus_homology_bits")):
        threshold = 20 if col == "tir_len" else (100 if "protein" in col else 200)
        d = (merged[f"{col}_dep"] >= threshold).sum()
        r = (merged[f"{col}_rot"] >= threshold).sum()
        print(f"{name}: {d} as deposited, {r} after rotation")
    print(f"scored linear: {(merged['call_dep'] == 'linear').sum()} as deposited, "
          f"{(merged['call_rot'] == 'linear').sum()} after rotation")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
