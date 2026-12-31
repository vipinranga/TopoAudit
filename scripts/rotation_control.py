#!/usr/bin/env python3
"""Rotation control for the terminal inverted repeat (TIR) detector.

A replicon deposited as circular has an arbitrary start coordinate, so a
genuine *terminal* inverted repeat cannot exist in it: any TIR the detector
reports is a property of where the submitter happened to break the circle.
Rotating such a sequence by half its length and re-running the detector
therefore estimates the detector's false-positive rate directly, on the same
sequences, with no need for a labelled negative set.

Usage
-----
    python scripts/rotation_control.py \
        --fasta plasmid.*.genomic.fna.gz \
        --accessions circular_complete_accessions.txt \
        --out results/refseq_rotation_control.tsv

The accession file holds one accession per line (as it appears in the FASTA
identifier field). Output columns: accession, length, tir_rotated.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import os
import sys

from topoaudit.fastaio import iter_fasta
from topoaudit.tir import terminal_inverted_repeat


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fasta", nargs="+", required=True,
                    help="FASTA file(s), optionally gzipped")
    ap.add_argument("--accessions", required=True,
                    help="file with one accession per line; others are skipped")
    ap.add_argument("--out", required=True, help="output TSV")
    ap.add_argument("--write-fasta",
                    help="also write the rotated sequences here (gzipped if the "
                         "name ends in .gz), as input for a full rescan")
    args = ap.parse_args(argv)

    for path in (args.out, args.write_fasta):
        if path:
            os.makedirs(os.path.dirname(os.path.abspath(path)) or ".", exist_ok=True)
    with open(args.accessions) as fh:
        want = {line.strip() for line in fh if line.strip()}
    print(f"[rotation] {len(want)} target accessions", file=sys.stderr)

    n = 0
    rotated_fasta = None
    if args.write_fasta:
        opener = gzip.open if args.write_fasta.endswith(".gz") else open
        rotated_fasta = opener(args.write_fasta, "wt")
    with open(args.out, "w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["accession", "length", "tir_rotated"])
        for path in args.fasta:
            for acc, _desc, seq in iter_fasta(path):
                if acc not in want:
                    continue
                half = len(seq) // 2
                rotated = seq[half:] + seq[:half]
                writer.writerow([acc, len(seq), terminal_inverted_repeat(rotated)])
                if rotated_fasta:
                    rotated_fasta.write(f">{acc}\n{rotated}\n")
                n += 1
                if n % 20000 == 0:
                    print(f"[rotation] {n}", file=sys.stderr, flush=True)
    if rotated_fasta:
        rotated_fasta.close()
    print(f"[rotation] wrote {n} rows to {args.out}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
