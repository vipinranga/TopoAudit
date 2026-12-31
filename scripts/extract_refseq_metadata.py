#!/usr/bin/env python3
"""Read the depositor-asserted topology out of the RefSeq GenBank flat files.

The RefSeq plasmid release ships the same records twice: as FASTA, which is
what the scan reads, and as GenBank flat files, which carry the topology the
depositor asserted on the LOCUS line (``circular`` or ``linear``; a few
records assert neither). This script walks the flat files once and writes the
metadata table that ``scripts/analyse_calls.py`` joins to the calls.

Usage
-----
    python scripts/extract_refseq_metadata.py \\
        --gbff db/refseq/plasmid.*.genomic.gbff.gz \\
        --out data/refseq_plasmid_metadata.tsv

Output columns: accession (with version, as in the FASTA identifier),
topology, organism, division, definition.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import os
import sys

TOPOLOGIES = ("circular", "linear")


def records(path):
    """Yield one metadata row per record in a GenBank flat file."""
    opener = gzip.open if str(path).endswith(".gz") else open
    locus = {}
    definition_parts = []
    in_definition = False
    with opener(path, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("LOCUS"):
                fields = line.split()
                # LOCUS <name> <length> bp <mol> [topology] [division] [date]
                topology = next((f for f in fields if f in TOPOLOGIES), "")
                division = fields[-2] if len(fields) >= 2 else ""
                locus = {"topology": topology, "division": division,
                         "accession": "", "organism": ""}
                definition_parts = []
                in_definition = False
            elif line.startswith("DEFINITION"):
                definition_parts = [line[12:].strip()]
                in_definition = True
            elif in_definition and line.startswith(" " * 12):
                definition_parts.append(line.strip())
            else:
                in_definition = False
                if line.startswith("VERSION"):
                    parts = line.split()
                    if len(parts) > 1:
                        locus["accession"] = parts[1]
                elif line.startswith("  ORGANISM"):
                    locus["organism"] = line[12:].strip()
                elif line.startswith("//"):
                    if locus.get("accession"):
                        locus["definition"] = " ".join(definition_parts)
                        yield locus
                    locus = {}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gbff", nargs="+", required=True,
                    help="GenBank flat file(s) of the release, optionally gzipped")
    ap.add_argument("--out", default="data/refseq_plasmid_metadata.tsv")
    args = ap.parse_args(argv)

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    counts = {"circular": 0, "linear": 0, "": 0}
    n = 0
    with open(args.out, "w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["accession", "topology", "organism", "division", "definition"])
        for path in args.gbff:
            for r in records(path):
                writer.writerow([r["accession"], r["topology"], r["organism"],
                                 r["division"], r["definition"]])
                counts[r["topology"]] = counts.get(r["topology"], 0) + 1
                n += 1
            sys.stderr.write(f"[metadata] {os.path.basename(path)}: {n} records so far\n")
    print(f"wrote {args.out}: {n} records "
          f"({counts.get('circular', 0)} circular, {counts.get('linear', 0)} linear, "
          f"{counts.get('', 0)} with no assertion)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
