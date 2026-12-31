#!/usr/bin/env python3
"""Build the two reference sets the caller needs.

1. ``markers_db.dmnd`` - a DIAMOND database of telomere resolvase, terminal
   protein and telomere-associated protein sequences from UniProtKB. The
   The downloaded set is kept in ``data/refprot/telomere_markers.faa`` and
   reused if it is already there, so a rerun needs the network only once;
   pass ``--refresh`` to download it again.
2. ``confirmed_linear_termini_<split>.fna`` - the terminal 1 kb of each replicon in
   ``ground_truth.tsv`` whose linear topology was confirmed in the
   laboratory.  Pass ``--split train`` when building the library for a
   validation run, so that held-out replicons cannot match themselves.
"""
from __future__ import annotations

import argparse
import csv
import os
import sys
import time
import urllib.parse
import urllib.request

from topoaudit import markers, termini
from topoaudit.checks import require_files, require_tools

FAMILY_QUERIES = {
    "telomere_resolvase":
        '(protein_name:"telomere resolvase" OR protein_name:protelomerase) '
        'AND length:[300 TO 800]',
    "terminal_protein_tpg":
        '(protein_name:"telomere-protecting terminal protein" OR gene:tpg) '
        'AND length:[120 TO 350]',
    "telomere_associated_tap":
        'protein_name:"telomere-associated protein" AND length:[400 TO 1200]',
    "terminal_protein_actino":
        'protein_name:"terminal protein" AND taxonomy_name:"Mycobacteriales" '
        'AND length:[150 TO 400]',
}
MAX_PER_FAMILY = 120


def fetch_family(query: str) -> list:
    url = ("https://rest.uniprot.org/uniprotkb/stream?"
           + urllib.parse.urlencode({"query": query, "format": "fasta"}))
    with urllib.request.urlopen(url, timeout=180) as response:
        text = response.read().decode()
    entries = []
    for block in text.split("\n>"):
        if not block.strip():
            continue
        block = block if block.startswith(">") else ">" + block
        header = block.split("\n", 1)[0]
        acc = header.split("|")[1] if header.count("|") >= 2 else header[1:].split()[0]
        seq = "".join(block.split("\n")[1:])
        entries.append((acc, seq))
    return entries


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--ground-truth", default="data/ground_truth.tsv")
    ap.add_argument("--sequences", default="data/sequences/ground_truth.fna")
    ap.add_argument("--split-table", default="data/split.tsv")
    ap.add_argument("--split", choices=["all", "train"], default="all")
    ap.add_argument("--outdir", default="data")
    ap.add_argument("--refresh", action="store_true",
                    help="download the marker proteins from UniProtKB again "
                         "instead of using the copy in data/refprot/")
    args = ap.parse_args(argv)

    require_files(args.ground_truth, args.sequences, args.split_table)
    require_tools("diamond")
    os.makedirs(os.path.join(args.outdir, "refprot"), exist_ok=True)
    combined = os.path.join(args.outdir, "refprot", "telomere_markers.faa")
    if os.path.exists(combined) and not args.refresh:
        n_proteins = sum(line.startswith(">") for line in open(combined))
        sys.stderr.write(f"[refs] {n_proteins} marker proteins from {combined} "
                         "(--refresh to download them again)\n")
    else:
        with open(combined, "w") as out:
            for family, query in FAMILY_QUERIES.items():
                entries = fetch_family(query)[:MAX_PER_FAMILY]
                for acc, seq in entries:
                    out.write(f">{family}|{acc}\n{seq}\n")
                sys.stderr.write(f"[refs] {family}: {len(entries)} proteins\n")
                time.sleep(0.5)
    markers.diamond_makedb(combined, os.path.join(args.outdir, "markers_db"))

    with open(args.ground_truth) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    keep = {r["accession"] for r in rows
            if r["topology"] == "linear" and r["evidence_class"] == "lab"}
    if args.split == "train":
        with open(args.split_table) as fh:
            split = {r["accession"]: r["split"] for r in csv.DictReader(fh, delimiter="\t")}
        keep = {a for a in keep if split.get(a) == "train"}
    lib = os.path.join(args.outdir, f"confirmed_linear_termini_{args.split}.fna")
    n = termini.write_terminal_library(args.sequences, keep, lib)
    sys.stderr.write(f"[refs] {n} terminal segments from {len(keep)} replicons -> {lib}\n")


if __name__ == "__main__":
    main()
