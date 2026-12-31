#!/usr/bin/env python3
"""Write the PLSDB metadata table the analysis joins to the PLSDB calls.

PLSDB distributes one row per nucleotide record in ``nuccore.csv``, with the
depositor's topology in ``NUCCORE_Topology``, and the host of each record in
``taxonomy.csv``, joined on ``TAXONOMY_UID``. This script pulls out the
columns the later steps need, under the names they expect, and prints the
PLSDB release string from the archive's README so that the version scanned is
on the record.

Usage
-----
    python scripts/extract_plsdb_metadata.py \\
        --nuccore db/plsdb/nuccore.csv \\
        --taxonomy db/plsdb/taxonomy.csv \\
        --readme db/plsdb/README.md \\
        --out data/plsdb_metadata.tsv

Output columns: accession, topology, species, organism, rectype.
"""
from __future__ import annotations

import argparse
import os
import re

import pandas as pd


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--nuccore", required=True, help="nuccore.csv from the metadata archive")
    ap.add_argument("--taxonomy", help="taxonomy.csv from the same archive (optional; "
                                       "without it the species column repeats the "
                                       "record description)")
    ap.add_argument("--readme", help="README.md from the same archive, for the version")
    ap.add_argument("--out", default="data/plsdb_metadata.tsv")
    args = ap.parse_args(argv)

    nuc = pd.read_csv(args.nuccore, low_memory=False)
    for column in ("NUCCORE_ACC", "NUCCORE_Topology"):
        if column not in nuc.columns:
            raise SystemExit(f"topoaudit: {args.nuccore} has no {column} column")

    species = nuc.get("NUCCORE_Description", pd.Series("", index=nuc.index)).astype(str)
    if args.taxonomy and os.path.exists(args.taxonomy):
        tax = pd.read_csv(args.taxonomy, low_memory=False)
        if {"TAXONOMY_UID", "TAXONOMY_species"} <= set(tax.columns):
            joined = nuc.merge(tax.drop_duplicates("TAXONOMY_UID")[
                ["TAXONOMY_UID", "TAXONOMY_species"]], on="TAXONOMY_UID", how="left")
            species = joined["TAXONOMY_species"].fillna(species)

    out = pd.DataFrame({
        "accession": nuc["NUCCORE_ACC"].astype(str),
        "topology": nuc["NUCCORE_Topology"].astype(str).str.lower().str.strip(),
        "species": species.astype(str),
    })
    out["organism"] = out["species"]
    # PLSDB states the completeness of every record, so the accession-prefix
    # guess that analyse_calls.py needs for the RefSeq release is not used
    # here. PLSDB holds plasmid records rather than draft-assembly contigs;
    # the few rows with no value are complete records whose field is unset.
    completeness = nuc.get("NUCCORE_Completeness", pd.Series("complete", index=nuc.index))
    out["rectype"] = completeness.astype(str).str.lower().map(
        {"complete": "complete"}).fillna("complete")
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    out.to_csv(args.out, sep="\t", index=False)

    release = ""
    if args.readme and os.path.exists(args.readme):
        text = open(args.readme, errors="replace").read()
        match = re.search(r"PLSDB version\s*([0-9A-Za-z_.]+)", text)
        release = match.group(1) if match else ""
    print(f"wrote {args.out}: {len(out)} records"
          + (f"; PLSDB version {release}" if release else ""))
    print(out["topology"].value_counts().to_string())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
