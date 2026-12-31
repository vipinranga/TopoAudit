#!/usr/bin/env python3
"""Assemble the candidate sets and the inputs the later steps need.

``scripts/analyse_calls.py`` writes one annotated call table per database.
This script turns those into the four files the rotation control, the
resistance annotation, the supplementary tables and Figure 2 read:

``results/refseq_candidates_complete_circular.tsv``
``results/plsdb_candidates.tsv``
    the conservative candidate set of each database: complete records whose
    depositor topology is not ``linear`` and which score linear with support
    from the terminal-protein or terminus-homology detector. The terminal
    inverted repeat alone is not enough, because the rotation control shows
    it firing on rotated sequences.
``results/circular_asserted_complete.txt``
    the accessions of every complete RefSeq record asserted to be circular,
    which is the denominator of the rotation control.
``results/candidates/candidates.fna``
    the sequences of the union of the two candidate sets, the input to
    AMRFinderPlus.

Usage
-----
    python scripts/make_candidate_sets.py \\
        --refseq-calls results/refseq_calls_annotated.tsv \\
        --plsdb-calls results/plsdb_calls_annotated.tsv \\
        --fasta db/refseq/plasmid.*.genomic.fna.gz db/plsdb/plsdb.fna \\
        --out results
"""
from __future__ import annotations

import argparse
import os

import pandas as pd

from topoaudit.fastaio import iter_fasta

SUPPORTED = ("TP", "TERM")


def candidates(path: str) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", low_memory=False)
    df["detectors"] = df["detectors"].fillna("")
    topology = df["topology"].fillna("unspecified")
    supported = df["detectors"].str.contains("TP") | df["detectors"].str.contains("TERM")
    keep = (df["rectype"] == "complete") & (df["call"] == "linear") \
        & (topology != "linear") & supported
    return df[keep].copy()


def strip(series: pd.Series) -> pd.Series:
    return (series.astype(str).str.replace(r"^NZ_", "", regex=True)
                  .str.replace(r"\.\d+$", "", regex=True))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--refseq-calls", required=True)
    ap.add_argument("--plsdb-calls", required=True)
    ap.add_argument("--fasta", nargs="+", required=True,
                    help="every FASTA scanned, for extracting the candidate sequences")
    ap.add_argument("--out", default="results")
    args = ap.parse_args(argv)

    os.makedirs(os.path.join(args.out, "candidates"), exist_ok=True)

    refseq = pd.read_csv(args.refseq_calls, sep="\t", low_memory=False)
    circular = refseq[(refseq["rectype"] == "complete")
                      & (refseq["topology"].fillna("unspecified") == "circular")]
    acc_path = os.path.join(args.out, "circular_asserted_complete.txt")
    circular["accession"].to_csv(acc_path, index=False, header=False)
    print(f"wrote {acc_path}: {len(circular)} complete records asserted circular")

    rc = candidates(args.refseq_calls)
    rc_path = os.path.join(args.out, "refseq_candidates_complete_circular.tsv")
    rc.to_csv(rc_path, sep="\t", index=False)

    pc = candidates(args.plsdb_calls)
    if "species" not in pc.columns:
        pc["species"] = pc.get("organism", "")
    pc_path = os.path.join(args.out, "plsdb_candidates.tsv")
    pc.to_csv(pc_path, sep="\t", index=False)

    # Counted on the accession with the NZ_ prefix and the version stripped,
    # because the same replicon appears under different prefixes in the two
    # databases, and PLSDB keeps more than one version of a few records.
    rk, pk = set(strip(rc["accession"])), set(strip(pc["accession"]))
    shared = rk & pk
    union = len(rk | pk)
    print(f"wrote {rc_path}: {len(rc)} candidates ({len(rk)} distinct replicons)")
    print(f"wrote {pc_path}: {len(pc)} candidates ({len(pk)} distinct replicons)")
    print(f"{len(shared)} shared, {union} replicons in the union")

    wanted = {}
    for acc in list(rc["accession"]) + list(pc["accession"]):
        wanted.setdefault(strip(pd.Series([acc])).iloc[0], acc)
    fna = os.path.join(args.out, "candidates", "candidates.fna")
    seen = set()
    with open(fna, "w") as out:
        for path in args.fasta:
            for name, _desc, seq in iter_fasta(path):
                key = strip(pd.Series([name])).iloc[0]
                if key in wanted and key not in seen:
                    seen.add(key)
                    out.write(f">{wanted[key]}\n{seq}\n")
    print(f"wrote {fna}: {len(seen)} of {union} candidate sequences")
    if len(seen) != union:
        missing = sorted(set(wanted) - seen)
        print("not found in the FASTA input: " + ", ".join(missing[:20]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
