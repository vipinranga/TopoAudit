#!/usr/bin/env python3
"""Collapse the AMRFinderPlus report on the candidates to one row per replicon.

AMRFinderPlus reports one row per hit and includes virulence and stress
(metal and biocide) elements as well as acquired resistance genes. Table S2,
Table S3 and Figure 2b count acquired antibiotic resistance only, so rows
whose ``Type`` is not ``AMR`` are dropped here.

Usage
-----
    python scripts/summarise_amr.py \\
        --amrfinder results/candidates/candidates_amrfinder.tsv \\
        --out results/candidates/candidates_amr_summary.tsv

Output columns: ``Contig id``, ``n_genes``, ``genes``.
"""
from __future__ import annotations

import argparse
import os

import pandas as pd

CONTIG_COLS = ("Contig id", "Contig_id", "Contig")
SYMBOL_COLS = ("Element symbol", "Gene symbol")
TYPE_COLS = ("Type", "Element type")


def pick(df, names, label):
    for n in names:
        if n in df.columns:
            return n
    raise SystemExit(f"topoaudit: no {label} column in the AMRFinderPlus report; "
                     f"looked for {', '.join(names)}")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--amrfinder", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args(argv)

    os.makedirs(os.path.dirname(os.path.abspath(args.out)) or ".", exist_ok=True)
    df = pd.read_csv(args.amrfinder, sep="\t", low_memory=False)
    contig = pick(df, CONTIG_COLS, "contig")
    symbol = pick(df, SYMBOL_COLS, "gene symbol")
    etype = pick(df, TYPE_COLS, "element type")

    amr = df[df[etype].astype(str).str.upper() == "AMR"]
    grouped = (amr.groupby(contig)[symbol]
                  .apply(lambda s: sorted(set(s.astype(str))))
                  .reset_index())
    grouped.columns = ["Contig id", "genes"]
    grouped["n_genes"] = grouped["genes"].map(len)
    grouped["genes"] = grouped["genes"].map(";".join)
    grouped = grouped[["Contig id", "n_genes", "genes"]].sort_values("Contig id")
    grouped.to_csv(args.out, sep="\t", index=False)
    print(f"wrote {args.out}: {len(grouped)} replicons carrying an acquired "
          f"resistance gene, {int(grouped['n_genes'].sum())} genes in all "
          f"(from {len(amr)} AMR rows of {len(df)} reported elements)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
