#!/usr/bin/env python3
"""Join topology calls to depositor-asserted topology and resistance genes.

Takes the per-replicon call table written by ``scripts/scan.py`` and produces
the tables and counts reported in the manuscript:

* a cross-tabulation of the call against the depositor's topology assertion,
  separately for complete records and for draft-assembly (WGS) contigs;
* the subset of replicons deposited as circular (or with no assertion) that
  score linear with support from a terminal-protein or terminus-homology
  detector, which is the conservative candidate set;
* resistance gene carriage for those candidates and for the background.

Record-type classification
--------------------------
The RefSeq plasmid release mixes complete replicons with plasmid contigs from
draft assemblies. A contig is a fragment of a replicon, so its LOCUS topology
field carries no information and its ends are assembly breakpoints rather than
molecule ends. Contigs are therefore reported separately and excluded from the
main analysis. Accessions beginning ``NC_``, ``NZ_CP``, ``NZ_AP``, ``NZ_LR``,
``NZ_LT``, ``NZ_OU``, ``NZ_OW`` or ``NZ_CA`` are treated as complete; the rest
(WGS accessions, four letters plus digits) as contigs.

That rule is only needed where the source says nothing about completeness, as
in the RefSeq release. When the metadata table carries a ``rectype`` column it
is used instead, which is what happens for PLSDB: PLSDB records every entry's
``NUCCORE_Completeness``, so no accession has to be guessed at.

Resistance genes
----------------
PLSDB distributes AMRFinderPlus and RGI annotations. Only the AMRFinderPlus
rows are used, so that numerator and denominator come from one tool, and
drug classes that are not antibiotics (metals, biocides) are excluded.

Usage
-----
    python scripts/analyse_calls.py \
        --calls results/refseq_calls.tsv \
        --metadata data/refseq_plasmid_metadata.tsv \
        --plsdb-nuccore plsdb/nuccore.csv \
        --plsdb-amr plsdb/amr.tsv \
        --out-prefix results/refseq
"""
from __future__ import annotations

import argparse
import json
import os

import pandas as pd

COMPLETE_PREFIXES = ("NC_", "NZ_CP", "NZ_AP", "NZ_LR", "NZ_LT", "NZ_OU", "NZ_OW", "NZ_CA")

# AMRFinderPlus drug_class values that are not antibiotics.
NON_ANTIBIOTIC_CLASSES = {
    "COPPER", "MERCURY", "ARSENIC", "SILVER", "ZINC", "NICKEL", "TELLURIUM",
    "CADMIUM", "GOLD", "QUATERNARY AMMONIUM", "ACID", "BIOCIDE", "IRON",
    "ANTIMONY", "LEAD", "CHROMIUM", "SODIUM", "MANGANESE", "COBALT", "SELENIUM",
}


def record_type(accession: str) -> str:
    return "complete" if accession.startswith(COMPLETE_PREFIXES) else "wgs_contig"


def strip_version(series: pd.Series) -> pd.Series:
    return series.astype(str).str.replace(r"\.\d+$", "", regex=True)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--calls", required=True)
    ap.add_argument("--metadata", required=True,
                    help="TSV with accession and topology columns")
    ap.add_argument("--plsdb-nuccore", help="PLSDB nuccore.csv (optional)")
    ap.add_argument("--plsdb-amr", help="PLSDB amr.tsv (optional)")
    ap.add_argument("--out-prefix", required=True)
    args = ap.parse_args(argv)

    os.makedirs(os.path.dirname(os.path.abspath(args.out_prefix)) or ".", exist_ok=True)
    calls = pd.read_csv(args.calls, sep="\t", low_memory=False)
    meta = pd.read_csv(args.metadata, sep="\t", low_memory=False)
    calls["acc"] = strip_version(calls["accession"])
    meta["acc"] = strip_version(meta["accession"])
    keep = [c for c in ("acc", "topology", "organism", "division", "definition",
                        "rectype", "species")
            if c in meta.columns]
    merged = calls.merge(meta.drop_duplicates("acc")[keep], on="acc", how="left")
    if "rectype" in merged.columns:
        merged["rectype"] = merged["rectype"].fillna(
            merged["accession"].map(record_type))
    else:
        merged["rectype"] = merged["accession"].map(record_type)
    merged["detectors"] = merged["detectors"].fillna("")

    summary: dict[str, object] = {
        "records_scanned": int(len(merged)),
        "unmatched_metadata": int(merged["topology"].isna().sum()),
        "by_rectype": merged["rectype"].value_counts().to_dict(),
    }

    for rt in ("complete", "wgs_contig"):
        part = merged[merged["rectype"] == rt]
        ct = pd.crosstab(part["topology"].fillna("unspecified"), part["call"])
        summary[f"crosstab_{rt}"] = json.loads(ct.to_json())

    complete = merged[merged["rectype"] == "complete"]
    supported = complete["detectors"].str.contains("TP") | complete["detectors"].str.contains("TERM")
    cand = complete[(complete["call"] == "linear")
                    & (complete["topology"].fillna("unspecified") != "linear")
                    & supported]
    cand.to_csv(f"{args.out_prefix}_candidates.tsv", sep="\t", index=False)
    summary["candidates_complete_not_labelled_linear"] = int(len(cand))

    if args.plsdb_nuccore and args.plsdb_amr:
        nuc = pd.read_csv(args.plsdb_nuccore, low_memory=False)
        amr = pd.read_csv(args.plsdb_amr, sep="\t", low_memory=False)
        amr = amr[amr["analysis_software_name"] == "amrfinderplus"]
        amr = amr[~amr["drug_class"].astype(str).str.upper().isin(NON_ANTIBIOTIC_CLASSES)]
        genes = amr.groupby("NUCCORE_ACC")["gene_symbol"].apply(lambda s: ";".join(sorted(set(s))))
        in_plsdb = set(nuc["NUCCORE_ACC"].astype(str))
        with_amr = set(genes.index)

        cand = cand.copy()
        cand["in_plsdb"] = cand["accession"].isin(in_plsdb)
        cand["amr_genes"] = cand["accession"].map(genes)
        cand.to_csv(f"{args.out_prefix}_candidates.tsv", sep="\t", index=False)
        summary["candidates_in_plsdb"] = int(cand["in_plsdb"].sum())
        summary["candidates_with_amr"] = int(cand["amr_genes"].notna().sum())

        known = complete[complete["accession"].isin(in_plsdb)].copy()
        known["amr"] = known["accession"].isin(with_amr)
        rates = (known.groupby(["topology", "call"])
                      .agg(n=("accession", "size"), with_amr=("amr", "sum")))
        rates["pct_amr"] = (100 * rates["with_amr"] / rates["n"]).round(1)
        summary["amr_rates_complete_in_plsdb"] = json.loads(rates.reset_index().to_json(orient="records"))

    merged.to_csv(f"{args.out_prefix}_calls_annotated.tsv", sep="\t", index=False)
    with open(f"{args.out_prefix}_summary.json", "w") as fh:
        json.dump(summary, fh, indent=1)
    print(json.dumps(summary, indent=1)[:4000])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
