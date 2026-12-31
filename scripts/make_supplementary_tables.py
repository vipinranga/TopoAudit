#!/usr/bin/env python3
"""Build supplementary Tables S1-S5 from the analysis outputs.

Inputs are the files written by the earlier steps:

    data/ground_truth.tsv, data/split.tsv                   -> Table S1
    results/refseq_candidates_complete_circular.tsv,
    results/plsdb_candidates.tsv,
    results/candidates/candidates_amr_summary.tsv            -> Table S2
    results/candidates/candidates_amrfinder.tsv              -> Table S3
    data/external_validation.tsv,
    data/external_validation_calls.tsv,
    data/pELF_family_concordance.tsv,
    results/external_pEfa2048_calls.tsv                      -> Table S4
    results/refseq_rotation_full_comparison.tsv[.gz]         -> Table S5

Usage
-----
    python scripts/make_supplementary_tables.py --data data --results results \\
        --out results/supplementary
"""
from __future__ import annotations

import argparse
import ast
import os

import numpy as np
import pandas as pd

from topoaudit.checks import require_files

FEATURE_COLS = ["accession", "length", "gc", "tir_len", "terminal_protein_bits",
                "telomere_resolvase_bits", "terminus_homology_bits",
                "terminus_homology_match", "detectors"]

RENAME = {"accession": "Accession", "length": "Length (bp)", "gc": "GC content",
          "tir_len": "TIR length (bp)",
          "terminal_protein_bits": "Terminal protein (bits)",
          "telomere_resolvase_bits": "Telomere resolvase (bits)",
          "terminus_homology_bits": "Terminus homology (bits)",
          "terminus_homology_match": "Closest confirmed telomere",
          "detectors": "Detectors firing", "source_database": "Database",
          "organism": "Organism"}


def nov(s):
    return s.str.replace(r"^NZ_", "", regex=True).str.replace(r"\.\d+$", "", regex=True)


def parse_genes(s):
    """Genes as a list, whether the summary wrote a Python list or a string.

    Separators are stripped of surrounding space, so that a gene is matched by
    name whichever way the summary table was written.
    """
    s = str(s)
    genes = ast.literal_eval(s) if s.startswith("[") else s.split(";")
    return [str(g).strip() for g in genes if str(g).strip()]


def table_s1(data, out):
    gt = pd.read_csv(f"{data}/ground_truth.tsv", sep="\t")
    sp = pd.read_csv(f"{data}/split.tsv", sep="\t")
    t = gt.merge(sp, on="accession", how="left")
    t.to_csv(f"{out}/Table_S1_ground_truth.tsv", sep="\t", index=False)
    return t


def table_s2(data, results, out):
    rc = pd.read_csv(f"{results}/refseq_candidates_complete_circular.tsv", sep="\t")
    pc = pd.read_csv(f"{results}/plsdb_candidates.tsv", sep="\t")
    a = rc[FEATURE_COLS].copy(); a["source_database"] = "RefSeq"; a["organism"] = rc["organism"]
    b = pc[FEATURE_COLS].copy(); b["source_database"] = "PLSDB"; b["organism"] = pc["species"]
    b["accession"] = b["accession"].str.replace(r"^NZ_", "", regex=True)
    a["k"] = nov(a["accession"]); b["k"] = nov(b["accession"])
    shared = set(a["k"]) & set(b["k"])
    u = pd.concat([a, b[~b["k"].isin(shared)]], ignore_index=True)
    u["source_database"] = np.where(u["k"].isin(shared), "RefSeq and PLSDB", u["source_database"])

    amr = pd.read_csv(f"{results}/candidates/candidates_amr_summary.tsv", sep="\t")
    amr["k"] = nov(amr["Contig id"])
    amr["genes"] = amr["genes"].map(parse_genes).map(", ".join)
    u = u.merge(amr[["k", "genes"]], on="k", how="left")
    u["genes"] = u["genes"].fillna("none detected")
    u = (u.drop(columns=["k"]).rename(columns=RENAME)
          .rename(columns={"genes": "Acquired resistance genes (AMRFinderPlus)"})
          .sort_values(["Organism", "Accession"]))
    u.to_csv(f"{out}/Table_S2_candidates.tsv", sep="\t", index=False)
    return u


def table_s3(results, out):
    h = pd.read_csv(f"{results}/candidates/candidates_amrfinder.tsv", sep="\t")
    h = h[["Contig id", "Element symbol", "Element name", "Type", "Subtype", "Class",
           "Subclass", "Method", "% Coverage of reference", "% Identity to reference"]]
    h = h.rename(columns={"Contig id": "Accession", "Element symbol": "Gene",
                          "Element name": "Product",
                          "% Coverage of reference": "Coverage of reference (%)",
                          "% Identity to reference": "Identity to reference (%)"})
    h = h.sort_values(["Accession", "Gene"])
    h.to_csv(f"{out}/Table_S3_resistance_genes.tsv", sep="\t", index=False)
    return h


def table_s4(data, results, out):
    keep = ["accession", "organism", "length", "topology", "call", "detectors", "tir_len",
            "terminal_protein_bits", "terminus_homology_bits", "terminus_homology_match",
            "published_set"]
    evc = pd.read_csv(f"{data}/external_validation_calls.tsv", sep="\t")
    pe = pd.read_csv(f"{data}/pELF_family_concordance.tsv", sep="\t")
    pf = pd.read_csv(f"{results}/external_pEfa2048_calls.tsv", sep="\t")
    pf["organism"] = "Enterococcus faecalis 2048"
    pf["topology"] = "circular"
    pf["published_set"] = "cinthi2025_pEfa2048"
    s4 = pd.concat([evc[keep], pf[keep], pe[keep]], ignore_index=True)

    ev = pd.read_csv(f"{data}/external_validation.tsv", sep="\t")
    ev = ev[["accession", "replicon", "published_topology", "evidence_class",
             "evidence", "reference_doi"]]
    ev["k"] = ev["accession"].str.replace(r"\.\d+$", "", regex=True)
    s4["k"] = s4["accession"].str.replace(r"\.\d+$", "", regex=True)
    s4 = s4.merge(ev.drop(columns=["accession"]), on="k", how="left").drop(columns=["k"])
    s4["published_topology"] = s4["published_topology"].fillna("linear")
    s4["evidence_class"] = s4["evidence_class"].fillna("seq")
    s4["evidence"] = s4["evidence"].fillna("Assigned to the pELF family of linear plasmids")
    s4["reference_doi"] = s4["reference_doi"].fillna("10.1128/aac.01619-22")
    s4["detectors"] = s4["detectors"].fillna("none")
    s4["terminus_homology_match"] = s4["terminus_homology_match"].fillna("-")
    s4 = s4.rename(columns={**RENAME, "topology": "Depositor topology",
                            "call": "Call by this method",
                            "published_set": "Published set",
                            "published_topology": "Published topology",
                            "evidence_class": "Evidence class",
                            "evidence": "Experimental evidence",
                            "reference_doi": "Reference DOI",
                            "replicon": "Replicon"})
    s4.to_csv(f"{out}/Table_S4_external_validation.tsv", sep="\t", index=False)
    return s4


def rotation_table(results):
    """The deposited-and-rotated comparison, plain or gzipped."""
    plain = f"{results}/refseq_rotation_full_comparison.tsv"
    path = plain if os.path.exists(plain) else plain + ".gz"
    require_files(path)
    return pd.read_csv(path, sep="\t", low_memory=False)


def table_s5(results, out):
    cmp_ = rotation_table(results)
    big = cmp_[cmp_["length"] >= 100000]
    rows = []

    def add(name, dep, rot, denom):
        rows.append({"Detector": name, "Records as deposited": int(dep.sum()),
                     "As deposited (%)": round(100 * dep.sum() / denom, 3),
                     "Records after rotation": int(rot.sum()),
                     "After rotation (%)": round(100 * rot.sum() / denom, 3),
                     "Fired both ways": int((dep & rot).sum())})

    n = len(cmp_)
    add("Terminal inverted repeat >= 20 bp", cmp_.tir_len_dep >= 20, cmp_.tir_len_rot >= 20, n)
    add("Terminal protein gene >= 100 bits", cmp_.terminal_protein_bits_dep >= 100,
        cmp_.terminal_protein_bits_rot >= 100, n)
    add("Terminus homology >= 200 bits", cmp_.terminus_homology_bits_dep >= 200,
        cmp_.terminus_homology_bits_rot >= 200, n)
    add("Any detector (scored linear)", cmp_.call_dep.eq("linear"), cmp_.call_rot.eq("linear"), n)
    m = len(big)
    add("Terminal inverted repeat >= 20 bp (records >= 100 kb)",
        big.tir_len_dep >= 20, big.tir_len_rot >= 20, m)
    add("Terminal protein gene >= 100 bits (records >= 100 kb)",
        big.terminal_protein_bits_dep >= 100, big.terminal_protein_bits_rot >= 100, m)
    add("Terminus homology >= 200 bits (records >= 100 kb)",
        big.terminus_homology_bits_dep >= 200, big.terminus_homology_bits_rot >= 200, m)
    s5 = pd.DataFrame(rows)
    s5.to_csv(f"{out}/Table_S5_rotation_control.tsv", sep="\t", index=False)
    print(f"rotation control: {n} circular-asserted complete records, {m} of >= 100 kb")
    return s5


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default="data")
    ap.add_argument("--results", default="results")
    ap.add_argument("--out", default="results/supplementary")
    args = ap.parse_args()
    require_files(*(f"{args.results}/{f}" for f in (
        "refseq_candidates_complete_circular.tsv", "plsdb_candidates.tsv",
        "candidates/candidates_amr_summary.tsv", "candidates/candidates_amrfinder.tsv",
        "external_pEfa2048_calls.tsv")))
    os.makedirs(args.out, exist_ok=True)
    for name, t in [("S1", table_s1(args.data, args.out)),
                    ("S2", table_s2(args.data, args.results, args.out)),
                    ("S3", table_s3(args.results, args.out)),
                    ("S4", table_s4(args.data, args.results, args.out)),
                    ("S5", table_s5(args.results, args.out))]:
        print(f"Table {name}: {len(t)} rows, {t.shape[1]} columns")


if __name__ == "__main__":
    main()
