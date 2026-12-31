#!/usr/bin/env python3
"""Rerun the calling rule over the curated tables and over a finished run.

Needs only the files in ``data/``: no download, BLAST+ or DIAMOND. The stored
detector values are passed through the calling rule again and compared with
the stored calls. It does not recompute the detector values from sequence;
``scripts/check_against_paper.py`` does that comparison for a finished run.

No supplementary tables are shipped in this repository: they are built by
``scripts/make_supplementary_tables.py`` into ``results/supplementary``. When
that folder exists the tables are checked too, and when it does not those
checks are reported as not yet run.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import sys

from make_split import draw_split
from topoaudit.classify import call_topology, confusion, metrics


def read(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main(argv=None) -> int:
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", default=root, help="repository folder")
    ap.add_argument("--supplementary",
                    help="folder holding the built Tables S1-S5 "
                         "(default: results/supplementary under --root)")
    args = ap.parse_args(argv)
    data = os.path.join(args.root, "data")
    supp = args.supplementary or os.path.join(args.root, "results", "supplementary")
    failures = 0

    def check(name, ok):
        nonlocal failures
        failures += not ok
        print(f"{'PASS' if ok else 'FAIL'}  {name}")

    def call(r, tir="tir_len", tp="terminal_protein_bits", term="terminus_homology_bits"):
        return call_topology(int(float(r[tir])), float(r[tp]), float(r[term]))

    truth = read(f"{data}/ground_truth.tsv")
    split = {r["accession"]: r["split"] for r in read(f"{data}/split.tsv")}
    check(f"split redrawn from the fixed seed ({len(split)} replicons)", draw_split(truth) == split)

    feats = read(f"{data}/ground_truth_features.tsv")
    check("feature table agrees with the ground truth and split",
          {(r["accession"], r["truth"], r["split"]) for r in feats}
          == {(r["accession"], r["topology"], split[r["accession"]]) for r in truth})
    with open(f"{data}/expected_results.json") as fh:
        published = json.load(fh)["ground_truth"]
    for part in ("train", "heldout", "all"):
        rows = [r for r in feats if part in ("all", r["split"])]
        m = metrics(*confusion((r["truth"], call(r).topology) for r in rows))
        print(f"      {part}: sensitivity {m['sensitivity']:.3f}, specificity "
              f"{m['specificity']:.3f} (n = {len(rows)})")
    heldout = [r for r in feats if r["split"] == "heldout"]
    m = metrics(*confusion((r["truth"], call(r).topology) for r in heldout))
    check(f"held-out sensitivity {m['sensitivity']:.3f} and specificity "
          f"{m['specificity']:.3f} as published",
          abs(m["sensitivity"] - published["heldout_sensitivity"]) < 1e-3
          and abs(m["specificity"] - published["heldout_specificity"]) < 1e-3)

    for name in ("external_validation_calls", "pELF_family_concordance"):
        rows = read(f"{data}/{name}.tsv")
        got = [call(r) for r in rows]
        check(f"{name}: {sum(c.topology == 'linear' for c in got)} of {len(rows)} called linear",
              all((c.topology, ";".join(c.detectors)) == (r["call"], r["detectors"])
                  for c, r in zip(got, rows)))

    if not os.path.isdir(supp):
        print(f"SKIP  Tables S1-S5: {supp} does not exist yet. Build them with "
              "scripts/make_supplementary_tables.py (README section 10).")
        print(f"{failures} check(s) failed" if failures else "All checks passed")
        return int(failures > 0)

    s1 = read(f"{supp}/Table_S1_ground_truth.tsv")
    check(f"Table S1 agrees with the ground truth ({len(s1)} rows)",
          s1 == [{**r, "split": split[r["accession"]]} for r in truth])
    s2 = read(f"{supp}/Table_S2_candidates.tsv")
    cols = ("TIR length (bp)", "Terminal protein (bits)", "Terminus homology (bits)")
    check(f"Table S2: all {len(s2)} candidates called linear by the listed detectors",
          all(call(r, *cols).topology == "linear"
              and ";".join(call(r, *cols).detectors) == r["Detectors firing"] for r in s2))
    s4 = read(f"{supp}/Table_S4_external_validation.tsv")
    check(f"Table S4: {len(s4)} published plasmids, calls reproduced",
          all(call(r, *cols).topology == r["Call by this method"] for r in s4))
    with_genes = {r["Accession"] for r in s2
                  if r["Acquired resistance genes (AMRFinderPlus)"] != "none detected"}
    s3 = read(f"{supp}/Table_S3_resistance_genes.tsv")
    genes = {}
    for r in s3:
        genes.setdefault(r["Accession"], set()).add(r["Gene"])
    check(f"Tables S2 and S3 agree on resistance genes ({len(with_genes)} plasmids)",
          all(set(r["Acquired resistance genes (AMRFinderPlus)"].split(", "))
              <= genes.get(r["Accession"].replace("NZ_", ""), set())
              | genes.get(r["Accession"], set()) | genes.get("NZ_" + r["Accession"], set())
              for r in s2 if r["Accession"] in with_genes))

    print(f"{failures} check(s) failed" if failures else "All checks passed")
    return int(failures > 0)


if __name__ == "__main__":
    sys.exit(main())
