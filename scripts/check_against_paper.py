#!/usr/bin/env python3
"""Compare a completed run with the values the paper reports.

No result files are shipped in this repository: everything in ``results/`` is
made by running the code. This script is how a reader checks that what their
own run produced is what the manuscript says, value by value. The published
values are in ``data/expected_results.json``, taken from the manuscript and
its Table 1 and Tables S1-S5.

Whatever has not been run yet is reported as such and not counted as a
failure, so the script is useful after the ground-truth evaluation alone as
well as after the full analysis.

Usage
-----
    python scripts/check_against_paper.py --results results
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import os

EXPECTED = "data/expected_results.json"


class Report:
    def __init__(self):
        self.failed = 0
        self.checked = 0
        self.skipped = 0

    def compare(self, name, got, want, tolerance=0.0):
        self.checked += 1
        if isinstance(want, float) or isinstance(got, float):
            ok = got is not None and abs(float(got) - float(want)) <= max(tolerance, 1e-9)
        else:
            ok = got == want
        self.failed += not ok
        suffix = "" if ok else f" (paper: {want})"
        print(f"{'PASS' if ok else 'FAIL'}  {name}: {got}{suffix}")

    def skip(self, name, why):
        self.skipped += 1
        print(f"SKIP  {name}: {why}")


def read_tsv(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", default="results")
    ap.add_argument("--expected", default=EXPECTED)
    args = ap.parse_args(argv)
    want = json.load(open(args.expected))
    r = Report()
    res = args.results

    # 1. the ground-truth evaluation
    path = f"{res}/classifier_evaluation.json"
    if os.path.exists(path):
        ev = json.load(open(path))
        g = want["ground_truth"]
        r.compare("held-out sensitivity", ev["main"]["heldout"]["sensitivity"],
                  g["heldout_sensitivity"], 1e-3)
        r.compare("held-out specificity", ev["main"]["heldout"]["specificity"],
                  g["heldout_specificity"], 1e-3)
        loo = ev["main"]["loo"]
        r.compare("leave-one-out sensitivity", loo["sensitivity"],
                  g["loo_sensitivity"], 1e-3)
        r.compare("leave-one-out specificity", loo["specificity"],
                  g["loo_specificity"], 1e-3)
    else:
        r.skip("ground-truth evaluation", f"{path} not made yet (README section 2)")

    # 2. the published plasmids and pEfa2048
    path = f"{res}/pEfa2048_calls.tsv"
    alt = f"{res}/external_pEfa2048_calls.tsv"
    path = path if os.path.exists(path) else alt
    if os.path.exists(path):
        rows = read_tsv(path)
        r.compare("pEfa2048 call", rows[0]["call"] if rows else None,
                  want["published_sets"]["pEfa2048_call"])
    else:
        r.skip("pEfa2048", "not scanned yet (README section 9)")

    # 3. the two database scans
    path = f"{res}/refseq_summary.json"
    if os.path.exists(path):
        s = json.load(open(path))
        w = want["refseq"]
        ct = s["crosstab_complete"]
        circ = ct["circular_or_unresolved"]["circular"] + ct["linear"]["circular"]
        lin = ct["circular_or_unresolved"]["linear"] + ct["linear"]["linear"]
        r.compare("RefSeq records scanned", s["records_scanned"], w["records_scanned"])
        r.compare("RefSeq complete records", s["by_rectype"]["complete"],
                  w["complete_records"])
        r.compare("RefSeq complete records asserted circular", circ,
                  w["complete_circular_asserted"])
        r.compare("of those, scoring linear", ct["linear"]["circular"],
                  w["complete_circular_asserted_scoring_linear"])
        r.compare("RefSeq complete records asserted linear", lin,
                  w["complete_linear_asserted"])
        r.compare("of those, scoring linear", ct["linear"]["linear"],
                  w["complete_linear_asserted_scoring_linear"])
        r.compare("RefSeq candidates", s["candidates_complete_not_labelled_linear"],
                  w["candidates"])
    else:
        r.skip("RefSeq scan", f"{path} not made yet (README sections 5 and 6)")

    path = f"{res}/plsdb_summary.json"
    if os.path.exists(path):
        s = json.load(open(path))
        w = want["plsdb"]
        ct = s["crosstab_complete"]
        r.compare("PLSDB records scanned", s["records_scanned"], w["records_scanned"])
        r.compare("PLSDB records asserted circular",
                  ct["circular_or_unresolved"]["circular"] + ct["linear"]["circular"],
                  w["circular_asserted"])
        r.compare("of those, scoring linear", ct["linear"]["circular"],
                  w["circular_asserted_scoring_linear"])
        r.compare("PLSDB records asserted linear",
                  ct["circular_or_unresolved"]["linear"] + ct["linear"]["linear"],
                  w["linear_asserted"])
        r.compare("of those, scoring linear", ct["linear"]["linear"],
                  w["linear_asserted_scoring_linear"])
    else:
        r.skip("PLSDB scan", f"{path} not made yet (README sections 5 and 6)")

    # 4. the candidate sets
    rc = f"{res}/refseq_candidates_complete_circular.tsv"
    pc = f"{res}/plsdb_candidates.tsv"
    if os.path.exists(rc) and os.path.exists(pc):
        def keys(rows):
            return {row["accession"].replace("NZ_", "").rsplit(".", 1)[0] for row in rows}
        a, b = keys(read_tsv(rc)), keys(read_tsv(pc))
        w = want["candidates"]
        r.compare("candidate replicons in the two databases together", len(a | b),
                  w["union"])
        r.compare("candidates found in both databases", len(a & b),
                  w["shared_between_databases"])
    else:
        r.skip("candidate sets", "not built yet (README section 6)")

    # 5. resistance genes
    path = f"{res}/candidates/candidates_amr_summary.tsv"
    hits = f"{res}/candidates/candidates_amrfinder.tsv"
    if os.path.exists(path):
        rows = read_tsv(path)
        w = want["candidates"]
        r.compare("candidates carrying an acquired resistance gene", len(rows),
                  w["carrying_acquired_resistance"])
        if os.path.exists(hits):
            amr = [h for h in read_tsv(hits) if h.get("Type", "").upper() == "AMR"]
            r.compare("AMRFinderPlus hits on the candidates", len(amr),
                      w["amrfinder_hits"])
    else:
        r.skip("resistance genes", "AMRFinderPlus not run yet (README section 8)")

    # 6. the rotation control
    plain = f"{res}/refseq_rotation_full_comparison.tsv"
    path = plain if os.path.exists(plain) else plain + ".gz"
    if os.path.exists(path):
        rows = read_tsv(path)
        w = want["rotation_control"]

        def fired(col, threshold):
            return sum(float(row[col] or 0) >= threshold for row in rows)

        r.compare("records in the rotation control", len(rows), w["records"])
        r.compare("terminal inverted repeat, as deposited", fired("tir_len_dep", 20),
                  w["tir_deposited"])
        r.compare("terminal inverted repeat, after rotation", fired("tir_len_rot", 20),
                  w["tir_rotated"])
        r.compare("terminal protein, as deposited",
                  fired("terminal_protein_bits_dep", 100), w["terminal_protein_deposited"])
        r.compare("terminal protein, after rotation",
                  fired("terminal_protein_bits_rot", 100), w["terminal_protein_rotated"])
        r.compare("terminus homology, as deposited",
                  fired("terminus_homology_bits_dep", 200),
                  w["terminus_homology_deposited"])
        r.compare("terminus homology, after rotation",
                  fired("terminus_homology_bits_rot", 200), w["terminus_homology_rotated"])
        r.compare("scored linear as deposited",
                  sum(row["call_dep"] == "linear" for row in rows),
                  w["any_detector_deposited"])
        r.compare("scored linear after rotation",
                  sum(row["call_rot"] == "linear" for row in rows),
                  w["any_detector_rotated"])
    else:
        r.skip("rotation control", "not run yet (README section 7)")

    print(f"\n{r.checked - r.failed} of {r.checked} values match the paper; "
          f"{r.skipped} step(s) not run yet")
    if r.failed:
        print("A difference is not necessarily an error: a later RefSeq release "
              "holds records that did not exist when the paper was written. "
              "Check which release was downloaded before reading anything into it.")
    return int(r.failed > 0)


if __name__ == "__main__":
    raise SystemExit(main())
