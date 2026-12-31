#!/usr/bin/env python3
"""Evaluate the topology caller on the curated ground-truth set.

Four evaluations are reported, all with the thresholds fixed in
``topoaudit.classify``:

``train`` / ``heldout`` / ``all``
    the terminal-segment library is built from the TRAINING split only, so
    the held-out replicons are scored against a library that contains none
    of them;
``loo``
    leave-one-out: the library holds every confirmed linear replicon, and a
    replicon's hits to its own terminal segments are discarded, which is
    equivalent to rebuilding the library without it;
``leave_one_taxon_out``
    as ``loo``, but every replicon of the same taxon group is discarded from
    the library as well, so a whole architecture is withheld at once.

The terminal inverted repeat and terminal-protein detectors do not depend on
the library, so their values are read from the feature table written by
``scan.py``; only the terminus-homology detector is recomputed for each
evaluation.

Usage
-----
    python scripts/evaluate.py \\
        --features data/ground_truth_features.tsv \\
        --sequences data/sequences/ground_truth.fna \\
        --out results/classifier_evaluation.json
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import sys
import tempfile


from topoaudit.checks import require_files, require_tools
from topoaudit.classify import TERM_MIN, call_topology, confusion, metrics
from topoaudit.termini import (blast_termini, summarise_terminal_hits,
                             write_query_termini, write_terminal_library)


def read_features(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def term_hits(sequences, library_accessions, workdir, threads):
    """BLAST every replicon's termini against a library; return the hits file."""
    lib = os.path.join(workdir, "library.fna")
    qry = os.path.join(workdir, "query.fna")
    out = os.path.join(workdir, "hits.tsv")
    write_terminal_library(sequences, library_accessions, lib)
    write_query_termini(sequences, qry)
    blast_termini(qry, lib, out, threads=threads)
    return out


def best_hits(hits_tsv, forbidden=None):
    """Best anchored terminal hit per replicon, self and forbidden matches
    removed BEFORE the maximum is taken, so that a withheld relative cannot
    be replaced by itself."""
    best = summarise_terminal_hits(hits_tsv, exclude_self=True)
    if not forbidden:
        return best
    # recompute, dropping every library member the query may not match
    with open(hits_tsv) as fh:
        rows = [l.rstrip("\n").split("\t") for l in fh]
    allowed = os.path.join(os.path.dirname(hits_tsv), "allowed.tsv")
    with open(allowed, "w") as out:
        for p in rows:
            qacc = p[0].rsplit("|", 1)[0]
            sacc = p[1].rsplit("|", 1)[0]
            if sacc in forbidden.get(qacc, ()):
                continue
            out.write("\t".join(p) + "\n")
    keep = summarise_terminal_hits(allowed, exclude_self=True)
    return keep


def evaluate(rows, hits_tsv, forbidden=None):
    """forbidden: accession -> set of library accessions it may not match."""
    best = best_hits(hits_tsv, forbidden)
    pairs = []
    for r in rows:
        hit = best.get(r["accession"])
        bits = hit[0] if hit is not None else 0.0
        call = call_topology(tir_len=int(float(r["tir_len"] or 0)),
                             terminal_protein_bits=float(r["terminal_protein_bits"] or 0),
                             terminus_homology_bits=bits)
        pairs.append((r["truth"], call.topology))
    return metrics(*confusion(pairs))


def fmt(value):
    """A metric with no cases to measure is undefined, not zero."""
    return "  n/a" if value != value else f"{value:.3f}"


def json_safe(value):
    """Undefined ratios (0/0) become null: NaN is not valid JSON."""
    if isinstance(value, dict):
        return {k: json_safe(v) for k, v in value.items()}
    if isinstance(value, list):
        return [json_safe(v) for v in value]
    return None if isinstance(value, float) and value != value else value


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--features", default="data/ground_truth_features.tsv")
    ap.add_argument("--sequences", default="data/sequences/ground_truth.fna")
    ap.add_argument("--out", default="results/classifier_evaluation.json")
    ap.add_argument("--threads", type=int, default=4)
    args = ap.parse_args()

    require_files(args.features, args.sequences)
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    require_tools("makeblastdb", "blastn")
    rows = read_features(args.features)
    linear = [r for r in rows if r["truth"] == "linear"]
    train_linear = [r["accession"] for r in linear if r["split"] == "train"]
    all_linear = [r["accession"] for r in linear]
    taxon = {r["accession"]: r["taxon"] for r in rows}

    result = {"term_min": TERM_MIN, "n": len(rows),
              "n_linear": len(linear), "n_circular": len(rows) - len(linear)}

    with tempfile.TemporaryDirectory() as td:
        # library from the training split only
        hits_train = term_hits(args.sequences, train_linear, td, args.threads)
        result["main"] = {
            "train": evaluate([r for r in rows if r["split"] == "train"], hits_train),
            "heldout": evaluate([r for r in rows if r["split"] == "heldout"], hits_train),
            "all": evaluate(rows, hits_train),
        }

    with tempfile.TemporaryDirectory() as td:
        # library from every confirmed linear replicon
        hits_all = term_hits(args.sequences, all_linear, td, args.threads)
        result["main"]["loo"] = evaluate(rows, hits_all)
        per_taxon = []
        for tx in sorted({t for t in taxon.values()}):
            members = {a for a, t in taxon.items() if t == tx}
            forbidden = {a: members for a in members}
            sub = [r for r in rows if taxon[r["accession"]] == tx]
            m = evaluate(sub, hits_all, forbidden)
            m["taxon"] = tx
            m["n"] = len(sub)
            per_taxon.append(m)
        result["leave_one_taxon_out"] = per_taxon

    with open(args.out, "w") as fh:
        json.dump(json_safe(result), fh, indent=2, allow_nan=False)
    print(json.dumps(result["main"], indent=2))
    for m in result["leave_one_taxon_out"]:
        print(f"{m['taxon']:>16}  n={m['n']:>3}  "
              f"sens={fmt(m['sensitivity'])}  spec={fmt(m['specificity'])}")


if __name__ == "__main__":
    main()
