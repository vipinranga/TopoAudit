"""Apply the topology caller to a set of replicon sequences.

Usage:
    topoaudit --fasta a.fna.gz [b.fna.gz ...] \
        --library confirmed_linear_termini.fna \
        --markers markers.dmnd --out results/scan --threads 4

Writes ``<out>_calls.tsv``: one row per replicon with every feature and the
topology call, and ``<out>_linear.fna`` with the sequences called linear.
"""
from __future__ import annotations

import argparse
import csv
import os
import sys
from multiprocessing import Pool


from . import __version__, classify, markers, termini
from .checks import require_files, require_tools
from .fastaio import iter_fasta
from .features import gc_fraction, revcomp
from .tir import terminal_inverted_repeat

TERMINAL_LEN = 1000
PROTEIN_WINDOW = 25_000


def _tir_job(item):
    name, seq = item
    return name, terminal_inverted_repeat(seq), len(seq), gc_fraction(seq)


def pass1(fasta_paths, out_prefix, threads):
    """Stream the input once: TIR per record, plus the files later steps need."""
    basic = {}
    term_path = out_prefix + "_query_termini.fna"
    with open(term_path, "w") as term, Pool(threads) as pool:
        for path in fasta_paths:
            buffer = []
            for name, _desc, seq in iter_fasta(path):
                if len(seq) < 2 * TERMINAL_LEN:
                    continue
                term.write(f">{name}|L\n{seq[:TERMINAL_LEN]}\n")
                term.write(f">{name}|R\n{revcomp(seq[-TERMINAL_LEN:])}\n")
                buffer.append((name, seq))
                if len(buffer) >= 2000:
                    for n, tir, length, gc in pool.imap(_tir_job, buffer, chunksize=25):
                        basic[n] = (tir, length, gc)
                    buffer = []
            if buffer:
                for n, tir, length, gc in pool.imap(_tir_job, buffer, chunksize=25):
                    basic[n] = (tir, length, gc)
    return basic, term_path


def main(argv=None):
    ap = argparse.ArgumentParser(
        prog="topoaudit", description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--version", action="version", version=f"TopoAudit {__version__}")
    ap.add_argument("--fasta", nargs="+", required=True)
    ap.add_argument("--library", required=True,
                    help="FASTA of terminal segments of confirmed linear replicons")
    ap.add_argument("--markers", required=True, help="DIAMOND database of marker proteins")
    ap.add_argument("--out", required=True)
    ap.add_argument("--threads", type=int, default=4)
    args = ap.parse_args(argv)

    require_files(*args.fasta, args.library, args.markers)
    require_tools("diamond", "makeblastdb", "blastn")
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    basic, term_path = pass1(args.fasta, args.out, args.threads)
    sys.stderr.write(f"[scan] {len(basic)} records, terminal features done\n")
    if not basic:
        raise SystemExit(f"topoaudit: no record of at least {2 * TERMINAL_LEN} bp in the input")

    faa = args.out + "_proteins.faa"
    crd = args.out + "_coords.tsv"
    n_prot = 0
    for i, path in enumerate(args.fasta):
        n_prot += markers.predict_proteins_terminal(
            path, faa, crd, window=PROTEIN_WINDOW, threads=args.threads,
            append=(i > 0))
    sys.stderr.write(f"[scan] {n_prot} proteins predicted\n")
    hits = args.out + "_marker_hits.tsv"
    markers.diamond_blastp(faa, args.markers, hits, threads=args.threads)
    marker_summary = markers.summarise_terminal(hits, crd)
    sys.stderr.write(f"[scan] markers on {len(marker_summary)} records\n")

    thits = args.out + "_terminus_hits.tsv"
    termini.blast_termini(term_path, args.library, thits, threads=args.threads)
    term_summary = termini.summarise_terminal_hits(thits)
    sys.stderr.write(f"[scan] terminal homology on {len(term_summary)} records\n")

    tp_families = ("terminal_protein_tpg", "telomere_associated_tap",
                   "terminal_protein_actino")
    out_tsv = args.out + "_calls.tsv"
    linear = set()
    with open(out_tsv, "w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(["accession", "length", "gc", "tir_len",
                         "terminal_protein_bits", "telomere_resolvase_bits",
                         "terminus_homology_bits", "terminus_homology_match",
                         "call", "detectors"])
        for name, (tir, length, gc) in basic.items():
            m = marker_summary.get(name, {})
            tp = max([m.get(f + "__terminal", 0.0) for f in tp_families] + [0.0])
            res = m.get("telomere_resolvase", 0.0)
            th = term_summary.get(name, (0.0, "", 0, 0))
            call = classify.call_topology(tir, tp, th[0], res)
            if call.topology == "linear":
                linear.add(name)
            writer.writerow([name, length, f"{gc:.4f}", tir, f"{tp:.1f}",
                             f"{res:.1f}", f"{th[0]:.1f}", th[1],
                             call.topology, ";".join(call.detectors)])
    out_fna = args.out + "_linear.fna"
    with open(out_fna, "w") as fh:
        for path in args.fasta:
            for name, _desc, seq in iter_fasta(path):
                if name in linear:
                    linear.discard(name)
                    fh.write(f">{name}\n{seq}\n")
    sys.stderr.write(f"[scan] wrote {out_tsv} and {out_fna}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
