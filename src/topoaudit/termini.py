"""Similarity of a replicon's own ends to experimentally confirmed telomeres.

Hairpin-telomere linear plasmids leave no inverted repeat between their two
ends and often carry no telomere-maintenance gene of their own, so neither
of the structural detectors sees them.  What they do share is the terminal
sequence itself: members of one linear-plasmid family have near-identical
ends.  This detector formalises the manual comparison by which the pELF
family was first recognised in public data.

A library of terminal segments is built from confirmed linear replicons in
the TRAINING split only, and each query replicon's own terminal segments are
compared with it by BLASTN.  A hit counts only when it is anchored at the
query's terminus, which is what distinguishes a telomere from an ordinary
shared gene.
"""
from __future__ import annotations

import os
import subprocess

from .fastaio import iter_fasta
from .features import revcomp


def write_terminal_library(fasta_in: str, accessions, out_faa: str,
                           terminal_len: int = 1000) -> int:
    """Write both terminal segments of each listed record, 5'-end first."""
    wanted = set(accessions)
    n = 0
    with open(out_faa, "w") as out:
        for name, _desc, seq in iter_fasta(fasta_in):
            if name not in wanted or len(seq) < 2 * terminal_len:
                continue
            out.write(f">{name}|L\n{seq[:terminal_len]}\n")
            out.write(f">{name}|R\n{revcomp(seq[-terminal_len:])}\n")
            n += 2
    return n


def write_query_termini(fasta_in: str, out_faa: str, terminal_len: int = 1000) -> int:
    """Write both terminal segments of every record, oriented inward."""
    n = 0
    with open(out_faa, "w") as out:
        for name, _desc, seq in iter_fasta(fasta_in):
            if len(seq) < 2 * terminal_len:
                continue
            out.write(f">{name}|L\n{seq[:terminal_len]}\n")
            out.write(f">{name}|R\n{revcomp(seq[-terminal_len:])}\n")
            n += 2
    return n


def blast_termini(query_faa: str, library_faa: str, out_tsv: str,
                  threads: int = 4, evalue: float = 1e-5) -> str:
    db = library_faa + ".db"
    subprocess.run(["makeblastdb", "-in", library_faa, "-dbtype", "nucl",
                    "-out", db], check=True, stdout=subprocess.DEVNULL)
    subprocess.run([
        "blastn", "-task", "blastn", "-query", query_faa, "-db", db,
        "-out", out_tsv, "-evalue", str(evalue), "-num_threads", str(threads),
        "-max_target_seqs", "20", "-dust", "no",
        "-outfmt", "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore",
    ], check=True)
    return out_tsv


def summarise_terminal_hits(hits_tsv: str, exclude_self: bool = True,
                            anchor: int = 50, min_identity: float = 80.0,
                            min_length: int = 200):
    """Best anchored terminal hit per query replicon.

    A hit is anchored when it starts within *anchor* bases of the query's
    terminus and within *anchor* bases of the library segment's terminus,
    so that two telomeres are being compared end to end.
    """
    best = {}
    with open(hits_tsv) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            qid, sid = p[0], p[1]
            pident, length = float(p[2]), int(p[3])
            qstart, sstart, send = int(p[4]), int(p[6]), int(p[7])
            qacc = qid.rsplit("|", 1)[0]
            sacc = sid.rsplit("|", 1)[0]
            if exclude_self and qacc == sacc:
                continue
            if pident < min_identity or length < min_length:
                continue
            if qstart > anchor or min(sstart, send) > anchor:
                continue
            bits = float(p[9])
            cur = best.get(qacc)
            if cur is None or bits > cur[0]:
                best[qacc] = (bits, sacc, pident, length)
    return best
