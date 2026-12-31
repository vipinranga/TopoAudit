"""Telomere-maintenance marker genes on a replicon.

Linear bacterial replicons are maintained by one of two systems, and both
leave a protein-coding signature:

* a telomere resolvase / protelomerase (Borrelia ResT, phage TelN and TelK,
  Agrobacterium TelA), which cuts and re-seals covalently closed hairpin
  telomeres;
* a 5'-bound terminal protein with its partner telomere-associated protein
  (Streptomyces Tpg and Tap, and the terminal proteins of Rhodococcus,
  Gordonia and Mycobacterium linear replicons), which prime replication of
  the ends of an invertron.

Proteins are predicted with pyrodigal in metagenomic mode, which needs no
training set and works on single replicons, and compared with a curated
reference set by DIAMOND blastp.
"""
from __future__ import annotations

import os
import subprocess
from multiprocessing import Pool
from dataclasses import dataclass, field

import pyrodigal

from .fastaio import iter_fasta

MARKER_FAMILIES = ("telomere_resolvase", "terminal_protein_tpg",
                   "telomere_associated_tap", "terminal_protein_actino")


def predict_proteins(fasta_in: str, faa_out: str, coords_out: str) -> int:
    """Predict proteins for every record in *fasta_in* (metagenomic mode).

    Writes a protein FASTA whose headers are ``<record>_<n> # start # end``
    and a tab-separated table of coordinates.  Returns the protein count.
    """
    gene_finder = pyrodigal.GeneFinder(meta=True)
    n = 0
    with open(faa_out, "w") as faa, open(coords_out, "w") as crd:
        crd.write("protein\trecord\tstart\tend\tstrand\trecord_length\n")
        for name, _desc, seq in iter_fasta(fasta_in):
            if len(seq) < 200:
                continue
            for k, gene in enumerate(gene_finder.find_genes(seq), start=1):
                pid = f"{name}_{k}"
                faa.write(f">{pid}\n{gene.translate()}\n")
                crd.write(f"{pid}\t{name}\t{gene.begin}\t{gene.end}\t{gene.strand}\t{len(seq)}\n")
                n += 1
    return n


def diamond_makedb(reference_faa: str, db_path: str, threads: int = 4) -> None:
    subprocess.run(["diamond", "makedb", "--in", reference_faa, "-d", db_path,
                    "--threads", str(threads), "--quiet"], check=True)


def diamond_blastp(query_faa: str, db_path: str, out_tsv: str,
                   evalue: float = 1e-10, threads: int = 4,
                   min_identity: float = 30.0, min_subject_cover: float = 50.0) -> str:
    """Search predicted proteins against the marker database."""
    subprocess.run([
        "diamond", "blastp", "-q", query_faa, "-d", db_path, "-o", out_tsv,
        "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "evalue",
        "bitscore", "scovhsp", "qcovhsp",
        "-e", str(evalue), "--id", str(min_identity),
        "--subject-cover", str(min_subject_cover),
        "--max-target-seqs", "1", "--threads", str(threads), "--quiet",
    ], check=True)
    return out_tsv


@dataclass
class MarkerCalls:
    """Per-replicon marker summary."""
    best_bitscore: dict = field(default_factory=dict)
    terminal_bitscore: dict = field(default_factory=dict)


def summarise(hits_tsv: str, coords_tsv: str, terminal_window: int = 20_000):
    """Collapse protein hits to per-replicon, per-family best bit scores.

    ``terminal_*`` columns count only hits whose gene lies within
    *terminal_window* bases of either end of the replicon, which is where
    the terminal protein and its partner sit in an invertron.
    """
    coords = {}
    with open(coords_tsv) as fh:
        next(fh)
        for line in fh:
            pid, rec, start, end, strand, rlen = line.rstrip("\n").split("\t")
            coords[pid] = (rec, int(start), int(end), int(rlen))
    per_record = {}
    with open(hits_tsv) as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            qid, sid, bits = parts[0], parts[1], float(parts[5])
            if qid not in coords:
                continue
            family = sid.split("|")[0]
            rec, start, end, rlen = coords[qid]
            entry = per_record.setdefault(rec, {})
            key = family
            if bits > entry.get(key, 0.0):
                entry[key] = bits
            near_end = min(start, rlen - end) <= terminal_window
            if near_end and bits > entry.get(key + "__terminal", 0.0):
                entry[key + "__terminal"] = bits
    return per_record


def _tw_init():
    global _GF
    _GF = pyrodigal.GeneFinder(meta=True)


def _tw_worker(item):
    name, seq, window = item
    total = len(seq)
    if total <= 2 * window:
        pieces = [(seq, 0)]
    else:
        pieces = [(seq[:window], 0), (seq[-window:], total - window)]
    faa_lines = []
    crd_lines = []
    for side, (sub, offset) in enumerate(pieces):
        for k, gene in enumerate(_GF.find_genes(sub), start=1):
            pid = f"{name}~{side}_{k}"
            start = offset + gene.begin
            end = offset + gene.end
            faa_lines.append(f">{pid}\n{gene.translate()}\n")
            crd_lines.append(f"{pid}\t{name}\t{min(start, total - end)}\t{total}\n")
    return "".join(faa_lines), "".join(crd_lines), len(faa_lines)


def predict_proteins_terminal(fasta_in: str, faa_out: str, coords_out: str,
                              window: int = 25_000, min_length: int = 1_000,
                              append: bool = False, threads: int = 1) -> int:
    """Predict proteins in the terminal *window* bases of each record.

    Only the ends are searched, because the terminal protein and the
    telomere-associated protein of an invertron lie within a few kilobases of
    the telomere; the coordinate table records each gene's distance to the
    nearer terminus of the whole replicon.  Records shorter than twice the
    window are searched whole.
    """
    mode = "a" if append else "w"
    n = 0

    def _records():
        for name, _desc, seq in iter_fasta(fasta_in):
            if len(seq) >= min_length:
                yield name, seq, window

    with open(faa_out, mode) as faa, open(coords_out, mode) as crd:
        if not append:
            crd.write("protein\trecord\tdist_to_end\trecord_length\n")
        if threads <= 1:
            _tw_init()
            for item in _records():
                a, b, c = _tw_worker(item)
                faa.write(a); crd.write(b); n += c
        else:
            with Pool(threads, initializer=_tw_init) as pool:
                for a, b, c in pool.imap(_tw_worker, _records(), chunksize=16):
                    faa.write(a); crd.write(b); n += c
    return n


def summarise_terminal(hits_tsv: str, coords_tsv: str, terminal_window: int = 20_000):
    """Per-replicon best bit score per family, and per family within the ends."""
    coords = {}
    with open(coords_tsv) as fh:
        next(fh)
        for line in fh:
            pid, rec, dist, rlen = line.rstrip("\n").split("\t")
            coords[pid] = (rec, int(dist))
    per = {}
    with open(hits_tsv) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            qid, sid, bits = p[0], p[1], float(p[5])
            if qid not in coords:
                continue
            family = sid.split("|")[0]
            rec, dist = coords[qid]
            e = per.setdefault(rec, {})
            if bits > e.get(family, 0.0):
                e[family] = bits
            if dist <= terminal_window and bits > e.get(family + "__terminal", 0.0):
                e[family + "__terminal"] = bits
    return per
