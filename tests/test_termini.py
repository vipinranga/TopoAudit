"""Terminus-anchored homology to a confirmed telomere."""
from __future__ import annotations

from topoaudit.fastaio import iter_fasta
from topoaudit.termini import (summarise_terminal_hits, write_query_termini,
                               write_terminal_library)

from conftest import random_dna

HEADER = ""


def hits_file(path, rows):
    path.write_text("".join("\t".join(map(str, r)) + "\n" for r in rows))
    return str(path)


def row(query, subject, bits, pident=99.0, length=900, qstart=1, sstart=1, send=900):
    return (query, subject, pident, length, qstart, 900, sstart, send, 0.0, bits)


def test_a_hit_must_be_anchored_at_both_termini(tmp_path):
    rows = [row("A|L", "lib|L", 1700.0),
            row("B|L", "lib|L", 1700.0, qstart=400),
            row("C|L", "lib|L", 1700.0, sstart=400, send=1300)]
    best = summarise_terminal_hits(hits_file(tmp_path / "h.tsv", rows))
    assert set(best) == {"A"} and best["A"][0] == 1700.0


def test_short_or_divergent_hits_are_dropped(tmp_path):
    rows = [row("A|L", "lib|L", 300.0, length=150),
            row("B|L", "lib|L", 300.0, pident=70.0),
            row("C|R", "lib|R", 300.0)]
    best = summarise_terminal_hits(hits_file(tmp_path / "h.tsv", rows))
    assert set(best) == {"C"}


def test_a_replicon_does_not_match_itself(tmp_path):
    path = hits_file(tmp_path / "h.tsv", [row("A|L", "A|L", 1800.0), row("A|R", "lib|R", 400.0)])
    assert summarise_terminal_hits(path)["A"][0] == 400.0
    assert summarise_terminal_hits(path, exclude_self=False)["A"][0] == 1800.0


def test_the_library_holds_both_ends_of_each_chosen_replicon(tmp_path):
    fasta = tmp_path / "in.fna"
    fasta.write_text(f">keep\n{random_dna(5000, 2)}\n>drop\n{random_dna(5000, 3)}\n"
                     f">tiny\n{random_dna(500, 4)}\n")
    library = tmp_path / "lib.fna"
    assert write_terminal_library(str(fasta), ["keep", "tiny"], str(library)) == 2
    assert [name for name, _d, _s in iter_fasta(str(library))] == ["keep|L", "keep|R"]

    query = tmp_path / "query.fna"
    assert write_query_termini(str(fasta), str(query)) == 4
    segments = {name: seq for name, _d, seq in iter_fasta(str(query))}
    assert all(len(s) == 1000 for s in segments.values())
    assert segments["keep|L"] != segments["keep|R"]
