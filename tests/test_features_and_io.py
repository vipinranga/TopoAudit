"""Sequence encoding, FASTA reading and the hairpin helper."""
from __future__ import annotations

import gzip

from topoaudit.fastaio import iter_fasta
from topoaudit.features import (assemble_feature_matrix, gc_fraction,
                                hairpin_scores, revcomp,
                                terminal_inverted_repeat)

from conftest import random_dna, with_tir


def test_revcomp_and_gc():
    assert revcomp("AACGT") == "ACGTT"
    assert gc_fraction("GGCCAATT") == 0.5
    assert gc_fraction("NNNN") != gc_fraction("NNNN")  # undefined, not 0


def test_ambiguous_bases_are_never_paired():
    assert terminal_inverted_repeat("N" * 100 + random_dna(400, 9) + "N" * 100) == 0


def test_exact_terminal_repeat_is_measured_base_by_base():
    assert terminal_inverted_repeat(with_tir(120, body=800, seed=6)) >= 110


def test_hairpin_stem_at_a_terminus():
    stem = random_dna(25, 12)
    folded = stem + "TTTT" + revcomp(stem) + random_dna(2000, 13)
    hp5, hp3 = hairpin_scores([folded, random_dna(2100, 14)])
    assert hp5[0] >= 20 and hp5[1] < 20


def test_feature_matrix_has_one_row_per_replicon():
    matrix = assemble_feature_matrix([0, 300], [5, 40], [7, 35], [9000, 140_000], [0.4, 0.37])
    assert matrix.shape == (2, 5)
    assert matrix[0, 0] == 0.0 and matrix[1, 0] > 2.0


def test_fasta_reader_handles_plain_and_gzipped_files(tmp_path):
    text = ">one description here\nACGT\nAAAA\n>two\nGGGG\n"
    plain = tmp_path / "a.fna"
    plain.write_text(text)
    gzipped = tmp_path / "b.fna.gz"
    gzipped.write_text("")
    with gzip.open(gzipped, "wt") as fh:
        fh.write(text)
    for path in (plain, gzipped):
        records = list(iter_fasta(str(path)))
        assert records[0] == ("one", "description here", "ACGTAAAA")
        assert records[1] == ("two", "", "GGGG")
