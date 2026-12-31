"""The terminal inverted repeat detector."""
from __future__ import annotations

import pytest

from topoaudit.features import revcomp
from topoaudit.tir import terminal_inverted_repeat

from conftest import random_dna, with_tir


def test_no_repeat_in_random_sequence():
    assert terminal_inverted_repeat(random_dna(8000, 7)) == 0


@pytest.mark.parametrize("length", [200, 1000, 5000])
def test_repeat_is_found_and_measured(length):
    found = terminal_inverted_repeat(with_tir(length))
    assert length - 40 <= found <= length + 40


def test_repeat_must_reach_the_terminus():
    """A repeat buried past the anchor distance is not a telomere."""
    tir = random_dna(400, 3)
    spacer = random_dna(600, 4)
    seq = spacer + tir + random_dna(6000, 5) + revcomp(tir) + spacer
    assert terminal_inverted_repeat(seq) == 0


def test_a_substitution_does_not_break_the_chain():
    seq = with_tir(500, seed=11)
    mutated = seq[:250] + ("A" if seq[250] != "A" else "C") + seq[251:]
    assert terminal_inverted_repeat(mutated) >= 400


def test_sequence_too_short_for_two_windows():
    assert terminal_inverted_repeat(with_tir(20, body=40)) == 0


def test_rotating_a_circle_removes_a_coordinate_artefact():
    """The control the paper relies on: a repeat that owes its position to
    where the circle was broken does not survive rotation."""
    seq = with_tir(300, seed=21)
    half = len(seq) // 2
    assert terminal_inverted_repeat(seq) > 0
    assert terminal_inverted_repeat(seq[half:] + seq[:half]) == 0
