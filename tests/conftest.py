"""Paths and small synthetic replicons shared by the tests."""
from __future__ import annotations

import random
from pathlib import Path

import pytest

from topoaudit.features import revcomp

ROOT = Path(__file__).resolve().parent.parent


@pytest.fixture(scope="session")
def repo() -> Path:
    return ROOT


def random_dna(length: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def with_tir(tir_length: int, body: int = 6000, seed: int = 1) -> str:
    """A replicon whose first *tir_length* bases are the reverse complement
    of its last *tir_length* bases, as in an invertron."""
    tir = random_dna(tir_length, seed)
    return tir + random_dna(body, seed + 1) + revcomp(tir)
