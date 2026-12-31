"""Streaming FASTA reader that handles plain and gzip-compressed files."""
from __future__ import annotations
import gzip
from typing import Iterator, Tuple


def _opener(path: str):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path, "rt")


def iter_fasta(path: str) -> Iterator[Tuple[str, str, str]]:
    """Yield (identifier, description, sequence) for every record in *path*."""
    name = None
    desc = ""
    chunks: list[str] = []
    with _opener(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    yield name, desc, "".join(chunks)
                header = line[1:].rstrip("\n")
                parts = header.split(None, 1)
                name = parts[0]
                desc = parts[1] if len(parts) > 1 else ""
                chunks = []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, desc, "".join(chunks)
