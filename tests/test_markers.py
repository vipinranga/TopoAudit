"""Collapsing protein hits to a per-replicon terminal-protein score."""
from __future__ import annotations

from topoaudit.markers import summarise, summarise_terminal


def write(path, rows, header):
    path.write_text(header + "".join("\t".join(map(str, r)) + "\n" for r in rows))
    return str(path)


def test_only_a_gene_near_an_end_counts_as_terminal(tmp_path):
    coords = write(tmp_path / "c.tsv",
                   [("p1", "rep", 500, 1700, 1, 300_000),
                    ("p2", "rep", 150_000, 151_200, 1, 300_000)],
                   "protein\trecord\tstart\tend\tstrand\trecord_length\n")
    hits = write(tmp_path / "h.tsv",
                 [("p1", "terminal_protein_tpg|X", 55.0, 400, 1e-40, 180.0, 90, 90),
                  ("p2", "terminal_protein_tpg|Y", 55.0, 400, 1e-40, 900.0, 90, 90)], "")
    summary = summarise(hits, coords)["rep"]
    assert summary["terminal_protein_tpg"] == 900.0
    assert summary["terminal_protein_tpg__terminal"] == 180.0


def test_the_best_score_per_family_is_kept(tmp_path):
    coords = write(tmp_path / "c.tsv",
                   [("p1", "rep", 300, 300_000), ("p2", "rep", 900, 300_000),
                    ("p3", "rep", 90_000, 300_000)],
                   "protein\trecord\tdist_to_end\trecord_length\n")
    hits = write(tmp_path / "h.tsv",
                 [("p1", "terminal_protein_tpg|A", 40.0, 300, 1e-20, 120.0, 80, 80),
                  ("p2", "terminal_protein_tpg|B", 60.0, 300, 1e-50, 460.0, 90, 90),
                  ("p3", "telomere_resolvase|C", 60.0, 500, 1e-60, 875.0, 95, 95)], "")
    summary = summarise_terminal(hits, coords)["rep"]
    assert summary["terminal_protein_tpg__terminal"] == 460.0
    assert summary["telomere_resolvase"] == 875.0
    assert "telomere_resolvase__terminal" not in summary


def test_a_hit_for_an_unknown_protein_is_ignored(tmp_path):
    coords = write(tmp_path / "c.tsv", [("p1", "rep", 10, 1000)],
                   "protein\trecord\tdist_to_end\trecord_length\n")
    hits = write(tmp_path / "h.tsv",
                 [("ghost", "terminal_protein_tpg|A", 60.0, 300, 1e-50, 500.0, 90, 90)], "")
    assert summarise_terminal(hits, coords) == {}
