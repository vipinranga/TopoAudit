#!/usr/bin/env python3
"""Draw Figure 2 of the manuscript.

Panel a: the rotation control, read from results/refseq_rotation_full_comparison.tsv.
Panel b: the candidate replicons carrying an acquired resistance gene, read from
results/candidates/candidates_amr_summary.tsv joined to the candidate tables.

Usage
-----
    python scripts/make_figure2.py --results results --out figures/figure2_topology.png
"""
from __future__ import annotations

import argparse
import ast
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from topoaudit.checks import require_files


def rotation_table(results):
    """The deposited-and-rotated comparison, plain or gzipped."""
    plain = f"{results}/refseq_rotation_full_comparison.tsv"
    path = plain if os.path.exists(plain) else plain + ".gz"
    require_files(path)
    return pd.read_csv(path, sep="\t", low_memory=False)

CATS = ["vanA cluster", "vanA + optrA/cfr(D)", "vanM cluster", "optrA/cfr(D)/erm(B)"]
COLS = {"vanA cluster": "#B2182B", "vanA + optrA/cfr(D)": "#67001F",
        "vanM cluster": "#E8926A", "optrA/cfr(D)/erm(B)": "#9E9E9E"}
MKS = {"vanA cluster": "o", "vanA + optrA/cfr(D)": "D",
       "vanM cluster": "s", "optrA/cfr(D)/erm(B)": "^"}


def style():
    plt.rcParams.update({
        "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9,
        "legend.fontsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.titlelocation": "left", "axes.titleweight": "normal",
        "xtick.direction": "out", "ytick.direction": "out",
        "savefig.dpi": 400, "savefig.bbox": "tight",
        "pdf.fonttype": 42, "ps.fonttype": 42,
    })


def parse_genes(s):
    """Genes as a list, whether the summary wrote a Python list or a string.

    Separators are stripped of surrounding space, so that a gene is matched by
    name whichever way the summary table was written.
    """
    s = str(s)
    genes = ast.literal_eval(s) if s.startswith("[") else s.split(";")
    return [str(g).strip() for g in genes if str(g).strip()]


def category(gl):
    vana = any(g == "vanA" or g.endswith("-A") for g in gl)
    vanm = any(g == "vanM" or g.endswith("-M") for g in gl)
    opt = "optrA" in gl
    if vana and opt:
        return "vanA + optrA/cfr(D)"
    if vana:
        return "vanA cluster"
    if vanm:
        return "vanM cluster"
    if opt:
        return "optrA/cfr(D)/erm(B)"
    return "other"


def panel_b_data(results):
    amr = pd.read_csv(f"{results}/candidates/candidates_amr_summary.tsv", sep="\t")
    amr["genes"] = amr["genes"].map(parse_genes)
    amr["category"] = amr["genes"].map(category)
    info = pd.concat([
        pd.read_csv(f"{results}/refseq_candidates_complete_circular.tsv", sep="\t"),
        pd.read_csv(f"{results}/plsdb_candidates.tsv", sep="\t"),
    ], ignore_index=True)[["accession", "length", "terminus_homology_bits",
                           "terminus_homology_match"]].drop_duplicates("accession")
    d = amr.merge(info, left_on="Contig id", right_on="accession")
    return d.sort_values("terminus_homology_bits").reset_index(drop=True)


def rotation_counts(results):
    c = rotation_table(results)
    n = len(c)
    dep = [(c.tir_len_dep >= 20).sum(), (c.terminal_protein_bits_dep >= 100).sum(),
           (c.terminus_homology_bits_dep >= 200).sum()]
    rot = [(c.tir_len_rot >= 20).sum(), (c.terminal_protein_bits_rot >= 100).sum(),
           (c.terminus_homology_bits_rot >= 200).sum()]
    return n, [100 * v / n for v in dep], [100 * v / n for v in rot]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", default="results")
    ap.add_argument("--out", default="figures/figure2_topology.png")
    args = ap.parse_args()
    require_files(*(f"{args.results}/{f}" for f in (
        "refseq_candidates_complete_circular.tsv",
        "plsdb_candidates.tsv", "candidates/candidates_amr_summary.tsv")))
    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    style()

    n, dep_pct, rot_pct = rotation_counts(args.results)
    d = panel_b_data(args.results)
    dets = ["Terminal\ninverted repeat", "Terminal\nprotein", "Terminus\nhomology"]

    fig, (axA, axB) = plt.subplots(1, 2, figsize=(7.02, 3.9), layout="constrained",
                                   gridspec_kw={"width_ratios": [1, 1.25]})
    x = np.arange(len(dets))
    w = 0.36
    axA.bar(x - w / 2, dep_pct, w, color="#B2182B", label="as deposited")
    axA.bar(x + w / 2, rot_pct, w, color="#9E9E9E", hatch="///", edgecolor="white",
            linewidth=0.6, label="after rotation")
    axA.plot([x[-1] + w / 2], [0.012], marker="_", color="#9E9E9E",
             markersize=7, markeredgewidth=1.6)
    for xi, v in zip(x - w / 2, dep_pct):
        axA.text(xi, v + 0.05, f"{v:.2f}", ha="center", va="bottom", fontsize=7)
    for xi, v in zip(x + w / 2, rot_pct):
        axA.text(xi, v + 0.05, f"{v:.2f}", ha="center", va="bottom", fontsize=7)
    axA.set_xticks(x)
    axA.set_xticklabels(dets)
    axA.set_ylabel("Records scoring linear (%)")
    axA.set_title("Rotation leaves only terminus\nhomology standing")
    axA.set_ylim(0, 2.15)
    axA.legend(frameon=False, loc="upper right")

    for i, r in d.iterrows():
        axB.plot([0, r["terminus_homology_bits"]], [i, i], color="#D4D4D4", lw=1.0, zorder=1)
    for c in CATS:
        s = d[d["category"] == c]
        axB.scatter(s["terminus_homology_bits"], s.index, s=36, color=COLS[c], marker=MKS[c],
                    edgecolor="black", linewidth=0.4, zorder=3, label=c)
    axB.axvline(200, color="#6B6B6B", linestyle=(0, (4, 3)), lw=0.8, zorder=2)
    axB.text(230, -1.1, "call threshold", fontsize=7, color="#6B6B6B", va="center")
    axB.set_yticks(np.arange(len(d)))
    axB.set_yticklabels([f"{a.replace('NZ_', '')} ({l // 1000} kb)"
                         for a, l in zip(d["accession"], d["length"])])
    axB.set_xlabel("Terminus homology to pELF1 or pELF2 (bitscore)")
    axB.set_title("Thirteen resistance plasmids deposited as\ncircular carry a pELF telomere")
    axB.set_xticks([0, 500, 1000, 1500, 2000])
    axB.set_xlim(0, 2050)
    axB.set_ylim(-1.8, len(d) - 0.2)
    axB.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.45, -0.17), ncols=2,
               fontsize=7, handletextpad=0.4, columnspacing=1.2)
    for ax, letter, dx in ((axA, "a", -0.26), (axB, "b", -0.44)):
        ax.text(dx, 1.02, letter, transform=ax.transAxes, fontweight="bold", fontsize=10,
                ha="left", va="bottom")

    fig.savefig(args.out)
    plt.close(fig)
    print(f"wrote {args.out}: {n} circular-asserted records in panel a, "
          f"{len(d)} resistance-carrying candidates in panel b")


if __name__ == "__main__":
    main()
