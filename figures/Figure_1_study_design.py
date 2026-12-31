"""Figure 1, study design: 6.5 in wide, PNG at 600 dpi and vector PDF.

Uses Times New Roman when installed, otherwise a similar serif font.
"""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

plt.rcParams.update({"font.family": "serif",
                     "font.serif": ["Times New Roman", "Liberation Serif", "DejaVu Serif"], "pdf.fonttype": 42,
                     "savefig.bbox": "standard"})
W, H = 6.5, 5.75
fig = plt.figure(figsize=(W, H), facecolor="white")
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")
fits = []


def box(x0, y0, x1, y1, title=None, lines=()):
    """Plain box: optional bold title, then lines of text, centred as a block."""
    ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, fc="white", ec="black", lw=0.8))
    rows = ([(title, 11, "bold")] if title else []) + [(s, 10, "normal") for s in lines]
    step = 0.185
    y = (y0 + y1) / 2 + step * (len(rows) - 1) / 2
    for s, size, weight in rows:
        t = ax.text((x0 + x1) / 2, y, s, fontsize=size, weight=weight, ha="center", va="center")
        fits.append((t, (x0, y0, x1, y1)))
        y -= step


def arrow(*pts):
    """Black line through the points, with an arrowhead at the last one."""
    if len(pts) > 2:
        ax.plot(*zip(*pts[:-1]), color="black", lw=0.8, solid_joinstyle="miter")
    ax.annotate("", pts[-1], pts[-2], arrowprops=dict(
        arrowstyle="-|>,head_width=0.16,head_length=0.36", color="black", lw=0.8,
        shrinkA=0, shrinkB=0))


L, R = 1.70, 4.95                         # centres of the two columns
box(0.95, 4.98, 5.55, 5.70, "1. Ground-truth set",
    ["24 linear replicons confirmed by experiment", "22 established circular replicons"])
box(0.75, 4.28, 2.65, 4.60, lines=["Training set (n = 30)"])
box(4.00, 4.28, 5.90, 4.60, lines=["Held-out set (n = 16)"])
box(0.10, 2.78, 3.30, 3.90, "2. Terminal detectors",
    ["Terminal inverted repeat", "Terminal-protein gene near an end",
     "Homology to a confirmed telomere", "(thresholds from training set only)"])
box(0.10, 1.20, 3.30, 2.32, "3. Database scan",
    ["RefSeq, 130 988 plasmid records", "PLSDB, 70 863 plasmid records",
     "Resistance genes annotated"])
box(3.65, 1.20, 6.40, 2.32, "4. Validation",
    ["Held-out set", "Depositor topology field", "Published linear plasmids"])
box(0.95, 0.20, 5.55, 0.74, "5. Interpretation",
    ["Consequences for resistance surveillance"])

arrow((L, 4.98), (L, 4.60)); arrow((R, 4.98), (R, 4.60))
arrow((L, 4.28), (L, 3.90)); arrow((L, 2.78), (L, 2.32))
arrow((3.30, 3.34), (4.25, 3.34), (4.25, 2.32))
arrow((R, 4.28), (R, 2.32))
arrow((L, 1.20), (L, 0.74)); arrow((R, 1.20), (R, 0.74))

out = Path(__file__).resolve().parent
fig.savefig(out / "Figure_1_study_design.png", dpi=600)
fig.savefig(out / "Figure_1_study_design.pdf")
