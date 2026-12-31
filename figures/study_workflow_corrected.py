"""Study workflow figure, matched to the JAC manuscript.

7.2 in wide; writes a 600 dpi PNG and a vector PDF beside this script.
Coordinates are drawing units (133.3 per inch), with y running downwards.
"""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Polygon, Rectangle

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "pdf.fonttype": 42, "savefig.bbox": "standard",
    "mathtext.fontset": "custom", "mathtext.rm": "sans", "mathtext.it": "sans:italic",
    "mathtext.bf": "sans:bold", "mathtext.sf": "sans", "mathtext.tt": "monospace",
    "mathtext.cal": "sans:italic",   # otherwise matplotlib looks for a cursive font

})
X0, X1, Y1 = 56, 1016, 1296
WIDTH_IN = 7.2
U = WIDTH_IN / (X1 - X0)                       # inches per drawing unit
NAVY, FILL, BLUE = "#1B4F7A", "#EDF3F8", "#2563EB"
ORANGE, GREY, INK = "#C84B00", "#808080", "#000000"
HEAD, BASE, SMALL = 10.5, 8, 7.2               # points

fig = plt.figure(figsize=(WIDTH_IN, Y1 * U), facecolor="white")
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(X0, X1); ax.set_ylim(Y1, 0); ax.axis("off")
fits = []                                      # (text, box) pairs checked at the end


def box(x0, y0, x1, y1, fc=FILL, ec=NAVY, lw=0.9, ls="-"):
    ax.add_patch(FancyBboxPatch((x0, y0), x1 - x0, y1 - y0, fc=fc, ec=ec, lw=lw, ls=ls, zorder=2,
                                boxstyle="round,pad=0,rounding_size=9"))
    return x0, y0, x1, y1


def text(b, x, y, s, size=SMALL, color=NAVY, ha="center", **k):
    fits.append((ax.text(x, y, s, fontsize=size, color=color, ha=ha, va="center", zorder=6, **k), b))


def rows(b, title, *lines, color=NAVY, step=19):
    """A bold title with plain lines under it, centred in the box as a block."""
    x, y = (b[0] + b[2]) / 2, (b[1] + b[3]) / 2 - step * len(lines) / 2
    text(b, x, y, title, BASE, color, weight="bold")
    for i, s in enumerate(lines, 1):
        text(b, x, y + step * i, s, color=color)


def stage(x0, y0, x1, y1, title):
    ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, fc="none", ec=GREY, lw=0.7, ls=(0, (5, 3)), zorder=1))
    text((x0, y0, x1, y1), x0 + 16, y0 + 23, title, HEAD, ha="left", weight="bold")


def path(*pts, color=INK, lw=0.9, ls="-", head=True):
    ax.plot(*zip(*(pts[:-1] if head and len(pts) > 2 else pts)), color=color, lw=lw, ls=ls, zorder=4,
            solid_joinstyle="miter")
    if head:
        ax.annotate("", pts[-1], pts[-2], zorder=5, arrowprops=dict(
            arrowstyle="-|>,head_width=0.17,head_length=0.36", color=color, lw=lw, shrinkA=0, shrinkB=0))


DASH = (0, (4, 2))
text((X0, 0, X1, 60), 84, 32, "Workflow for detecting linear plasmids in public databases", 13, ha="left", weight="bold")

# 1. Ground-truth set (Table S1) ------------------------------------------------
stage(84, 60, 940, 340, "1. Curate a ground-truth set")
b = box(104, 104, 502, 236)
text(b, 303, 123, "24 laboratory-confirmed linear replicons", BASE, weight="bold")
text(b, 303, 142, "(positives)", BASE, weight="bold")
for i, s in enumerate([r"12 $\it{Borreliella\ burgdorferi}$ B31 plasmids", "10 actinobacterial invertrons",
                       r"2 pELF plasmids, $\it{Enterococcus\ faecium}$"]):
    text(b, 122, 169 + 21 * i, s, ha="left")
b = box(522, 104, 920, 236)
text(b, 721, 123, "22 established circular plasmids", BASE, weight="bold")
text(b, 721, 142, "(negatives)", BASE, weight="bold")
for i, s in enumerate([r"9 from the same $\it{B}$. $\it{burgdorferi}$ B31 genome",
                       r"13 from $\it{Streptomyces}$, $\it{Nocardia}$, $\it{Enterococcus}$,",
                       r"$\it{Streptococcus}$, $\it{Shigella}$ and $\it{Escherichia\ coli}$"]):
    text(b, 540, 169 + 21 * i, s, ha="left")
path((303, 236), (303, 256), (721, 256), (721, 236), head=False)
path((400, 256), (400, 276)); path((624, 256), (624, 276))
rows(box(144, 276, 484, 324, fc="white", ec=BLUE, lw=1.1), "Training set (n = 30)", "16 linear, 14 circular")
rows(box(540, 276, 880, 324, fc="white", ec=ORANGE, lw=1.2, ls=DASH), "Held-out set (n = 16)", "8 linear, 8 circular")

# 2. Detectors and calling rule --------------------------------------------------
stage(84, 372, 940, 640, "2. Set thresholds for three terminal detectors")
w = 258.7
for i, (name, rule) in enumerate([("Terminal inverted repeat", "Chained repeat of 20 bases or more"),
                                  ("Terminal-protein gene near an end", "DIAMOND bitscore of 100 or more"),
                                  ("Homology to a confirmed telomere", "End-anchored BLASTN bitscore ≥ 200")]):
    x = 104 + i * (w + 20); m = x + w / 2; y = 438
    b = box(x, 414, x + w, 514)
    text(b, m, 470, name, BASE, weight="bold"); text(b, m, 492, rule)
    a, e = m - 57, m + 57
    if i == 0:                                 # facing arrows at the two ends
        path((a, y), (e, y), color=NAVY, head=False)
        for u, d in ((a, 1), (e, -1)):
            ax.add_patch(Polygon([(u, y - 6), (u + d * 24, y - 6), (u + d * 34, y), (u + d * 24, y + 6), (u, y + 6)],
                                 fc=NAVY, ec=NAVY, lw=0.8, zorder=5))
    elif i == 1:                               # a gene beside one end
        path((a, y), (e, y), color=NAVY, head=False)
        path((a, y - 9), (a, y + 9), color=NAVY, lw=1.4, head=False)
        ax.add_patch(Polygon([(a + 12, y - 6), (a + 36, y - 6), (a + 46, y), (a + 36, y + 6), (a + 12, y + 6)],
                             fc="white", ec=NAVY, lw=1, zorder=5))
    else:                                      # two ends aligned from the terminus
        path((a, y - 8), (e, y - 8), color=NAVY, head=False)
        path((a, y + 8), (a + 50, y + 8), color=NAVY, lw=2.2, head=False)
        for k in range(6):
            path((a + 2 + 9 * k, y - 6), (a + 2 + 9 * k, y + 6), color=NAVY, lw=0.6, head=False)
    path((m, 514), (m, 532), head=False)
path((104 + w / 2, 532), (920 - w / 2, 532), head=False)
path((512, 532), (512, 552))
rows(box(252, 552, 772, 616, fc="white", ec=BLUE, lw=1.1),
     "Rule-based call: linear if any detector reaches its threshold",
     "Thresholds chosen on the training set, then fixed; no fitted parameters", step=21)
path((294, 324), (294, 356), (66, 356), (66, 584), (252, 584))
path((512, 616), (512, 660), head=False)
path((512, 660), (293, 660), (293, 678)); path((512, 660), (731, 660), (731, 678))

# 3. Database scan ----------------------------------------------------------------
stage(84, 678, 502, 1090, "3. Apply to public plasmid databases")
for i, (t, s) in enumerate([
        ("RefSeq and PLSDB plasmid records", "130\u00a0988 and 70\u00a0863 records scanned"),
        ("Deposited as circular", "66\u00a0202 complete RefSeq and 65\u00a0087 PLSDB records"),
        ("Called linear by any detector", "1207 RefSeq and 1366 PLSDB records"),
        ("Terminal-protein or telomere homology", "64 replicons; repeat-only calls set aside"),
        ("13 carry acquired resistance genes", r"All $\it{E}$. $\it{faecium}$ plasmids with pELF telomere homology")]):
    y = 720 + 74 * i; last = i == 4
    rows(box(104, y, 482, y + 56, fc=NAVY if last else FILL), t, s, color="white" if last else NAVY)
    if i: path((293, y - 18), (293, y))

# 4. Validation -------------------------------------------------------------------
stage(522, 678, 940, 1090, "4. Validate the calls")
V = [("Held-out set", "7 of 8 linear replicons identified", "0 of 8 circular replicons miscalled"),
     ("Depositor topology field (RefSeq)", "Called linear: 1.8% of circular records,", "15.3% of linear records"),
     ("Rotation control, 66\u00a0202 circular records", "Signal kept: inverted repeat 29%,", "terminal protein 68%, telomere homology 0%"),
     ("Published linear plasmids", "Identified 14 of 18 pELF-like and 5 of 7", "from India; missed pEfa2048")]
for i, v in enumerate(V):
    y = 720 + 92 * i
    rows(box(542, y, 920, y + 76, **(dict(fc="white", ec=ORANGE, lw=1.2, ls=DASH) if i == 0 else {})), *v)
path((542, 962), (482, 962))                   # rotation result restricts the detectors used in stage 3
path((880, 300), (970, 300), (970, 758), color=ORANGE, lw=1.2, ls=DASH, head=False)
path((970, 758), (920, 758), color=ORANGE, lw=1.2)
ax.text(994, 529, "Kept out of training", rotation=270, fontsize=BASE, color=ORANGE, ha="center", va="center")

# 5. Implication ------------------------------------------------------------------
stage(84, 1132, 940, 1246, "5. Report the implication for resistance surveillance")
for (x0, x1), s in zip([(104, 356), (386, 638), (668, 920)],
                       ["Some pELF-type plasmids\nare deposited as circular",
                        "Typing and assembly tools\nassume a circular plasmid",
                        "Spread on a linear vehicle\ncan go unrecognised"]):
    b = box(x0, 1176, x1, 1230); text(b, (x0 + x1) / 2, 1203, s, BASE, linespacing=1.15)
path((356, 1203), (386, 1203)); path((638, 1203), (668, 1203))
path((293, 1072), (293, 1110), head=False); path((731, 1072), (731, 1110), head=False)
path((731, 1110), (66, 1110), (66, 1203), (104, 1203))
text((X0, 1246, X1, Y1), 84, 1268, "The protocol's assembly-graph criterion was not applied, because database records carry no assembly graph.",
     color=INK, ha="left", style="italic")

out = Path(__file__).resolve().parent
fig.savefig(out / "study_workflow_corrected.png", dpi=600)
fig.savefig(out / "study_workflow_corrected.pdf")

r = fig.canvas.get_renderer(); inv = ax.transData.inverted()
for t, b in fits:
    q = t.get_window_extent(r).transformed(inv)
    if min(q.x0, q.x1) < b[0] + 5 or max(q.x0, q.x1) > b[2] - 5 or min(q.y0, q.y1) < b[1] or max(q.y0, q.y1) > b[3]:
        print("does not fit:", repr(t.get_text()))
