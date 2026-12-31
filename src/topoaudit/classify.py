"""The topology call.

Three independent detectors, each sufficient on its own, each with a
threshold fixed on the training split:

``TIR``
    terminal inverted repeat of at least ``tir_min`` base pairs - the
    invertron signature;
``TP``
    a terminal protein or telomere-associated protein whose gene lies
    within 20 kb of an end, at a DIAMOND bit score of at least ``tp_min``;
``TERM``
    a terminal segment matching, end to end, the terminus of a replicon
    whose linear topology was confirmed in the laboratory, at a BLASTN bit
    score of at least ``term_min``.

A replicon is called linear when at least one detector fires.  The call is
reported together with the detectors that supported it, so that a reader can
see on what evidence any individual record was flagged.

A telomere resolvase gene is recorded but deliberately does NOT contribute
to the call: in Borrelia the resolvase ResT is carried on the circular
plasmid cp26 while the linear replicons it serves carry no copy, so the gene
marks a genome that maintains linear replicons rather than a replicon that
is itself linear.
"""
from __future__ import annotations

from dataclasses import dataclass

# Thresholds fixed on the training split and kept fixed afterwards.
TIR_MIN = 20
TP_MIN = 100.0
TERM_MIN = 200.0

DETECTORS = ("TIR", "TP", "TERM")


@dataclass(frozen=True)
class Call:
    topology: str
    detectors: tuple
    tir_len: int
    terminal_protein_bits: float
    terminus_homology_bits: float
    telomere_resolvase_bits: float

    @property
    def n_detectors(self) -> int:
        return len(self.detectors)


def call_topology(tir_len: int = 0, terminal_protein_bits: float = 0.0,
                  terminus_homology_bits: float = 0.0,
                  telomere_resolvase_bits: float = 0.0,
                  tir_min: int = TIR_MIN, tp_min: float = TP_MIN,
                  term_min: float = TERM_MIN) -> Call:
    fired = []
    if tir_len >= tir_min:
        fired.append("TIR")
    if terminal_protein_bits >= tp_min:
        fired.append("TP")
    if terminus_homology_bits >= term_min:
        fired.append("TERM")
    return Call("linear" if fired else "circular_or_unresolved",
                tuple(fired), int(tir_len), float(terminal_protein_bits),
                float(terminus_homology_bits), float(telomere_resolvase_bits))


def confusion(records):
    """records: iterable of (truth, predicted). Returns tp, fp, tn, fn."""
    tp = fp = tn = fn = 0
    for truth, pred in records:
        pos = pred == "linear"
        if truth == "linear":
            tp += pos
            fn += not pos
        else:
            fp += pos
            tn += not pos
    return tp, fp, tn, fn


def metrics(tp, fp, tn, fn):
    sens = tp / (tp + fn) if tp + fn else float("nan")
    spec = tn / (tn + fp) if tn + fp else float("nan")
    ppv = tp / (tp + fp) if tp + fp else float("nan")
    return {"sensitivity": sens, "specificity": spec, "ppv": ppv,
            "tp": tp, "fp": fp, "tn": tn, "fn": fn}
