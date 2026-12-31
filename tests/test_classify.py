"""The calling rule and its three fixed thresholds."""
from __future__ import annotations

import pytest

from topoaudit.classify import (TERM_MIN, TIR_MIN, TP_MIN, call_topology,
                                confusion, metrics)


def test_nothing_fires():
    call = call_topology()
    assert call.topology == "circular_or_unresolved"
    assert call.detectors == () and call.n_detectors == 0


@pytest.mark.parametrize("detector, argument, threshold", [
    ("TIR", "tir_len", TIR_MIN),
    ("TP", "terminal_protein_bits", TP_MIN),
    ("TERM", "terminus_homology_bits", TERM_MIN),
])
def test_each_threshold_is_inclusive_and_sufficient(detector, argument, threshold):
    assert call_topology(**{argument: threshold - 1}).topology == "circular_or_unresolved"
    at = call_topology(**{argument: threshold})
    assert at.topology == "linear" and at.detectors == (detector,)
    assert call_topology(**{argument: threshold * 10}).detectors == (detector,)


def test_detectors_are_reported_in_a_fixed_order():
    call = call_topology(tir_len=TIR_MIN, terminal_protein_bits=TP_MIN,
                         terminus_homology_bits=TERM_MIN)
    assert call.detectors == ("TIR", "TP", "TERM") and call.n_detectors == 3


def test_telomere_resolvase_never_calls_a_replicon_linear():
    """ResT acts in trans: in the ground truth it sits on circular cp26."""
    assert call_topology(telomere_resolvase_bits=5000).topology == "circular_or_unresolved"


def test_thresholds_can_be_overridden_without_touching_the_defaults():
    assert call_topology(tir_len=5, tir_min=5).topology == "linear"
    assert call_topology(tir_len=5).topology == "circular_or_unresolved"


def test_confusion_and_metrics():
    pairs = [("linear", "linear")] * 7 + [("linear", "circular_or_unresolved")]
    pairs += [("circular", "circular_or_unresolved")] * 8
    tp, fp, tn, fn = confusion(pairs)
    assert (tp, fp, tn, fn) == (7, 0, 8, 1)
    m = metrics(tp, fp, tn, fn)
    assert m["sensitivity"] == 0.875 and m["specificity"] == 1.0 and m["ppv"] == 1.0


def test_metrics_are_undefined_rather_than_wrong_when_a_class_is_absent():
    m = metrics(0, 0, 5, 0)
    assert m["sensitivity"] != m["sensitivity"] and m["specificity"] == 1.0
