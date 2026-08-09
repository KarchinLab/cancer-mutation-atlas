"""Tests for the CMA-66 duplicate-patient scoring and footprint algebra."""

from __future__ import annotations

import importlib.util
import math
import random
import sys
from pathlib import Path

import pytest

_SPEC = importlib.util.spec_from_file_location(
    "duplicate_patient_audit",
    Path(__file__).resolve().parent.parent / "scripts" / "duplicate_patient_audit.py",
)
assert _SPEC and _SPEC.loader
dpa = importlib.util.module_from_spec(_SPEC)
sys.modules["duplicate_patient_audit"] = dpa
_SPEC.loader.exec_module(dpa)

Footprint = dpa.Footprint
score_pair = dpa.score_pair

# A variant every test can share; weight 10 nats ~ a private singleton.
V1 = ("chr1", 150, "A", "T")
V2 = ("chr1", 250, "C", "G")
V3 = ("chr1", 350, "G", "A")
OUTSIDE = ("chr1", 5000, "T", "C")
WEIGHTS = {V1: 10.0, V2: 10.0, V3: 10.0, OUTSIDE: 10.0}

#: P(clonal variant not re-called | same patient).  Penalty is ln(DROPOUT).
DROPOUT = 0.3
PENALTY = math.log(DROPOUT)

FP = Footprint([("chr1", 100, 400)])


# --- Footprint ------------------------------------------------------------

def test_footprint_bp_and_membership():
    fp = Footprint([("chr1", 100, 200), ("chr1", 150, 300), ("chr2", 0, 50)])
    assert fp.bp == 250  # chr1 100-300 merged, plus chr2 50
    assert fp.contains("chr1", 101)     # 1-based pos inside 0-based [100,300)
    assert fp.contains("chr1", 300)     # last covered base
    assert not fp.contains("chr1", 301)
    assert not fp.contains("chr1", 100)  # 1-based 100 == 0-based 99, before start
    assert not fp.contains("chr3", 150)


def test_footprint_intersect_is_symmetric_and_correct():
    a = Footprint([("chr1", 0, 100), ("chr1", 200, 300)])
    b = Footprint([("chr1", 50, 250)])
    assert a.intersect(b).bp == 50 + 50
    assert b.intersect(a).bp == 100


def test_footprint_intersect_disjoint_is_empty():
    a = Footprint([("chr1", 0, 100)])
    assert a.intersect(Footprint([("chr1", 200, 300)])).bp == 0
    assert a.intersect(Footprint([("chr2", 0, 100)])).bp == 0


# --- scoring --------------------------------------------------------------

def test_score_is_monotonic_in_shared_variants():
    """More shared rare variants must never lower the score."""
    prev = float("-inf")
    for shared in ([V1], [V1, V2], [V1, V2, V3]):
        a = dict.fromkeys(shared, 0.4)
        b = dict.fromkeys(shared, 0.4)
        score, n, _, _ = score_pair(a, b, FP, WEIGHTS, 0.25, DROPOUT)
        assert n == len(shared)
        assert score > prev
        prev = score


def test_identical_samples_score_maximum_and_incur_no_penalty():
    a = {V1: 0.5, V2: 0.5, V3: 0.5}
    score, n_shared, n_disc, sw = score_pair(a, dict(a), FP, WEIGHTS, 0.25, DROPOUT)
    assert n_shared == 3
    assert n_disc == 0
    assert score == pytest.approx(sw) == pytest.approx(30.0)


def test_disjoint_samples_score_below_zero_via_penalty():
    a = {V1: 0.5}
    b = {V2: 0.5}
    score, n_shared, n_disc, _ = score_pair(a, b, FP, WEIGHTS, 0.25, DROPOUT)
    assert n_shared == 0
    assert n_disc == 2          # one clonal variant unmatched on each side
    assert score == pytest.approx(2 * PENALTY)


def test_discordance_penalty_fires_only_for_clonal_variants():
    """A subclonal variant missing from the partner is uninformative -- low-VAF
    calls drop out between assays for ordinary sampling reasons."""
    a = {V1: 0.5, V2: 0.02}     # V2 subclonal
    b = {V1: 0.5}
    _, n_shared, n_disc, _ = score_pair(a, b, FP, WEIGHTS, 0.25, DROPOUT)
    assert n_shared == 1
    assert n_disc == 0


def test_missing_vaf_never_penalised():
    """GENIE rows can carry a null VAF; absence of evidence isn't clonality."""
    a = {V1: 0.5, V2: None}
    b = {V1: 0.5}
    _, _, n_disc, _ = score_pair(a, b, FP, WEIGHTS, 0.25, DROPOUT)
    assert n_disc == 0


def test_variants_outside_the_shared_footprint_are_ignored_entirely():
    """The bug a union footprint would introduce: penalising one sample for a
    locus the other's panel never targeted."""
    a = {V1: 0.5, OUTSIDE: 0.9}
    b = {V1: 0.5}
    score, n_shared, n_disc, _ = score_pair(a, b, FP, WEIGHTS, 0.25, DROPOUT)
    assert n_shared == 1
    assert n_disc == 0, "clonal variant outside the footprint must not penalise"
    assert score == pytest.approx(10.0)


def test_shared_variant_outside_footprint_earns_nothing():
    a = {OUTSIDE: 0.5}
    b = {OUTSIDE: 0.5}
    score, n_shared, _, _ = score_pair(a, b, FP, WEIGHTS, 0.25, DROPOUT)
    assert n_shared == 0
    assert score == pytest.approx(0.0)


def test_unknown_variant_weight_defaults_to_zero_not_crash():
    a = {("chr1", 199, "A", "G"): 0.5}
    b = dict(a)
    score, n_shared, _, _ = score_pair(a, b, FP, {}, 0.25, DROPOUT)
    assert n_shared == 1
    assert score == pytest.approx(0.0)


# --- threshold ------------------------------------------------------------

def test_threshold_on_empty_input_admits_nothing():
    thr, _ = dpa.fit_null_threshold([], 1000, 0.01)
    assert thr == float("inf")


def test_threshold_is_never_below_the_multiple_testing_floor():
    """A log-odds score must exceed ln(number of comparisons); that floor is
    what keeps the answer sane when the fitted scale collapses."""
    thr, detail = dpa.fit_null_threshold([0.0] * 500, 1_000_000, 0.01)
    assert thr >= math.log(1_000_000)
    assert detail["binding"] == "floor"


def test_true_positives_in_the_tail_do_not_inflate_the_threshold():
    """The regression that motivated fitting the null to the bulk: a raw upper
    quantile uses the signal as its own cutoff, so the planted duplicates set
    the bar they then have to clear."""
    noise = [random.gauss(0.0, 1.0) for _ in range(2000)]
    planted = [500.0] * 5
    thr, _ = dpa.fit_null_threshold(noise + planted, 2000, 0.01)
    assert thr < 500.0, "planted outliers must not define the threshold"
    assert sum(s >= thr for s in planted) == 5


def test_threshold_does_not_degenerate_onto_the_maximum_at_small_n():
    """With 59 candidates a 99th-percentile cutoff lands on the single largest
    score, reporting exactly one hit regardless of the data."""
    scores = [random.gauss(0.0, 1.0) for _ in range(59)] + [80.0, 75.0]
    thr, _ = dpa.fit_null_threshold(scores, 15_000, 0.01)
    assert sum(s >= thr for s in scores) == 2
