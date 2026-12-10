"""Checks for the heteroskedastic (shift-aware) profile criterion and the Kratky W1 criterion."""
import numpy as np

from accountable import AccuracyCriterion
from accountable.criteria import hetero_tolerance


def grid(n=400):
    return np.geomspace(0.005, 0.32, n)


def peak(q, q0, rel_width=0.05, amp=5.0, base=0.2):
    return base + amp * np.exp(-0.5 * (np.log(q / q0) / rel_width) ** 2)


def test_identical_curves_score_zero():
    q = grid()
    I = peak(q, 0.05)[None, :]
    for crit in (AccuracyCriterion(kind="hetero", q=q, rtol=0.01, atol=0.01, shift_rel=0.01),
                 AccuracyCriterion(kind="w1", q=q, w1_tol=0.02, rtol=0.05)):
        assert np.allclose(crit.stats(I, I)["score"], 0.0)


def test_shift_term_tolerates_small_shift():
    q = grid(800)
    s = 0.004                                    # a relative shift of 0.4 % in q
    truth = peak(q, 0.05)[None, :]
    pred = peak(q, 0.05 * (1 + s))[None, :]
    flat = AccuracyCriterion(kind="hetero", q=q, rtol=0.01, atol=0.01, shift_rel=0.0)
    aware = AccuracyCriterion(kind="hetero", q=q, rtol=0.01, atol=0.01, shift_rel=2 * s)
    # the shift breaches the flat envelope on the flanks and stays inside the shift-aware one
    assert flat.stats(truth, pred)["rho_max"][0] > 1.0
    assert aware.stats(truth, pred)["rho_max"][0] < 1.0


def test_tolerance_is_quadrature_sum():
    q = grid()
    I = peak(q, 0.05)
    tau = hetero_tolerance(I, q, rtol=0.0, atol=0.0, shift_rel=1.0)[0]
    assert np.allclose(tau, np.abs(np.gradient(I, np.log(q))))
    tau0 = hetero_tolerance(I, q, rtol=0.0, atol=0.3, shift_rel=0.0)[0]
    assert np.allclose(tau0, 0.3)


def test_w1_measures_relative_shift():
    q = grid(1200)
    d = 0.01                                     # shift by a factor exp(d) along ln q
    truth = peak(q, 0.05, base=0.0)[None, :]
    pred = peak(q, 0.05 * np.exp(d), base=0.0)[None, :]
    # The Kratky weight q^3 (per dln q) also moves the weighted profile, so compare
    # against W1 computed on the weighted, normalised curves directly.
    st = AccuracyCriterion(kind="w1", q=q, w1_tol=1.0, rtol=1e9).stats(truth, pred)
    assert 0.5 * d < st["w1"][0] < 2.0 * d


def test_scores_scale_inversely_with_tolerance():
    q = grid()
    rng = np.random.default_rng(0)
    truth = peak(q, 0.05)[None, :]
    pred = truth * (1 + 0.05 * rng.standard_normal(truth.shape))
    a = AccuracyCriterion(kind="hetero", q=q, rtol=0.01, atol=0.01, shift_rel=0.02)
    b = AccuracyCriterion(kind="hetero", q=q, rtol=0.02, atol=0.02, shift_rel=0.04)
    assert np.allclose(a.stats(truth, pred)["score"], 2 * b.stats(truth, pred)["score"])
    c = AccuracyCriterion(kind="w1", q=q, w1_tol=0.01, rtol=0.02)
    e = AccuracyCriterion(kind="w1", q=q, w1_tol=0.02, rtol=0.04)
    assert np.allclose(c.stats(truth, pred)["score"], 2 * e.stats(truth, pred)["score"])


def test_additive_tolerance():
    q = grid()
    I = peak(q, 0.05)[None, :]
    pred = I + 0.1
    crit = AccuracyCriterion(kind="additive", rtol=0.0, atol=0.1, sqrt_coef=0.0)
    assert np.allclose(crit.stats(I, pred)["score"], 1.0)
    crit2 = AccuracyCriterion(kind="additive", rtol=0.0, atol=0.0, sqrt_coef=1.0)
    expect = np.mean(0.1 / np.sqrt(pred[0]))
    assert np.isclose(crit2.stats(I, pred)["score"][0], expect)
