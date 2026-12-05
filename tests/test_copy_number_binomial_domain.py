"""Regression tests: the penalized binomial pinned solve of decifer2 is at the optimum of Problem 1, and exact pins that
force a VAF above 1 on a row without reference reads are reported infeasible at once.

Run from the repository root with the python module of a build on the path:

    PYTHONPATH=build/src python -m pytest -q tests

The instances in data/cn_domain_cases.json are pinned solves of decifer2 (tree, sample) pairs at one EM state of an
HG008 chr6/7 fit, with the binomial loss, the pin penalty w (f_c - t_c)^2 (w = 1e7) and eps = 1e-5 as decifer2 calls the
solver. A cvxpy/Clarabel check that left out the domain 0 <= y_i <= hat c_s on rows whose log terms do not impose it
(v_i = d_i: no reference reads, so no -log(1 - y / hat c) term) reported fastppm-CN up to 1,817 above the optimum on
them (reference_open). That check solved a different problem: its points put a VAF up to 1.031 (open_vaf_max), where the
binomial loss of Problem 1 is +inf. Against the optimum with the domain (reference), fastppm-CN is within the tolerance
on all of them, and its lower bound is never above it.

With exact pins, eight of these instances have a row with only variant reads whose y_i = E_i f is above hat c_s at every
point that keeps the pins. The solver flagged pins infeasible only for rows with reference reads (>= hat c_s) and ran
the full 100,000 iterations with an infinite loss on the others; it now flags them before iterating.

Every stored reference is a value attained by a feasible point (Clarabel's, its usages clipped at 0 and its frequencies
scaled toward the root until every VAF is at most 1), so a lower bound above it is invalid.
"""
import json
from pathlib import Path

import numpy as np
import pytest

fastppm = pytest.importorskip("fastppm")

try:
    import cvxpy as cp
except ImportError:
    cp = None
needs_cvxpy = pytest.mark.skipif(cp is None, reason="cvxpy (Clarabel) is needed for the reference optimum")

CASES = json.loads((Path(__file__).parent / "data" / "cn_domain_cases.json").read_text())
# The two instances on which the penalized solve stops at 100,000 iterations without the certificate: the gap stalls
# at 2.6e-5 and 5.7e-5 (eps 1e-5), at a point within 1e-4 of the optimum.
STALLS = {"tree 49 sample 8", "tree 60 sample 5"}


# rounding between the solver's loss of its point and objective() here (the loss sums ~20 terms of ~1e3; observed lower
# bounds exceed the loss by at most 4e-8 on 4730)
RTOL = 1e-10


def atol(ref):
    return 1e-4 + 1e-8 * abs(ref)


def ids(c):
    return c["name"].split(", ")[-1]


def instance(case):
    kw = dict(case["kwargs"])
    kw["multiplicity"] = np.asarray(kw["multiplicity"], np.int32)
    kw["segment"] = np.asarray(kw["segment"], np.int32)
    kw["variant"] = np.asarray(kw["variant"], float)
    kw["total"] = np.asarray(kw["total"], float)
    kw["states"] = [[tuple(s) for s in st] for st in kw["states"]]
    kw["state_fractions"] = [[tuple(x) for x in sf] for sf in kw["state_fractions"]]
    pen = [(int(x), float(t), float(w)) for x, t, w in case["node_penalty"]]
    return kw, pen


def rows(kw):
    par = np.array(kw["parent"])
    m = np.asarray(kw["multiplicity"], float)
    E = m.copy()
    E[:, 1:] -= m[:, par[1:]]
    den = np.asarray(kw["mean_copy_number"])[np.asarray(kw["segment"])]
    return par, E, den


def objective(kw, pen, f, domain=True):
    """Problem 1 at frequencies f with the penalty (pen) as a squared loss; the state rows have weight 1e-12 and no
    state fractions, so they add at most 1e-11 and are left out. +inf outside 0 <= VAF <= 1 (domain)."""
    _, E, den = rows(kw)
    p = E @ np.asarray(f) / den
    v, d = np.asarray(kw["variant"]), np.asarray(kw["total"])
    if domain and (np.any(p < 0) or np.any(p > 1)):
        return np.inf
    with np.errstate(divide="ignore", invalid="ignore"):
        L = np.where(v > 0, -v * np.log(p), 0.0).sum() + np.where(d > v, -(d - v) * np.log1p(-p), 0.0).sum()
    return float(L + sum(w * (f[x] - t) ** 2 for x, t, w in pen))


def reference(kw, pen, domain=True, exact=False):
    """Clarabel on Problem 1: (status, optimal value, f). domain: 0 <= y_i <= hat c_s on every row. exact: f_x = t
    for every pin instead of the penalty."""
    par, E, den = rows(kw)
    k = len(par)
    v = np.asarray(kw["variant"])
    r = np.asarray(kw["total"]) - v
    f = cp.Variable(k)
    C = np.zeros((k, k))
    for x in range(1, k):
        C[par[x], x] = 1.0
    y = E @ f
    cons = [(np.eye(k) - C) @ f >= 0, f[0] == 1] + ([y >= 0, y <= den] if domain else [])
    if exact:
        cons += [f[x] == t for x, t, w in pen]
        obj = 0
    else:
        obj = sum(w * cp.square(f[x] - t) for x, t, w in pen)
    obj = obj - cp.sum(cp.multiply(v[v > 0], cp.log(y[v > 0] / den[v > 0])))
    obj = obj - cp.sum(cp.multiply(r[r > 0], cp.log(1 - y[r > 0] / den[r > 0])))
    pr = cp.Problem(cp.Minimize(obj), cons)
    pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-10, tol_feas=1e-10, max_iter=500)
    return pr.status, pr.value, (None if f.value is None else np.asarray(f.value))


@pytest.mark.parametrize("case", CASES, ids=ids)
def test_penalty_at_optimum(case):
    """The penalized solve (decifer2's call) is within eps of the domain optimum where it reports convergence, its
    lower bound is never above the loss of its own feasible point (to rounding), and it is never more than the
    tolerance below the optimum."""
    kw, pen = instance(case)
    r = fastppm.regress_copy_number(**kw, node_penalty=pen, eps=case["eps"])
    ref, L, lb = case["reference"], r["loss"], r["lower_bound"]
    f = np.asarray(r["frequencies"])
    assert abs(objective(kw, pen, f) - L) <= 1e-6 * max(1.0, L)
    assert lb <= objective(kw, pen, f) + RTOL * max(1.0, abs(L)), f"lower bound {lb} above its own feasible point"
    assert L >= ref - atol(ref)
    if r["converged"]:
        assert L - lb <= case["eps"] * (1 + 1e-9)
        assert L <= ref + case["eps"] + atol(ref), f"converged at {L}, above the optimum {ref}"
    else:
        assert ids(case) in STALLS
        assert r["iterations"] == 100000 and L <= ref + 1e-3


def test_open_reference_leaves_the_domain():
    """Where the optimum without the domain is lower, its point has a VAF above 1 (the data behind the reported
    gaps of up to 1,817)."""
    lower = [c for c in CASES if c["reference_open"] < c["reference"] - 1e-3]
    assert len(lower) >= 11
    for c in lower:
        assert c["open_vaf_max"] > 1.0 + 1e-3
    assert max(c["reference"] - c["reference_open"] for c in CASES) > 1800.0


@pytest.mark.parametrize("case", CASES, ids=ids)
def test_exact_pins(case):
    """Exact pins: feasible instances reach the optimum; the others (a row with only variant reads forced to a VAF
    above 1) are reported infeasible before the first iteration."""
    kw, pen = instance(case)
    r = fastppm.regress_copy_number(**kw, node_penalty=pen, eps=case["eps"], exact_pins=True)
    if case["reference_exact"] is None:
        assert r["pins_infeasible"] and not r["converged"] and r["iterations"] == 0
        return
    ref = case["reference_exact"]
    assert not r["pins_infeasible"] and r["converged"]
    f = np.asarray(r["frequencies"])
    assert r["lower_bound"] <= objective(kw, [], f) + RTOL * max(1.0, abs(r["loss"]))
    assert r["loss"] <= ref + case["eps"] + atol(ref)
    for x, t, w in pen:
        assert f[x] == pytest.approx(t, abs=1e-9)


@needs_cvxpy
@pytest.mark.parametrize("case", CASES, ids=ids)
def test_reference_values(case):
    """The stored references are Clarabel's optima of the domain model, and the exact pins stored as infeasible are
    those under which some VAF must exceed 1 (guards the data file)."""
    kw, pen = instance(case)
    st, val, _ = reference(kw, pen)
    assert st in ("optimal", "optimal_inaccurate")
    assert abs(val - case["reference"]) <= 1e-3 + 1e-7 * abs(val)
    m = vaf_margin(kw, pen)
    assert m == pytest.approx(case["exact_vaf_margin"], abs=1e-9)
    if case["reference_exact"] is None:
        assert m > 1e-8  # tree 12 sample 0: 2.0e-8, within Clarabel's feasibility tolerance on the full problem
    else:
        assert m < 0
        st, val, _ = reference(kw, pen, exact=True)
        assert abs(val - case["reference_exact"]) <= 1e-3 + 1e-7 * abs(val)


def vaf_margin(kw, pen):
    """min over the frequencies that keep the pins exactly of max_i (y_i / hat c_s) - 1, by an LP: positive when every
    such point has a VAF above 1."""
    par, E, den = rows(kw)
    k = len(par)
    f, s = cp.Variable(k), cp.Variable()
    C = np.zeros((k, k))
    for x in range(1, k):
        C[par[x], x] = 1.0
    cons = [(np.eye(k) - C) @ f >= 0, f[0] == 1, (E @ f) / den <= 1 + s] + [f[x] == t for x, t, w in pen]
    cp.Problem(cp.Minimize(s), cons).solve(solver=cp.CLARABEL, tol_feas=1e-12, tol_gap_abs=1e-14, tol_gap_rel=1e-14)
    return float(s.value)


# --- the infeasibility test on a small instance ----------------------------------------------------------------------

def small(pin_node, target, exact=True):
    """A chain 0 -> 1 -> 2. Row 0 is present in clones 1 and 2 (y_0 = f_1) with only variant reads and hat c 0.5;
    row 1 is in clone 2 only (y_1 = f_2), segment 1 with hat c 2. One pin f_{pin_node} = target."""
    return dict(
        parent=[-1, 0, 1],
        states=[[(1, 1)] * 3, [(1, 1)] * 3],
        multiplicity=np.array([[0, 1, 1], [0, 0, 1]], np.int32),
        segment=np.array([0, 1], np.int32),
        variant=np.array([10.0, 2.0]),
        total=np.array([10.0, 10.0]),
        state_fractions=[[(1, 1, 1.0)], [(1, 1, 1.0)]],
        mean_copy_number=[0.5, 2.0],
        eps=1e-8,
        node_penalty=[(pin_node, target, 1e7)],
        exact_pins=exact,
    )


@pytest.mark.parametrize("pin_node,target", [(2, 0.6), (1, 0.6), (2, 0.5 + 1e-9)])
def test_small_vaf_above_one_infeasible(pin_node, target):
    """f_2 = 0.6 (or f_1 = 0.6, a constant row) forces y_0 = f_1 >= 0.6 > hat c = 0.5 on a row without reference reads:
    the loss is +inf at every point that keeps the pin. Before the fix: 100,000 iterations, loss inf, not flagged."""
    r = fastppm.regress_copy_number(**small(pin_node, target))
    assert r["pins_infeasible"] and not r["converged"] and r["iterations"] == 0


def test_small_vaf_one_feasible():
    """f_2 = 0.5 puts y_0 at hat c exactly (VAF 1, the loss 0 on a row with only variant reads): feasible, and the
    optimum is f_1 = 0.5 with loss -2 log(1/4) - 8 log(3/4)."""
    r = fastppm.regress_copy_number(**small(2, 0.5))
    assert not r["pins_infeasible"] and r["converged"]
    f = np.asarray(r["frequencies"])
    assert f[1] == pytest.approx(0.5, abs=1e-9) and f[2] == 0.5
    assert r["loss"] == pytest.approx(-2 * np.log(0.25) - 8 * np.log(0.75), abs=1e-6)


def test_small_penalty_keeps_the_domain():
    """The same pin as a penalty: the solve keeps the VAF at most 1 and pays the penalty instead."""
    r = fastppm.regress_copy_number(**small(2, 0.6, exact=False))
    assert r["converged"]
    f = np.asarray(r["frequencies"])
    assert f[1] <= 0.5 * (1 + 1e-12)


def test_small_vaf_above_one_by_rounding_only():
    """A pin 5e-13 relative above hat c: the VAF is above 1 at every point that keeps the pin, so the pins are
    infeasible, as the constant-row test and binomial_loss say (round 1 left a band of 1e-12 relative unflagged, where
    the solve ran to max_iterations at loss +inf)."""
    r = fastppm.regress_copy_number(**dict(small(2, 0.5 * (1 + 5e-13)), max_iterations=2000))
    assert r["pins_infeasible"] and r["iterations"] == 0


def test_two_pins_sum_above_hat_c():
    """Pins 0.1 and 0.2 below a free clone whose row (only variant reads) has hat c 0.3: in floating point
    0.1 + 0.2 > 0.3 (also as real numbers: the doubles 0.1 and 0.2 sum to 0.3000000000000000166 > the double 0.3), so
    every point that keeps the pins has a VAF above 1."""
    kw = dict(
        parent=[-1, 0, 1, 1],
        states=[[(1, 1)] * 4, [(1, 1)] * 4],
        multiplicity=np.array([[0, 1, 1, 1], [0, 0, 1, 0], [0, 0, 0, 1]], np.int32),
        segment=np.array([0, 1, 1], np.int32),
        variant=np.array([10.0, 2.0, 2.0]),
        total=np.array([10.0, 10.0, 10.0]),
        state_fractions=[[(1, 1, 1.0)], [(1, 1, 1.0)]],
        mean_copy_number=[0.3, 2.0],
        eps=1e-8,
        max_iterations=2000,
        node_penalty=[(2, 0.1, 1e7), (3, 0.2, 1e7)],
        exact_pins=True,
    )
    r = fastppm.regress_copy_number(**kw)
    assert r["pins_infeasible"] and r["iterations"] == 0


def test_small_constant_row_vaf_one_feasible():
    """f_1 pinned at hat c = 0.5: row 0 is constant at VAF exactly 1 (loss 0); feasible, f_2 at the optimum of row 1
    (VAF 0.2, f_2 = 0.4)."""
    r = fastppm.regress_copy_number(**small(1, 0.5))
    assert not r["pins_infeasible"] and r["converged"]
    f = np.asarray(r["frequencies"])
    assert f[1] == 0.5 and f[2] == pytest.approx(0.4, abs=1e-6)
    assert r["loss"] == pytest.approx(-2 * np.log(0.2) - 8 * np.log(0.8), abs=1e-6)


@pytest.mark.parametrize("extra", [dict(error_rate=0.01), dict(error_threshold=0.01),
                                   dict(precision=50.0, error_threshold=0.01),
                                   dict(precision=50.0, error_rate=0.01)],
                         ids=["rate", "tangent", "bb-tangent", "bb-rate"])
def test_small_tangent_rows_unaffected(extra):
    """Rows with a tangent point > 0 (read-error rate, error_threshold alone, beta-binomial with either) have a finite
    loss beyond VAF 1: the same pin (y_0 = f_1 >= 0.6 > hat c 0.5) is feasible and converges."""
    r = fastppm.regress_copy_number(**dict(small(2, 0.6), eps=1e-6, **extra))
    assert not r["pins_infeasible"] and r["converged"]
    assert np.asarray(r["frequencies"])[1] >= 0.6 - 1e-12


def test_small_beta_binomial_without_tangent_infeasible():
    """A beta-binomial row with tangent point 0 keeps the domain VAF in [0, 1]: the same pin is infeasible."""
    r = fastppm.regress_copy_number(**dict(small(2, 0.6), precision=50.0))
    assert r["pins_infeasible"] and r["iterations"] == 0


# --- regress_copy_number_pinned: the batched call decifer2 uses ------------------------------------------------------

def pinned_tree(**extra):
    """One segment, a chain 0 -> 1 -> 2: row 0 in clones 1 and 2 with multiplicity 2 (y_0 = 2 f_1) and only variant
    reads, row 1 in clone 2 (y_1 = f_2); hat c 1 in both samples. Clone 2 is pinned."""
    t = dict(
        parent=[-1, 0, 1],
        states=[(1, 1)] * 3,
        multiplicity=np.array([[0, 2, 2], [0, 0, 1]], np.int32),
        variant=np.array([[10.0, 10.0], [2.0, 2.0]]),
        total=np.array([[10.0, 10.0], [10.0, 10.0]]),
        mu_states=[(1, 1)],
        mu=np.array([[1.0, 1.0]]),
        mean_copy_number=np.array([1.0, 1.0]),
        weight=1.0,
        pin_nodes=np.array([2], np.int32),
    )
    t.update(extra)
    return t


def test_pinned_batch_fallback_infeasible():
    """Sample 0 pins f_2 = 0.4 (y_0 >= 0.8, feasible); sample 1 pins f_2 = 0.6 (y_0 >= 1.2 > hat c on a row without
    reference reads). With exact pins sample 1 falls back to the penalty with fallback 2 after 0 exact iterations, and
    its frequencies and loss equal those of the penalty-only call."""
    tg = np.array([[0.4, 0.6]])
    ex = fastppm.regress_copy_number_pinned([pinned_tree()], tg, pin_weight=1e7, eps=1e-6, exact_pins=True)
    pe = fastppm.regress_copy_number_pinned([pinned_tree()], tg, pin_weight=1e7, eps=1e-6)
    assert list(np.asarray(ex["fallback"])[0]) == [0, 2]
    assert np.asarray(ex["exact_iterations"])[0, 1] == 0
    assert np.asarray(ex["converged"])[0, 0] and np.asarray(ex["converged"])[0, 1]
    F, Fp = np.asarray(ex["frequencies"][0]), np.asarray(pe["frequencies"][0])
    assert F[2, 0] == pytest.approx(0.4, abs=1e-9)
    np.testing.assert_array_equal(F[:, 1], Fp[:, 1])
    assert np.asarray(ex["loss"])[0, 1] == np.asarray(pe["loss"])[0, 1]
    assert 2 * F[1, 1] <= 1.0 + 1e-12  # the penalty solve keeps the VAF at most 1


def test_pinned_batch_error_rate_exact():
    """The same batch under the read-error model (rate 0.01): the loss is finite beyond VAF 1, so both samples keep
    the exact pins (fallback 0)."""
    tg = np.array([[0.4, 0.6]])
    ex = fastppm.regress_copy_number_pinned([pinned_tree(error_rate=0.01)], tg, pin_weight=1e7, eps=1e-6,
                                            exact_pins=True)
    assert list(np.asarray(ex["fallback"])[0]) == [0, 0]
    F = np.asarray(ex["frequencies"][0])
    assert F[2, 0] == pytest.approx(0.4, abs=1e-9) and F[2, 1] == pytest.approx(0.6, abs=1e-9)
