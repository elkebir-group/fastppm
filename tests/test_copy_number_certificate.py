"""Regression tests: the certificate of fastppm-CN (regress_copy_number) is honest under node penalties.

Run from the repository root with the python module of a build on the path:

    PYTHONPATH=build/src python -m pytest -q tests

The lower bound d(beta) (24) sums h_i(beta_i) = min over y in [0, c] of L_i(y) - beta_i y. h_snv evaluated the loss at
the minimizer y through 1 - y / c; when y is within rounding of c (a row whose reference reads are a rounding residue of
real-valued reads, d - v ~ 1e-14 d, or a large beta) that is log(0), a term +inf, a lower bound +inf and a gap -inf, so
the run stopped at once with converged true, far above the optimum (by 28 on a decifer2 instance, by up to 2e5 on the
synthetic ones below).

The instances in data/cn_pinned_cases.json are pinned solves of decifer2 (tree, sample) pairs and synthetic draws; each
reference is the optimum of Problem 1 with the penalty by cvxpy/Clarabel, with L_i = +inf outside 0 <= y_i <= hat c_i as
in the paper. reference_open is the optimum without that domain where a row has no log term on the side (v_i = d_i: no
upper bound on y_i); it is lower only by putting a VAF above 1 (open_vaf_max), which Problem 1 excludes.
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

CASES = json.loads((Path(__file__).parent / "data" / "cn_pinned_cases.json").read_text())
EPS = 1e-5


def atol(ref):
    return 1e-4 + 1e-8 * abs(ref)


def objective(kw, pen, f):
    """Problem 1 with the node penalty at frequencies f (all rows binomial: the instances have no state fractions
    and segment weight 1e-12); +inf outside 0 <= VAF <= 1."""
    par = np.array(kw["parent"]); m = np.asarray(kw["multiplicity"], float)
    E = m.copy(); E[:, 1:] -= m[:, par[1:]]
    den = np.asarray(kw["mean_copy_number"])[np.asarray(kw["segment"])]
    p = E @ np.asarray(f) / den
    v = np.asarray(kw["variant"]); d = np.asarray(kw["total"])
    if np.any(p < 0) or np.any(p > 1):
        return np.inf
    with np.errstate(divide="ignore", invalid="ignore"):
        L = np.where(v > 0, -v * np.log(p), 0.0).sum() + np.where(d > v, -(d - v) * np.log1p(-p), 0.0).sum()
    return float(L + sum(w * (f[x] - t) ** 2 for x, t, w in pen))


def reference(kw, pen, domain=True):
    """Clarabel on Problem 1 with the penalty; domain: 0 <= y_i <= hat c_i for every row."""
    par = np.array(kw["parent"]); k = len(par); m = np.asarray(kw["multiplicity"], float)
    E = m.copy(); E[:, 1:] -= m[:, par[1:]]
    den = np.asarray(kw["mean_copy_number"])[np.asarray(kw["segment"])]
    v = np.asarray(kw["variant"]); r = np.asarray(kw["total"]) - v
    f = cp.Variable(k); C = np.zeros((k, k))
    for x in range(1, k):
        C[par[x], x] = 1.0
    y = E @ f
    cons = [(np.eye(k) - C) @ f >= 0, f[0] == 1] + ([y >= 0, y <= den] if domain else [])
    obj = sum(w * cp.square(f[x] - t) for x, t, w in pen)
    if (v > 0).any():
        obj = obj - cp.sum(cp.multiply(v[v > 0], cp.log(y[v > 0] / den[v > 0])))
    if (r > 0).any():
        obj = obj - cp.sum(cp.multiply(r[r > 0], cp.log(1 - y[r > 0] / den[r > 0])))
    pr = cp.Problem(cp.Minimize(obj), cons)
    pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-9, tol_feas=1e-10)
    return float(pr.value), np.asarray(f.value)


def solve(case):
    pen = [(int(x), float(t), float(w)) for x, t, w in case["node_penalty"]]
    return fastppm.regress_copy_number(**case["kwargs"], node_penalty=pen, eps=EPS), pen


def check_certificate(r, ref):
    lb, L = r["lower_bound"], r["loss"]
    assert lb <= ref + atol(ref), f"lower bound {lb} above the optimum {ref}"
    if r["converged"]:
        assert np.isfinite(lb) and np.isfinite(L), "converged with a non-finite bound"
        assert L - lb <= EPS * (1 + 1e-9), f"converged with gap {L - lb}"
        assert L <= ref + EPS + atol(ref), f"converged at {L}, above the optimum {ref}"


@pytest.mark.parametrize("case", [c for c in CASES if c["reference"] is not None], ids=lambda c: c["name"])
def test_decifer2_instances(case):
    r, pen = solve(case)
    assert r["converged"]
    assert abs(objective(case["kwargs"], pen, np.asarray(r["frequencies"])) - r["loss"]) <= 1e-6 * max(1.0, r["loss"])
    check_certificate(r, case["reference"])


@needs_cvxpy
@pytest.mark.parametrize("case", [c for c in CASES if c["reference"] is None], ids=lambda c: c["name"])
def test_rounding_residue_reads(case):
    """A row with d - v a rounding residue of d: before the fix, converged with lower bound +inf far above OPT."""
    r, pen = solve(case)
    ref, _ = reference(case["kwargs"], pen)
    check_certificate(r, ref)
    assert r["converged"]


def test_vaf_domain():
    """fastppm keeps every VAF in [0, 1]; where the optimum without that domain is lower, it has a VAF above 1."""
    for case in CASES:
        if case["reference"] is None or case["reference_open"] >= case["reference"] - 1e-3:
            continue
        assert case["open_vaf_max"] > 1.0 + 1e-6
        r, pen = solve(case)
        assert abs(r["loss"] - case["reference"]) <= EPS + atol(case["reference"])


@needs_cvxpy
def test_reference_values():
    """The stored references are the optima of the domain model (guards the data file)."""
    for case in CASES:
        if case["reference"] is None:
            continue
        pen = [(int(x), float(t), float(w)) for x, t, w in case["node_penalty"]]
        ref, f = reference(case["kwargs"], pen)
        assert abs(ref - case["reference"]) <= 1e-3 + 1e-7 * abs(ref)
