"""A weight per SNV row of fastppm-CN (`row_weight`, e.g. the responsibility of the (SNV, profile) pair the row holds):
the SNV term of the loss is the sum over rows i of row_weight[i] L_i(y_i), for the binomial, read-error and
beta-binomial losses.

Run from the repository root with the python module of a build on the path:

    PYTHONPATH=build/src python -m pytest -q tests

For the binomial and read-error losses a row of weight rw has rw L(y; v, d) = L(y; rw v, rw d), so a weighted row is the
row with the reads rw v, rw d (bit for bit). The beta-binomial loss is not linear in the reads: its weighted rows are
checked against a cvxpy/Clarabel reference of the weighted sum (the DCP form of test_copy_number_beta_binomial.py for
integer counts, each row's terms times its weight). A row of weight 0 has loss 0 and keeps its domain: it is the row with
the reads 0, 0, bit for bit. Weight 1 keeps every loss bit-identical (against the build in FASTPPM_BASELINE when set).
"""
import json
import math
import os
import subprocess
import sys

import numpy as np
import pytest

fastppm = pytest.importorskip("fastppm")
cp = pytest.importorskip("cvxpy")
sps = pytest.importorskip("scipy.special")

import test_copy_number_beta_binomial as bbt  # noqa: E402  (helpers: instances, rows of E, the bracket B_n)

EPS = 1e-5
INF = float("inf")
KEYS = ("frequencies", "loss", "lower_bound", "iterations")
WARM_ITERATIONS = 5  # measured: 3 (cold start: 35)
CONSENSUS_RTOL = 1e-6  # measured: 3e-8 (binomial), 3e-11 (beta-binomial), relative to the joint optimum


def atol(ref):
    return 1e-4 + 1e-8 * abs(ref)


def per_row(x, n, default):
    return np.broadcast_to(np.asarray(default if x is None else x, float), (n,)).copy()


# --- the weighted loss and its reference ---------------------------------------------------------------------------


def row_terms(kw, f, s, e, tau):
    """The loss L_i of every SNV row at frequencies f (n,), with per-row precision s, rate e and tangent point tau."""
    _, E = bbt.event_rows(kw)
    n = len(kw["variant"])
    den = np.asarray(kw["mean_copy_number"])[np.asarray(kw["segment"])]
    x = E @ np.asarray(f) / den
    v = np.asarray(kw["variant"], float); d = np.asarray(kw["total"], float); r = d - v
    a = 1 - 2 * e
    t1, t2 = e + a * x, e + a * (1 - x)
    out = np.zeros(n)
    for i in range(n):
        if np.isfinite(s[i]):
            out[i] = float(bbt.bb_bracket(t1[i], v[i], s[i], tau[i]) + bbt.bb_bracket(t2[i], r[i], s[i], tau[i])
                           + sps.gammaln(s[i] + d[i]) - sps.gammaln(s[i]) - d[i] * np.log(s[i]))
        else:
            for cnt, t in ((v[i], t1[i]), (r[i], t2[i])):
                if cnt > 0:
                    out[i] += cnt * (-np.log(t) if t >= tau[i] else -np.log(tau[i]) - (t - tau[i]) / tau[i])
    return out


def objective(kw, pen, f, rw, s=None, e=None, tau=None):
    """The weighted SNV losses plus the squared losses at f (a row of weight 0 contributes 0 inside its domain; f is
    a point of fastppm's, so every row is inside its domain)."""
    n = len(kw["variant"])
    rw = per_row(rw, n, 1.0); s = per_row(s, n, INF); e = per_row(e, n, 0.0)
    tau = e.copy() if tau is None else per_row(tau, n, 0.0)
    on = rw > 0
    L = float(np.sum(rw[on] * row_terms(kw, f, s, e, tau)[on]))
    L += sum(ws * (row @ f - mu) ** 2 for row, mu, ws in bbt.state_rows(kw))
    return float(L + sum(wt * (f[nd] - t) ** 2 for nd, t, wt in pen))


def reference_terms(kw, pen, rw, s=None, e=None, tau=None, pins=()):
    """(f, objective, constraints, constant) of the weighted problem for Clarabel, with exact pins [(node, target)]:
    binomial and read-error rows as in test_copy_number_read_error.py, beta-binomial rows (integer counts) in the DCP
    form of test_copy_number_beta_binomial.py, each row's terms times its weight. The domain 0 <= y <= hat c of a row
    with tangent point 0 does not depend on its weight (also at weight 0)."""
    par, E = bbt.event_rows(kw); k = len(par)
    n = len(kw["variant"])
    rw = per_row(rw, n, 1.0); s = per_row(s, n, INF); e = per_row(e, n, 0.0)
    tau = e.copy() if tau is None else per_row(tau, n, 0.0)
    den = np.asarray(kw["mean_copy_number"])[np.asarray(kw["segment"])]
    v = np.asarray(kw["variant"], float); d = np.asarray(kw["total"], float); r = d - v
    f = cp.Variable(k); C = np.zeros((k, k))
    for x in range(1, k):
        C[par[x], x] = 1.0
    x = cp.multiply(E @ f, 1 / den)
    a = 1 - 2 * e
    t1, t2 = cp.multiply(a, x) + e, cp.multiply(a, 1 - x) + e
    cons = [(np.eye(k) - C) @ f >= 0, f[0] == 1] + [f[nd] == t for nd, t in pins]
    on = rw > 0
    dom = np.flatnonzero(tau == 0)
    if dom.size:
        cons += [x[dom] >= 0, x[dom] <= 1]
    obj = sum(wt * cp.square(f[nd] - t) for nd, t, wt in pen) + sum(
        ws * cp.square(row @ f - mu) for row, mu, ws in bbt.state_rows(kw))
    const = 0.0
    bb = np.isfinite(s)
    for cnt, t in ((v, t1), (r, t2)):
        j = np.flatnonzero(on & ~bb & (cnt > 0))
        jt, j0 = j[tau[j] > 0], j[tau[j] == 0]
        if j0.size:
            obj = obj + cp.sum(cp.multiply(rw[j0] * cnt[j0], -cp.log(t[j0])))
        if jt.size:
            u = cp.Variable(jt.size, nonneg=True)
            obj = obj + cp.sum(cp.multiply(rw[jt] * cnt[jt], -cp.log(t[jt] + u)) + cp.multiply(rw[jt] * cnt[jt] / tau[jt], u))
        j = np.flatnonzero(on & bb & (cnt > 0))
        if j.size:
            assert np.all(cnt[j] == np.round(cnt[j])), "the reference needs integer counts on beta-binomial rows"
            nk = cnt[j].astype(int)
            rep = np.repeat(np.arange(j.size), nk)
            ks = np.concatenate([np.arange(m) for m in nk]).astype(float)
            sj, wj = s[j], rw[j]
            ext = tau[j] > 0
            arg = t[j]
            if ext.any():
                u = cp.Variable(j.size, nonneg=True)
                arg = arg + cp.multiply(ext.astype(float), u)
                slope = np.array([np.sum(sj[q] / (sj[q] * tau[j][q] + np.arange(nk[q]))) if ext[q] else 0.0
                                  for q in range(j.size)])
                obj = obj + (wj * slope) @ u
            obj = obj + cp.sum(cp.multiply(wj[rep], -cp.log(cp.multiply(sj[rep], arg[rep]) + ks)))
    for i in np.flatnonzero(on & bb):
        const += rw[i] * math.fsum(math.log(s[i] + kk) for kk in range(int(d[i])))
    return f, obj, cons, const


def solve_reference(obj, cons):
    """Clarabel's optimal value (+inf if the problem is infeasible). A failed or inaccurate solve is retried with
    shorter steps and without equilibration (Clarabel stalls on some stored instances: exponential cones of small
    weight next to binomial rows with counts in the thousands); if no try is optimal, the test fails."""
    pr = cp.Problem(cp.Minimize(obj), cons)
    tries = (dict(), dict(max_step_fraction=0.9), dict(max_step_fraction=0.8, equilibrate_enable=False),
             dict(equilibrate_enable=False))
    status = None
    for extra in tries:
        try:
            pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-10, tol_feas=1e-10, **extra)
        except cp.error.SolverError:
            status = "error"
            continue
        status = pr.status
        if status == cp.OPTIMAL:
            return float(pr.value)
        if status == cp.INFEASIBLE:
            return INF
    raise AssertionError(f"Clarabel found no optimal solution of the reference (last status {status})")


def reference(kw, pen, rw, s=None, e=None, tau=None, pins=()):
    f, obj, cons, const = reference_terms(kw, pen, rw, s, e, tau, pins)
    val = solve_reference(obj, cons)
    return val + const, (None if f.value is None else np.asarray(f.value))


def check(r, ref, kw, pen, rw, s=None, e=None, tau=None):
    """The reported loss is the weighted loss at the returned frequencies; the lower bound is at most the optimum and at most the
    loss of fastppm's own feasible point; converged runs are within eps of the optimum."""
    lb, L = r["lower_bound"], r["loss"]
    assert np.isfinite(lb) and np.isfinite(L)
    assert lb <= L + 1e-10 * max(1.0, abs(L)), f"lower bound {lb} above the loss {L} of the solver's own point"
    assert lb <= ref + atol(ref), f"lower bound {lb} above the optimum {ref}"
    own = objective(kw, pen, np.asarray(r["frequencies"]), rw, s, e, tau)
    assert abs(own - L) <= 1e-7 * max(1.0, abs(L))
    if r["converged"]:
        assert L - lb <= EPS * (1 + 1e-9)
        assert L <= ref + EPS + atol(ref), f"converged at {L}, above the optimum {ref}"


def vafs(kw, f):
    _, E = bbt.event_rows(kw)
    return E @ np.asarray(f) / np.asarray(kw["mean_copy_number"])[np.asarray(kw["segment"])]


def weights(n, seed, lo=0.05, ones=0.2):
    """Fractional weights in [lo, 1) with about a fraction `ones` of the rows at exactly 1."""
    g = np.random.default_rng(1000 + seed)
    rw = g.uniform(lo, 1.0, n)
    rw[g.random(n) < ones] = 1.0
    return rw


JSON = [(f"json-{i}",) + bbt.json_kwargs(c) for i, c in enumerate(bbt.CASES) if c["name"].startswith("decifer2")]
SYN = [(f"synthetic-{q}", bbt.synthetic(q, vaf_hi=q % 2 == 1), []) for q in range(4)] + [
    (f"synthetic-pen-{q}", bbt.synthetic(10 + q, vaf_hi=True), [(1, 0.8, 1e4), (2, 0.4, 1e4)]) for q in range(2)]
INSTANCES = JSON + SYN


def snv_weights(name, kw, seed):
    """Weights on the SNV rows; on a stored decifer2 instance its last two rows (BAF and depth) keep weight 1."""
    n = len(kw["variant"])
    rw = weights(n, seed)
    if name.startswith("json"):
        rw[-2:] = 1.0
    return rw


# --- 1. binomial and read-error rows: weights are scaled reads --------------------------------------------------------


def scaled(kw, rw):
    kw = dict(kw)
    kw["variant"] = np.asarray(kw["variant"], float) * rw
    kw["total"] = np.asarray(kw["total"], float) * rw
    return kw


@pytest.mark.parametrize("inst", INSTANCES, ids=lambda x: x[0])
def test_binomial_weights_are_scaled_reads(inst):
    """Objective, frequencies, lower bound and iterations of a weighted binomial or read-error instance equal those of
    the instance with the reads rw v, rw d, bit for bit (also with exact pins, per-row rates and tangent points)."""
    name, kw, pen = inst
    n = len(kw["variant"])
    rw = snv_weights(name, kw, 1)
    g = np.random.default_rng(7)
    er = np.where(g.random(n) < 0.5, 1e-3, 0.0)
    tau = np.where(er > 0, er, np.where(g.random(n) < 0.3, 2e-3, 0.0))
    for extra in (dict(), dict(error_rate=1e-3), dict(error_rate=list(er), error_threshold=list(tau))):
        a = fastppm.regress_copy_number(**kw, node_penalty=pen, eps=EPS, row_weight=rw, **extra)
        b = fastppm.regress_copy_number(**scaled(kw, rw), node_penalty=pen, eps=EPS, **extra)
        for key in KEYS:
            assert a[key] == b[key], key
        assert a["converged"]
        assert a["lower_bound"] <= a["loss"] + 1e-10 * max(1.0, abs(a["loss"]))
        assert abs(objective(kw, pen, np.asarray(a["frequencies"]), rw, None, extra.get("error_rate"),
                             extra.get("error_threshold")) - a["loss"]) <= 1e-7 * max(1.0, abs(a["loss"]))
    # exact pins
    if name.startswith("synthetic"):
        f = np.asarray(fastppm.regress_copy_number(**kw, eps=EPS, row_weight=rw)["frequencies"])
        pins = [(1, float(f[1])), (2, float(f[2]) * 0.9)]
        for extra in (dict(), dict(error_rate=1e-3)):
            a = fastppm.regress_copy_number(**kw, eps=EPS, row_weight=rw, node_penalty=[(x, t, 1.0) for x, t in pins],
                                            exact_pins=True, **extra)
            b = fastppm.regress_copy_number(**scaled(kw, rw), eps=EPS, node_penalty=[(x, t, 1.0) for x, t in pins],
                                            exact_pins=True, **extra)
            for key in KEYS + ("pins_infeasible",):
                assert a[key] == b[key], key


@pytest.mark.parametrize("inst", SYN[:2] + SYN[-1:], ids=lambda x: x[0])
def test_binomial_weights_match_reference(inst):
    name, kw, pen = inst
    rw = snv_weights(name, kw, 2)
    for e in (None, 1e-3):
        r = fastppm.regress_copy_number(**kw, node_penalty=pen, eps=EPS, row_weight=rw, error_rate=e)
        ref, f = reference(kw, pen, rw, e=e)
        assert r["converged"]
        check(r, ref, kw, pen, rw, e=e)
        assert np.allclose(r["frequencies"], f, atol=2e-3)


# --- 2. beta-binomial and read-error rows with fractional weights against Clarabel -------------------------------------


@pytest.mark.parametrize("s", [8.0, 120.0])
@pytest.mark.parametrize("inst", INSTANCES, ids=lambda x: x[0])
def test_beta_binomial_weights_match_reference(inst, s):
    name, kw, pen = inst
    prec = bbt.snv_precision(kw, s) if name.startswith("json") else s
    rw = snv_weights(name, kw, 3)
    r = fastppm.regress_copy_number(**kw, node_penalty=pen, eps=EPS, precision=prec, row_weight=rw)
    ref, f = reference(kw, pen, rw, prec)
    assert r["converged"]
    check(r, ref, kw, pen, rw, prec)
    has = np.asarray(kw["total"]) > 0
    assert np.allclose(vafs(kw, r["frequencies"])[has], vafs(kw, f)[has], atol=2e-3)
    if name.startswith("synthetic"):
        assert np.allclose(r["frequencies"], f, atol=2e-3)
    # the weights matter: the unweighted optimum is a different point
    r1 = fastppm.regress_copy_number(**kw, node_penalty=pen, eps=EPS, precision=prec)
    assert r1["loss"] != r["loss"]


@pytest.mark.parametrize("e", [1e-3, 2e-2])
@pytest.mark.parametrize("inst", JSON[:2] + SYN[:2] + SYN[-1:], ids=lambda x: x[0])
def test_beta_binomial_and_read_error_weights_match_reference(inst, e):
    """Beta-binomial rows with a rate and tangent point, and read-error rows (precision +inf), weighted."""
    name, kw, pen = inst
    rw = snv_weights(name, kw, 4)
    prec = bbt.snv_precision(kw, 40.0) if name.startswith("json") else 40.0
    for p in (prec, None):
        r = fastppm.regress_copy_number(**kw, node_penalty=pen, eps=EPS, precision=p, error_rate=e, row_weight=rw)
        ref, _ = reference(kw, pen, rw, p, e)
        assert r["converged"]
        check(r, ref, kw, pen, rw, p, e)


@pytest.mark.parametrize("seed", range(3))
def test_depth_baf_rows_with_weighted_snv_rows(seed):
    """decifer2's rows under the read-error and beta-binomial losses: weighted SNV rows, BAF and depth rows at weight 1
    with their own rate and tangent point."""
    kw, nD = bbt.depth_baf_like(seed, loh=False)
    er, tau, prec = bbt.row_params(kw, nD, 1e-3, 30.0)
    n = len(kw["variant"])
    rw = np.r_[weights(n - 2, 5 + seed), 1.0, 1.0]
    r = fastppm.regress_copy_number(**kw, eps=EPS, error_rate=list(er), error_threshold=list(tau),
                                    precision=list(prec), row_weight=rw)
    ref, _ = reference(kw, [], rw, prec, er, tau)
    assert r["converged"]
    check(r, ref, kw, [], rw, prec, er, tau)


@pytest.mark.parametrize("wv", [1e-6, 1e-3, 0.3, 50.0])
def test_extreme_weights(wv):
    """Very small and large weights on half the rows (beta-binomial, with and without a tangent point)."""
    kw = bbt.synthetic(60, vaf_hi=True)
    n = len(kw["variant"])
    rw = np.where(np.arange(n) % 2 == 0, wv, 1.0)
    for e in (None, 1e-3):
        r = fastppm.regress_copy_number(**kw, eps=EPS, precision=25.0, error_rate=e, row_weight=rw)
        ref, _ = reference(kw, [], rw, 25.0, e)
        assert r["converged"]
        check(r, ref, kw, [], rw, 25.0, e)


@pytest.mark.parametrize("seed", range(3))
def test_exact_pins_with_weights_match_reference(seed):
    kw = bbt.synthetic(20 + seed)
    n = len(kw["variant"])
    rw = weights(n, 20 + seed)
    for e in (None, 1e-3):
        free = fastppm.regress_copy_number(**kw, eps=EPS, precision=60.0, error_rate=e, row_weight=rw)
        f = np.asarray(free["frequencies"])
        pins = [(1, float(f[1]) * 1.05 if f[1] * 1.05 <= 1 else float(f[1])), (2, float(f[2]) * 0.9)]
        ref, _ = reference(kw, [], rw, 60.0, e, pins=pins)
        if not np.isfinite(ref):
            continue
        r = fastppm.regress_copy_number(**kw, eps=EPS, node_penalty=[(x, t, 1.0) for x, t in pins], exact_pins=True,
                                        precision=60.0, error_rate=e, row_weight=rw)
        assert not r["pins_infeasible"] and r["converged"]
        check(r, ref, kw, [], rw, 60.0, e)


def test_lower_bound_is_valid_along_the_run():
    """Every certificate of an unconverged weighted beta-binomial run is below the optimum and below its own loss."""
    kw = bbt.synthetic(11, vaf_hi=True)
    rw = weights(len(kw["variant"]), 11, lo=1e-3)
    for e in (None, 1e-3):
        ref, _ = reference(kw, [], rw, 15.0, e)
        for it in (10, 20, 40, 80):
            r = fastppm.regress_copy_number(**kw, eps=1e-12, precision=15.0, error_rate=e, row_weight=rw,
                                            max_iterations=it)
            assert r["lower_bound"] <= ref + 1e-7 * max(1.0, abs(ref))
            assert r["lower_bound"] <= r["loss"] + 1e-10 * max(1.0, abs(r["loss"]))
            assert r["loss"] >= ref - 1e-7 * max(1.0, abs(ref))


# --- 3. rows of weight 0 are rows without reads -----------------------------------------------------------------------


def no_reads(kw, zero):
    """kw with the reads of the rows `zero` (a mask) set to 0, 0."""
    out = dict(kw)
    out["variant"] = np.where(zero, 0.0, np.asarray(kw["variant"], float))
    out["total"] = np.where(zero, 0.0, np.asarray(kw["total"], float))
    return out


def same(a, b):
    for key in KEYS + ("pins_infeasible", "converged"):
        assert a[key] == b[key], key
    if not a["pins_infeasible"]:
        assert a["lower_bound"] <= a["loss"] + 1e-10 * max(1.0, abs(a["loss"]))


@pytest.mark.parametrize("inst", SYN, ids=lambda x: x[0])
def test_zero_weight_is_a_row_without_reads(inst):
    """Weight 0 gives the result of the instance with that row's reads set to 0, 0 (and weight 1 there), bit for bit,
    for every loss (beta-binomial rows included); it matches the reference, where the row keeps its domain."""
    name, kw, pen = inst
    n = len(kw["variant"])
    rw = weights(n, 30)
    zero = np.arange(n) % 4 == 1
    rw[zero] = 0.0
    g = np.random.default_rng(3)
    er = np.where(g.random(n) < 0.5, 1e-3, 0.0)
    prec = np.where(g.random(n) < 0.6, 30.0, INF)
    for per in (dict(), dict(error_rate=er), dict(precision=prec), dict(precision=prec, error_rate=er),
                dict(precision=25.0, error_rate=1e-3), dict(precision=25.0)):
        a = fastppm.regress_copy_number(**kw, node_penalty=pen, eps=EPS, row_weight=rw, **per)
        b = fastppm.regress_copy_number(**no_reads(kw, zero), node_penalty=pen, eps=EPS, row_weight=np.where(zero, 1.0, rw),
                                        **per)
        same(a, b)
        assert a["converged"]
    for per in (dict(precision=25.0), dict(error_rate=1e-3)):
        a = fastppm.regress_copy_number(**kw, node_penalty=pen, eps=EPS, row_weight=rw, **per)
        ref, _ = reference(kw, pen, rw, per.get("precision"), per.get("error_rate"))
        check(a, ref, kw, pen, rw, per.get("precision"), per.get("error_rate"))


def out_of_domain_instance():
    """Rows that make the instance unsolvable or the pins infeasible under the binomial loss: row 4 has variant reads
    and multiplicity 0 in every clone (rejected at a positive weight), row 3 has reference reads and its VAF forced
    above 1 by the pins."""
    kw = dict(parent=[-1, 0, 1, 1], states=[[(1, 1), (1, 1), (1, 1), (2, 1)]],
              multiplicity=np.array([[0, 1, 1, 1], [0, 0, 1, 0], [0, 0, 0, 1], [0, 1, 1, 2], [0, 0, 0, 0]]),
              segment=np.zeros(5, int), variant=np.array([49.0, 20.0, 9.0, 60.0, 7.0]),
              total=np.array([50.0, 60.0, 40.0, 61.0, 30.0]),
              state_fractions=[[(1, 1, 0.7), (2, 1, 0.3)]], mean_copy_number=[1.0], segment_weight=[10.0])
    pins = [(1, 0.9), (2, 0.3), (3, 0.4)]  # row 3 has y = f_1 + f_3 = 1.3 > hat c = 1, every other row is in (0, 1)
    return kw, pins


def test_zero_weight_rows_keep_their_domain():
    """A row of weight 0 has no reads: variant reads at multiplicity 0 everywhere are no longer an error. Its domain
    stays: pins that force its VAF above 1 stay infeasible with tangent point 0 (binomial, beta-binomial) and are
    feasible with a positive one, as at any weight."""
    kw, pins = out_of_domain_instance()
    pen = [(x, t, 1e7) for x, t in pins]
    with pytest.raises(ValueError):
        fastppm.regress_copy_number(**kw, eps=EPS, row_weight=[1.0, 0.5, 0.7, 0.0, 0.5])
    rw = np.array([1.0, 0.5, 0.7, 0.0, 0.0])
    zero = rw == 0
    kz = no_reads(kw, zero)
    for per in (dict(), dict(precision=20.0), dict(error_rate=1e-3), dict(precision=20.0, error_rate=1e-3)):
        a = fastppm.regress_copy_number(**kw, eps=EPS, row_weight=rw, **per)
        b = fastppm.regress_copy_number(**kz, eps=EPS, row_weight=np.where(zero, 1.0, rw), **per)
        same(a, b)
        assert a["converged"]
        ref, _ = reference(kw, [], rw, per.get("precision"), per.get("error_rate"))
        check(a, ref, kw, [], rw, per.get("precision"), per.get("error_rate"))
        tangent = "error_rate" in per
        for w3 in (0.4, 0.0):  # the pins: infeasible with tangent point 0 whatever the weight of row 3
            rw3 = rw.copy(); rw3[3] = w3
            r3 = fastppm.regress_copy_number(**kw, eps=EPS, row_weight=rw3, node_penalty=pen, exact_pins=True, **per)
            assert r3["pins_infeasible"] == (not tangent)
            if tangent:
                assert r3["converged"]
                ref, _ = reference(kw, [], rw3, per.get("precision"), per.get("error_rate"), pins=pins)
                check(r3, ref, kw, [], rw3, per.get("precision"), per.get("error_rate"))
        # the penalty path: equal to the instance without the reads, and at the reference (which keeps the domain)
        a = fastppm.regress_copy_number(**kw, eps=EPS, row_weight=rw, node_penalty=pen, **per)
        b = fastppm.regress_copy_number(**kz, eps=EPS, row_weight=np.where(zero, 1.0, rw), node_penalty=pen, **per)
        same(a, b)


def lone_row_instance():
    """Clone 3 differs from its parent 1 only through row 2 (no state change, rows 0 and 1 equal on 1 and 3)."""
    kw = dict(parent=[-1, 0, 1, 1], states=[[(1, 1), (1, 1), (2, 1), (1, 1)]],
              multiplicity=np.array([[0, 1, 1, 1], [0, 0, 1, 0], [0, 0, 0, 1], [0, 1, 2, 1]]),
              segment=np.zeros(4, int), variant=np.array([30.0, 12.0, 9.0, 25.0]), total=np.array([60.0, 50.0, 40.0, 55.0]),
              state_fractions=[[(1, 1, 0.7), (2, 1, 0.3)]], mean_copy_number=[1.3], segment_weight=[10.0])
    return kw


@pytest.mark.parametrize("prec", [None, 20.0])
def test_clone_distinguished_by_a_zero_weight_row_solves(prec):
    """A clone that only a row of weight 0 distinguishes from its parent is valid (the row stays in E), in
    regress_copy_number and in the consensus; the loss is continuous in the weight at 0 (weight 1e-300)."""
    kw = lone_row_instance()
    rw = np.array([0.8, 0.6, 0.0, 0.9])
    r = fastppm.regress_copy_number(**kw, eps=EPS, row_weight=rw, precision=prec)
    assert r["converged"]
    ref, _ = reference(kw, [], rw, prec)
    check(r, ref, kw, [], rw, prec)
    tiny = fastppm.regress_copy_number(**kw, eps=EPS, row_weight=np.where(rw == 0, 1e-300, rw), precision=prec)
    assert tiny["converged"] and abs(tiny["loss"] - r["loss"]) <= 2 * EPS
    inst = dict(kw, row_weight=list(rw)) if prec is None else dict(kw, row_weight=list(rw), precision=prec)
    c = fastppm.regress_copy_number_consensus([inst], [[1, 2]], 1e3, eps_floor=1e-7, eps_abs=1e-9, eps_rel=1e-7,
                                              max_iter=2000)
    _, f = reference(kw, [], rw, prec)
    assert np.allclose(c["z"], f[[1, 2]], atol=2e-3)


def test_scalar_zero_weight():
    """row_weight=0: every SNV row without reads."""
    kw = bbt.synthetic(3)
    n = len(kw["variant"])
    for per in (dict(), dict(precision=30.0), dict(error_rate=1e-3)):
        a = fastppm.regress_copy_number(**kw, eps=EPS, row_weight=0.0, **per)
        b = fastppm.regress_copy_number(**no_reads(kw, np.ones(n, bool)), eps=EPS, **per)
        same(a, b)
        assert a["converged"]


# --- 4. weight 1, batched and consensus -------------------------------------------------------------------------------


def test_weight_one_is_bit_identical():
    for q in range(3):
        kw = bbt.synthetic(30 + q, vaf_hi=True)
        n = len(kw["variant"])
        for extra in (dict(), dict(node_penalty=[(1, 0.5, 1e3)]), dict(node_penalty=[(1, 0.5, 1e3)], exact_pins=True),
                      dict(error_rate=2e-3), dict(precision=30.0), dict(precision=30.0, error_rate=2e-3),
                      dict(precision=30.0, node_penalty=[(1, 0.5, 1e3)], exact_pins=True)):
            a = fastppm.regress_copy_number(**kw, eps=EPS, **extra)
            for rw in (None, 1.0, 1, np.float32(1.0), [1.0] * n, np.ones(n)):
                b = fastppm.regress_copy_number(**kw, eps=EPS, row_weight=rw, **extra)
                for key in KEYS:
                    assert a[key] == b[key]


BASELINE = os.environ.get("FASTPPM_BASELINE")


@pytest.mark.skipif(not BASELINE, reason="FASTPPM_BASELINE (the src directory of a build of fa6550a) not set")
def test_weight_one_matches_the_baseline_build():
    """No row_weight, and weight 1, give the results of the build before this change, bit for bit: the same solves in
    a subprocess with the baseline module (binomial, read-error, beta-binomial, exact pins, a pinned batch)."""
    script = r"""
import json, sys, numpy as np, fastppm
jobs, trees, tg = json.loads(sys.stdin.read())
out = []
for kw, extra in jobs:
    r = fastppm.regress_copy_number(**kw, **extra)
    out.append([list(map(float, r["frequencies"])), r["loss"], r["lower_bound"], r["iterations"]])
trees = [{k: (np.asarray(v) if k in ("parent", "multiplicity", "variant", "total", "mu", "mean_copy_number", "pin_nodes") else v)
          for k, v in t.items()} for t in trees]
for t in trees:
    t["parent"] = t["parent"].astype(np.int32); t["multiplicity"] = t["multiplicity"].astype(np.int32)
    t["pin_nodes"] = t["pin_nodes"].astype(np.int32); t["states"] = [tuple(x) for x in t["states"]]
    t["mu_states"] = [tuple(x) for x in t["mu_states"]]
r = fastppm.regress_copy_number_pinned(trees, np.asarray(tg), eps=1e-4)
out.append([np.asarray(x).tolist() for x in r["frequencies"]])
print(json.dumps(out))
"""
    tolist = lambda d: {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in d.items()}
    jobs = []
    for q in range(8):
        kw = tolist(bbt.synthetic(80 + q, vaf_hi=q % 2 == 1))
        for extra in (dict(eps=EPS), dict(eps=EPS, error_rate=1e-3), dict(eps=EPS, precision=30.0),
                      dict(eps=EPS, precision=30.0, error_rate=1e-3),
                      dict(eps=EPS, node_penalty=[[1, 0.5, 1e3]], exact_pins=True)):
            jobs.append((kw, extra))
    trees = bbt.pinned_trees(3, 35.0)
    tg = [[0.6, 0.5, 0.55], [0.3, 0.2, 0.4]]
    env = dict(os.environ, PYTHONPATH=BASELINE)
    res = subprocess.run([sys.executable, "-c", script], input=json.dumps([jobs, [tolist(t) for t in trees], tg]),
                         capture_output=True, text=True, env=env, check=True)
    base = json.loads(res.stdout)
    for (kw, extra), (f, L, lb, it) in zip(jobs, base):
        n = len(kw["variant"])
        for rw in ({}, dict(row_weight=1.0), dict(row_weight=[1.0] * n)):
            r = fastppm.regress_copy_number(**kw, **extra, **rw)
            assert list(map(float, r["frequencies"])) == f and r["loss"] == L and r["lower_bound"] == lb
            assert r["iterations"] == it
    for rw in (None, 1.0, "rows"):
        tw = [dict(t) for t in trees]
        if rw is not None:
            for t in tw:
                t["row_weight"] = np.ones(len(t["variant"])) if rw == "rows" else rw
        r = fastppm.regress_copy_number_pinned(tw, np.asarray(tg), eps=1e-4)
        for x, y in zip(r["frequencies"], base[-1]):
            assert np.asarray(x).tolist() == y


def weighted_pinned_trees(P=3, prec=None, e=0.0, zero=False):
    trees = bbt.pinned_trees(P, prec, e)
    for q, t in enumerate(trees):
        rw = weights(len(t["variant"]), 40 + q)
        if zero:
            rw[np.arange(len(rw)) % 5 == 2] = 0.0
        t["row_weight"] = rw
    return trees


@pytest.mark.parametrize("zero", [False, True], ids=["positive", "with-zeros"])
@pytest.mark.parametrize("exact", [False, True])
@pytest.mark.parametrize("prec", [None, 35.0, [20.0, INF, 400.0]], ids=["binomial", "one", "per-sample"])
def test_pinned_batch_matches_per_call(prec, exact, zero):
    """regress_copy_number_pinned with per-row weights (one per row, every sample; some 0) is regress_copy_number per
    sample with those weights (a row of weight 0 is dropped there like a row without reads; every node stays used)."""
    P = 3
    tg = np.array([[0.6, 0.5, 0.55], [0.3, 0.2, 0.4]])
    e = 1e-3 if exact else 0.0
    trees = weighted_pinned_trees(P, prec, e, zero)
    r = fastppm.regress_copy_number_pinned(trees, tg, pin_weight=1e7, eps=1e-4, exact_pins=exact,
                                           exact_max_iterations=100000)
    sp = np.broadcast_to(np.asarray(INF if prec is None else prec, float), (P,))
    for i, t in enumerate(trees):
        for p in range(P):
            on = t["row_weight"] > 0
            assert r["kept"][i, p] == len(t["parent"])
            kw = dict(parent=list(t["parent"]), states=[t["states"]], multiplicity=t["multiplicity"][on],
                      segment=np.zeros(int(on.sum()), int), variant=t["variant"][on, p], total=t["total"][on, p],
                      state_fractions=[[(1, 1, 0.55), (2, 1, 0.45)]], mean_copy_number=[1.2], segment_weight=[20.0])
            one = fastppm.regress_copy_number(**kw, eps=1e-4, node_penalty=[(1, tg[0, p], 1e7), (2, tg[1, p], 1e7)],
                                              exact_pins=exact, error_rate=e, precision=float(sp[p]),
                                              row_weight=t["row_weight"][on])
            assert np.array_equal(np.asarray(one["frequencies"]), r["frequencies"][i][:, p])
            if exact:
                assert r["fallback"][i, p] == 0
    # the weights matter
    r0 = fastppm.regress_copy_number_pinned(bbt.pinned_trees(P, prec, e), tg, pin_weight=1e7, eps=1e-4,
                                            exact_pins=exact, exact_max_iterations=100000)
    assert not all(np.array_equal(x, y) for x, y in zip(r["frequencies"], r0["frequencies"]))


@pytest.mark.parametrize("prec", [None, 35.0, [20.0, INF, 400.0]], ids=["binomial", "one", "per-sample"])
def test_pinned_zero_weight_is_a_row_without_reads(prec):
    """A row of weight 0 in a pinned tree is the row with the reads 0, 0 (dropped like a row with total 0, also from
    the nodes it alone would keep): the batch equals the batch with those rows' reads set to 0, bit for bit."""
    P = 3
    tg = np.array([[0.6, 0.5, 0.55], [0.3, 0.2, 0.4]])
    def with_lone_row(trees, rw_lone):
        """Tree 0 gets a leaf below its last node (same state, the same multiplicities as its parent on every row)
        and a row that alone distinguishes it, of weight rw_lone: at weight 0 the leaf is contracted, as with reads 0."""
        t0 = trees[0]
        k = len(t0["parent"])
        t0["parent"] = np.r_[t0["parent"], k - 1].astype(np.int32)
        t0["states"] = list(t0["states"]) + [t0["states"][k - 1]]
        m = np.hstack([t0["multiplicity"], t0["multiplicity"][:, k - 1:k]])
        lone = np.zeros((1, k + 1), np.int32); lone[0, k] = 1
        for key, row in (("multiplicity", lone), ("variant", np.full((1, P), 5.0)), ("total", np.full((1, P), 20.0))):
            t0[key] = np.ascontiguousarray(np.vstack([m if key == "multiplicity" else t0[key], row]).astype(t0[key].dtype))
        t0["row_weight"] = np.r_[t0["row_weight"], rw_lone]
        return trees

    trees = with_lone_row(weighted_pinned_trees(P, prec, zero=True), 0.0)
    kept1 = fastppm.regress_copy_number_pinned(with_lone_row(weighted_pinned_trees(P, prec, zero=True), 1.0), tg,
                                               eps=1e-4)["kept"]
    assert np.all(kept1[0] == len(trees[0]["parent"]))  # at weight 1 the leaf is kept
    noreads = []
    for t in trees:
        u = dict(t)
        zero = t["row_weight"] == 0
        u["variant"] = np.ascontiguousarray(np.where(zero[:, None], 0.0, t["variant"]))
        u["total"] = np.ascontiguousarray(np.where(zero[:, None], 0.0, t["total"]))
        noreads.append(u)
    for exact in (False, True):
        e = 1e-3 if exact else 0.0
        for t in trees + noreads:
            t["error_rate"] = e
        a = fastppm.regress_copy_number_pinned(trees, tg, eps=1e-4, exact_pins=exact)
        b = fastppm.regress_copy_number_pinned(noreads, tg, eps=1e-4, exact_pins=exact)
        for key in ("loss", "iterations", "converged", "kept", "fallback"):
            assert np.array_equal(a[key], b[key]), key
        assert np.all(a["kept"][0] == len(trees[0]["parent"]) - 1)  # the leaf is contracted
        for x, y in zip(a["frequencies"], b["frequencies"]):
            assert np.array_equal(x, y)
        for x, y in zip(a["usages"], b["usages"]):
            assert np.array_equal(x, y)


def test_pinned_validation():
    tg = np.array([[0.6, 0.5, 0.55], [0.3, 0.2, 0.4]])
    for bad in ([1.0, 2.0], -1.0, INF, float("nan")):
        trees = bbt.pinned_trees(3)
        trees[0]["row_weight"] = bad
        with pytest.raises(ValueError):
            fastppm.regress_copy_number_pinned(trees, tg, eps=1e-4)


@pytest.mark.parametrize("prec", [None, 12.0])
def test_consensus_carries_the_weights(prec):
    """A one-segment consensus with per-row weights (one 0) converges to the weighted optimum; weight 1 is the
    unweighted consensus bit for bit."""
    kw = bbt.synthetic(50, vaf_hi=True)
    n = len(kw["variant"])
    rw = weights(n, 50)
    rw[3] = 0.0
    base = dict(kw) if prec is None else dict(kw, precision=prec)
    opts = dict(eps_floor=1e-7, eps_abs=1e-9, eps_rel=1e-7, max_iter=2000)
    r = fastppm.regress_copy_number_consensus([dict(base, row_weight=list(rw))], [[3, 4]], 1e3, **opts)
    _, f = reference(kw, [], rw, prec)
    assert np.allclose(r["z"], f[[3, 4]], atol=2e-3)
    r0 = fastppm.regress_copy_number_consensus([base], [[3, 4]], 1e3, **opts)
    assert not np.allclose(r0["z"], r["z"], atol=1e-3)
    r1 = fastppm.regress_copy_number_consensus([dict(base, row_weight=1.0)], [[3, 4]], 1e3, **opts)
    assert np.array_equal(r1["z"], r0["z"])


@pytest.mark.parametrize("prec", [None, 15.0])
def test_two_segment_consensus_with_weights(prec):
    """Two segments with their own trees and per-row weights (some 0) share clusters 1 and 2 (nodes 3, 4 of each
    tree): the consensus converges to the joint optimum of the two weighted losses with f^1 = f^2 on the clusters."""
    kws = [bbt.synthetic(52, vaf_hi=True), bbt.synthetic(53)]
    rws = []
    for q, kw in enumerate(kws):
        rw = weights(len(kw["variant"]), 52 + q)
        rw[np.arange(len(rw)) % 6 == 4] = 0.0
        rws.append(rw)
    nodes = [3, 4]
    insts = [dict(kw, row_weight=list(rw), **({} if prec is None else dict(precision=prec))) for kw, rw in zip(kws, rws)]
    r = fastppm.regress_copy_number_consensus(insts, [nodes, nodes], 1e3, eps_floor=1e-7, eps_abs=1e-9, eps_rel=1e-7,
                                              max_iter=5000)
    terms = [reference_terms(kw, [], rw, prec) for kw, rw in zip(kws, rws)]
    (f1, o1, c1, k1), (f2, o2, c2, k2) = terms
    joint = c1 + c2 + [f1[x] == f2[x] for x in nodes]
    ref = solve_reference(o1 + o2, joint) + k1 + k2
    assert np.allclose(r["z"], np.asarray(f1.value)[nodes], atol=2e-3)
    # the sum of the segments' weighted losses at their own frequencies is the joint optimum (the copies of the
    # clusters agree to the primal tolerance, so the sum is at most slightly below it)
    total = sum(objective(kw, [], np.asarray(r["frequencies"][s_]), rw, prec) for s_, (kw, rw) in enumerate(zip(kws, rws)))
    assert abs(total - ref) <= CONSENSUS_RTOL * max(1.0, abs(ref)), (total, ref)
    unweighted = fastppm.regress_copy_number_consensus(
        [dict(kw, **({} if prec is None else dict(precision=prec))) for kw in kws], [nodes, nodes], 1e3,
        eps_floor=1e-7, eps_abs=1e-9, eps_rel=1e-7, max_iter=5000)
    assert not np.allclose(unweighted["z"], r["z"], atol=1e-3)


@pytest.mark.parametrize("e", [None, 1e-3])
def test_warm_start_at_the_optimum(e):
    """initial_usages at the optimum of weighted beta-binomial rows (some of weight 0): the multipliers start at the
    gradient of the weighted loss there, so the run stops at once (check_every=1) at the optimum."""
    kw = bbt.synthetic(12, vaf_hi=True)
    n = len(kw["variant"])
    rw = weights(n, 12, lo=0.02)
    rw[np.arange(n) % 7 == 3] = 0.0
    opt = fastppm.regress_copy_number(**kw, eps=1e-10, precision=25.0, error_rate=e, row_weight=rw)
    assert opt["converged"]
    cold = fastppm.regress_copy_number(**kw, eps=EPS, precision=25.0, error_rate=e, row_weight=rw, check_every=1)
    warm = fastppm.regress_copy_number(**kw, eps=EPS, precision=25.0, error_rate=e, row_weight=rw, check_every=1,
                                       initial_usages=list(opt["usages"]))
    assert warm["converged"] and warm["iterations"] <= WARM_ITERATIONS < cold["iterations"]
    assert abs(warm["loss"] - opt["loss"]) <= EPS
    ref, _ = reference(kw, [], rw, 25.0, e)
    check(warm, ref, kw, [], rw, 25.0, e)


def test_validation():
    kw = bbt.synthetic(71)
    n = len(kw["variant"])
    for bad in ([1.0] * (n - 1), -0.5, INF, float("nan"), [1.0] * (n - 1) + [-1e-300]):
        with pytest.raises(ValueError):
            fastppm.regress_copy_number(**kw, eps=EPS, row_weight=bad)
    with pytest.raises(ValueError):
        fastppm.regress_copy_number_consensus([dict(kw, row_weight=-1.0)], [[1, 2]], 1e3)
