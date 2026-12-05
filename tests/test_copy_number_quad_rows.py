"""Squared-loss rows on arbitrary rows of E in fastppm-CN (`quad_rows`): a row (m, t, w) adds w (y - t)^2 to the loss,
y = sum_v m(v) u_v (m in the convention of the SNV multiplicities, so its row of E is m(v) - m(parent(v))).

Run from the repository root with the python module of a build on the path:

    PYTHONPATH=build/src python -m pytest -q tests

Checked against cvxpy/Clarabel references (those of test_copy_number_row_weight.py plus the squared terms) with quad
rows next to binomial, read-error and beta-binomial SNV rows, with exact pins, in the pinned batch (against
regress_copy_number per sample, also where a node is contracted) and in the consensus. A quad row with m = 1 on the
subtree of v is node_penalty's row f_v, bit for bit; without quad rows every result is that of the build before this
change (against the build in FASTPPM_BASELINE when set). decifer2's Gaussian depth row (m = a + b, t = D_hat,
w = 1 / (2 Var(D_hat))) is the case that motivates the row type.
"""
import json
import os
import subprocess
import sys

import numpy as np
import pytest

fastppm = pytest.importorskip("fastppm")
cp = pytest.importorskip("cvxpy")

import test_copy_number_beta_binomial as bbt  # noqa: E402  (instances, rows of E)
import test_copy_number_row_weight as rwt  # noqa: E402  (the reference of the SNV rows with weights)

EPS = 1e-5
INF = float("inf")
KEYS = ("frequencies", "loss", "lower_bound", "iterations")


def quad_row(kw, m):
    """The row of E of per-node values m: m(v) - m(parent(v))."""
    par = np.asarray(kw["parent"]); m = np.asarray(m, float)
    row = m.copy()
    row[1:] -= m[par[1:]]
    return row


def quad_terms(kw, quad, f):
    return sum(w * (quad_row(kw, m) @ f - t) ** 2 for m, t, w in quad)


def objective(kw, pen, quad, f, rw=None, s=None, e=None, tau=None):
    return rwt.objective(kw, pen, np.asarray(f), rw, s, e, tau) + float(quad_terms(kw, quad, np.asarray(f)))


def reference_terms(kw, pen, quad, rw=None, s=None, e=None, tau=None, pins=()):
    f, obj, cons, const = rwt.reference_terms(kw, pen, rw, s, e, tau, pins)
    for m, t, w in quad:
        obj = obj + w * cp.square(quad_row(kw, m) @ f - t)
    return f, obj, cons, const


def reference(kw, pen, quad, rw=None, s=None, e=None, tau=None, pins=()):
    f, obj, cons, const = reference_terms(kw, pen, quad, rw, s, e, tau, pins)
    val = rwt.solve_reference(obj, cons)
    return val + const, (None if f.value is None else np.asarray(f.value))


def check(r, ref, kw, pen, quad, rw=None, s=None, e=None, tau=None):
    lb, L = r["lower_bound"], r["loss"]
    assert np.isfinite(lb) and np.isfinite(L)
    assert lb <= L + 1e-10 * max(1.0, abs(L))
    assert lb <= ref + rwt.atol(ref), f"lower bound {lb} above the optimum {ref}"
    own = objective(kw, pen, quad, r["frequencies"], rw, s, e, tau)
    assert abs(own - L) <= 1e-7 * max(1.0, abs(L)), (own, L)
    if r["converged"]:
        assert L - lb <= EPS * (1 + 1e-9)
        assert L <= ref + EPS + rwt.atol(ref), f"converged at {L}, above the optimum {ref}"


def subtree(par, v):
    k = len(par)
    m = np.zeros(k)
    for x in range(k):
        y = x
        while y != -1:
            if y == v:
                m[x] = 1.0
            y = par[y]
    return m


def copy_numbers(kw, s=0):
    return np.array([a + b for a, b in kw["states"][s]], float)


def synthetic_quad(kw, seed, weight=50.0):
    """Two quad rows on a synthetic instance: total copy number a + b (target off its range by a little) and real
    values with a nonzero root value (a constant offset of y)."""
    g = np.random.default_rng(seed)
    k = len(kw["parent"])
    c = copy_numbers(kw)
    m2 = g.uniform(-0.5, 2.0, k)
    return [(c, float(c.mean() + 0.1), weight), (m2, float(np.median(m2)), weight / 7.0)]


def gaussian_depth(seed, loh=False, sd=0.05):
    """decifer2's depth/BAF segment with the Gaussian depth row: SNV rows, the BAF row (multiplicity b_v), and the quad
    row m = a_v + b_v, t = D_hat, w = 1 / (2 (sd D_hat)^2); one segment, no state fractions, integer reads."""
    kw, _ = bbt.depth_baf_like(seed, loh=loh)
    st = kw["states"][0]
    dh = kw["mean_copy_number"][1] / 2
    n = len(kw["variant"]) - 1  # without the depth row of the twin segment
    kw = dict(parent=kw["parent"], states=[st], multiplicity=kw["multiplicity"][:n], segment=np.zeros(n, int),
              variant=kw["variant"][:n], total=kw["total"][:n], state_fractions=[[]],
              mean_copy_number=[kw["mean_copy_number"][0]], segment_weight=[1e-12])
    quad = [(np.array([a + b for a, b in st], float), dh, 1.0 / (2 * (sd * dh) ** 2))]
    return kw, quad


# --- node_penalty as a special case, weight 0, bit-identity -------------------------------------------------------------


@pytest.mark.parametrize("q", range(3))
def test_node_penalty_is_a_quad_row(q):
    """node_penalty (v, t, w) and the quad row (1 on the subtree of v, t, w) are the same row of E: bit for bit."""
    kw = bbt.synthetic(10 + q, vaf_hi=True)
    pen = [(1, 0.8, 1e4), (2, 0.4, 1e4)]
    quad = [(subtree(kw["parent"], v), t, w) for v, t, w in pen]
    for extra in (dict(), dict(error_rate=1e-3), dict(precision=30.0)):
        a = fastppm.regress_copy_number(**kw, eps=EPS, node_penalty=pen, **extra)
        b = fastppm.regress_copy_number(**kw, eps=EPS, quad_rows=quad, **extra)
        for key in KEYS:
            assert a[key] == b[key], key


def test_no_rows_and_weight_zero_are_bit_identical():
    """quad_rows None, [] and rows of weight 0 give the results without quad rows, bit for bit (also with exact pins and
    in the consensus)."""
    kw = bbt.synthetic(31, vaf_hi=True)
    zero = [(q[0], q[1], 0.0) for q in synthetic_quad(kw, 31)]
    for extra in (dict(), dict(error_rate=2e-3, precision=30.0), dict(node_penalty=[(1, 0.5, 1e3)], exact_pins=True)):
        a = fastppm.regress_copy_number(**kw, eps=EPS, **extra)
        for qr in (None, [], zero):
            b = fastppm.regress_copy_number(**kw, eps=EPS, quad_rows=qr, **extra)
            for key in KEYS:
                assert a[key] == b[key], key
    opts = dict(eps_floor=1e-7, eps_abs=1e-9, eps_rel=1e-7, max_iter=300)
    c0 = fastppm.regress_copy_number_consensus([dict(kw)], [[3, 4]], 1e3, **opts)
    c1 = fastppm.regress_copy_number_consensus([dict(kw, quad_rows=zero)], [[3, 4]], 1e3, **opts)
    assert np.array_equal(c0["z"], c1["z"]) and c0["inner_iterations"] == c1["inner_iterations"]


BASELINE = os.environ.get("FASTPPM_BASELINE")


@pytest.mark.skipif(not BASELINE, reason="FASTPPM_BASELINE (the src directory of a build of a725ea1) not set")
def test_without_quad_rows_matches_the_baseline_build():
    """Without quad rows every path gives the results of the build before this change, bit for bit: the same solves in a
    subprocess with the baseline module (binomial, read-error, beta-binomial, row weights, node_penalty, exact pins,
    a pinned batch, a consensus)."""
    script = r"""
import json, sys, numpy as np, fastppm
jobs, trees, tg, cons = json.loads(sys.stdin.read())
out = []
for kw, extra in jobs:
    r = fastppm.regress_copy_number(**kw, **extra)
    out.append([list(map(float, r["frequencies"])), r["loss"], r["lower_bound"], r["iterations"]])
def fix(t):
    t = {k: (np.asarray(v) if k in ("parent", "multiplicity", "variant", "total", "mu", "mean_copy_number", "pin_nodes") else v)
         for k, v in t.items()}
    t["parent"] = t["parent"].astype(np.int32); t["multiplicity"] = t["multiplicity"].astype(np.int32)
    t["pin_nodes"] = t["pin_nodes"].astype(np.int32); t["states"] = [tuple(x) for x in t["states"]]
    t["mu_states"] = [tuple(x) for x in t["mu_states"]]
    return t
for exact in (False, True):
    r = fastppm.regress_copy_number_pinned([fix(t) for t in trees], np.asarray(tg), eps=1e-4, exact_pins=exact)
    out.append([np.asarray(x).tolist() for x in r["frequencies"]])
insts, nodes = cons
for i in insts:
    i["states"] = [[tuple(x) for x in s] for s in i["states"]]
    i["state_fractions"] = [[tuple(x) for x in s] for s in i["state_fractions"]]
r = fastppm.regress_copy_number_consensus(insts, nodes, 1e3, eps_floor=1e-7, eps_abs=1e-9, eps_rel=1e-7, max_iter=300)
out.append([list(map(float, r["z"])), r["inner_iterations"]])
print(json.dumps(out))
"""
    tolist = lambda d: {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in d.items()}  # noqa: E731
    jobs = []
    for q in range(6):
        kw = tolist(bbt.synthetic(80 + q, vaf_hi=q % 2 == 1))
        n = len(kw["variant"])
        for extra in (dict(eps=EPS), dict(eps=EPS, error_rate=1e-3), dict(eps=EPS, precision=30.0, error_rate=1e-3),
                      dict(eps=EPS, row_weight=list(rwt.weights(n, q))),
                      dict(eps=EPS, node_penalty=[[1, 0.5, 1e3]]),
                      dict(eps=EPS, node_penalty=[[1, 0.5, 1e3]], exact_pins=True, precision=30.0)):
            jobs.append((kw, extra))
    for seed in range(2):  # decifer2's stored depth/BAF form (twin segment), as decifer2 built it before
        kw, nD = bbt.depth_baf_like(seed, loh=False)
        er, tau, prec = bbt.row_params(kw, nD, 1e-3, 30.0)
        jobs.append((tolist(kw), dict(eps=EPS, error_rate=list(er), error_threshold=list(tau), precision=list(prec))))
    trees = bbt.pinned_trees(3, 35.0, 1e-3)
    tg = [[0.6, 0.5, 0.55], [0.3, 0.2, 0.4]]
    kws = [tolist(bbt.synthetic(52, vaf_hi=True)), tolist(bbt.synthetic(53))]
    cons = (kws, [[3, 4], [3, 4]])
    env = dict(os.environ, PYTHONPATH=BASELINE)
    res = subprocess.run([sys.executable, "-c", script],
                         input=json.dumps([jobs, [tolist(t) for t in trees], tg, cons]),
                         capture_output=True, text=True, env=env, check=True)
    base = json.loads(res.stdout)
    for (kw, extra), (f, L, lb, it) in zip(jobs, base):
        for qr in ({}, dict(quad_rows=[]), dict(quad_rows=None)):
            r = fastppm.regress_copy_number(**kw, **extra, **qr)
            assert list(map(float, r["frequencies"])) == f and r["loss"] == L and r["lower_bound"] == lb
            assert r["iterations"] == it
    for j, exact in enumerate((False, True)):
        r = fastppm.regress_copy_number_pinned(trees, np.asarray(tg), eps=1e-4, exact_pins=exact)
        for x, y in zip(r["frequencies"], base[len(jobs) + j]):
            assert np.asarray(x).tolist() == y
    insts = [bbt.synthetic(52, vaf_hi=True), bbt.synthetic(53)]
    r = fastppm.regress_copy_number_consensus(insts, cons[1], 1e3, eps_floor=1e-7, eps_abs=1e-9, eps_rel=1e-7,
                                              max_iter=300)
    assert list(map(float, r["z"])) == base[-1][0] and r["inner_iterations"] == base[-1][1]


# --- against Clarabel -------------------------------------------------------------------------------------------------


@pytest.mark.parametrize("loss", ["binomial", "read-error", "beta-binomial", "weighted"])
@pytest.mark.parametrize("q", range(3))
def test_matches_reference(q, loss):
    """Quad rows next to binomial, read-error, beta-binomial and weighted SNV rows (and node_penalty rows)."""
    kw = bbt.synthetic(20 + q, vaf_hi=q % 2 == 1)
    n = len(kw["variant"])
    quad = synthetic_quad(kw, q)
    pen = [(2, 0.3, 1e3)] if q == 2 else []
    s = 40.0 if loss in ("beta-binomial", "weighted") else None
    e = 1e-3 if loss in ("read-error", "weighted") else None
    rw = rwt.weights(n, q) if loss == "weighted" else None
    r = fastppm.regress_copy_number(**kw, eps=EPS, node_penalty=pen, quad_rows=quad, precision=s, error_rate=e,
                                    row_weight=rw)
    ref, f = reference(kw, pen, quad, rw, s, e)
    assert r["converged"]
    check(r, ref, kw, pen, quad, rw, s, e)
    assert np.allclose(r["frequencies"], f, atol=2e-3)
    r0 = fastppm.regress_copy_number(**kw, eps=EPS, node_penalty=pen, precision=s, error_rate=e, row_weight=rw)
    assert abs(r0["loss"] - r["loss"]) > 1e-3  # the rows matter


@pytest.mark.parametrize("e", [0.0, 1e-3])
@pytest.mark.parametrize("seed", range(3))
def test_gaussian_depth_row(seed, e):
    """decifer2's segment with the Gaussian depth row: beta-binomial SNV rows, the BAF row (binomial or read-error),
    the quad row a + b at D_hat with weight 1 / (2 Var(D_hat)); one segment (no twin)."""
    kw, quad = gaussian_depth(seed)
    n = len(kw["variant"])
    prec = np.r_[np.full(n - 1, 30.0), INF]
    er = np.full(n, e)
    r = fastppm.regress_copy_number(**kw, eps=EPS, quad_rows=quad, precision=list(prec), error_rate=list(er))
    ref, _ = reference(kw, [], quad, None, prec, er)
    assert r["converged"]
    check(r, ref, kw, [], quad, None, prec, er)


def test_lower_bound_is_valid_along_the_run():
    kw = bbt.synthetic(11, vaf_hi=True)
    quad = synthetic_quad(kw, 11, weight=500.0)
    ref, _ = reference(kw, [], quad, None, 15.0, 1e-3)
    for it in (10, 20, 40, 80):
        r = fastppm.regress_copy_number(**kw, eps=1e-12, max_iterations=it, quad_rows=quad, precision=15.0,
                                        error_rate=1e-3)
        assert r["lower_bound"] <= ref + rwt.atol(ref)
        assert r["loss"] >= ref - rwt.atol(ref)


@pytest.mark.parametrize("scalar", [False, True], ids=["kappa", "rho"])
def test_penalty_modes(scalar):
    """The automatic kappa (curvature 2 w of a quad row) and the scalar penalty both converge to the optimum."""
    kw = bbt.synthetic(13)
    quad = synthetic_quad(kw, 13, weight=5e3)
    extra = dict(kappa=0.0, rho=50.0) if scalar else {}
    r = fastppm.regress_copy_number(**kw, eps=EPS, quad_rows=quad, **extra)
    ref, _ = reference(kw, [], quad)
    assert r["converged"]
    check(r, ref, kw, [], quad)


def test_warm_start_at_the_optimum():
    kw = bbt.synthetic(12, vaf_hi=True)
    quad = synthetic_quad(kw, 12)
    opt = fastppm.regress_copy_number(**kw, eps=1e-10, quad_rows=quad, precision=25.0, error_rate=1e-3)
    assert opt["converged"]
    cold = fastppm.regress_copy_number(**kw, eps=EPS, quad_rows=quad, precision=25.0, error_rate=1e-3, check_every=1)
    warm = fastppm.regress_copy_number(**kw, eps=EPS, quad_rows=quad, precision=25.0, error_rate=1e-3, check_every=1,
                                       initial_usages=list(opt["usages"]))
    # measured: 7 against 24 cold (2 with only the row a + b; rows with mixed signs in E take a few more)
    assert warm["converged"] and 3 * warm["iterations"] <= cold["iterations"]
    assert abs(warm["loss"] - opt["loss"]) <= EPS


# --- exact pins ---------------------------------------------------------------------------------------------------------


@pytest.mark.parametrize("seed", range(3))
def test_exact_pins_match_reference(seed):
    kw = bbt.synthetic(20 + seed)
    quad = synthetic_quad(kw, seed)
    free = fastppm.regress_copy_number(**kw, eps=EPS, quad_rows=quad, precision=60.0, error_rate=1e-3)
    f = np.asarray(free["frequencies"])
    pins = [(1, float(f[1])), (2, float(f[2]) * 0.9)]
    ref, _ = reference(kw, [], quad, None, 60.0, 1e-3, pins=pins)
    r = fastppm.regress_copy_number(**kw, eps=EPS, node_penalty=[(x, t, 1.0) for x, t in pins], exact_pins=True,
                                    quad_rows=quad, precision=60.0, error_rate=1e-3)
    assert not r["pins_infeasible"] and r["converged"]
    assert all(abs(r["frequencies"][x] - t) <= 1e-12 for x, t in pins)
    check(r, ref, kw, [], quad, None, 60.0, 1e-3)


@pytest.mark.parametrize("pins", [[(1, 1.0), (2, 0.4)], [(1, 0.0)], [(1, 0.5), (2, 0.5)]])
def test_exact_pins_never_infeasible_from_a_quad_row(pins):
    """Pins that put the depth far from D_hat (LOH segment, c and D_hat just below 1): the Gaussian depth row is finite
    there, so with the BAF row under the read-error model the pins are feasible and the solve is optimal; the stand-in
    binomial depth row without a tangent point made them infeasible."""
    kw, quad = gaussian_depth(7, loh=True)
    n = len(kw["variant"])
    er = np.full(n, 1e-3)
    prec = np.r_[np.full(n - 1, 30.0), INF]
    pen = [(x, t, 1.0) for x, t in pins]
    r = fastppm.regress_copy_number(**kw, eps=EPS, node_penalty=pen, exact_pins=True, quad_rows=quad,
                                    error_rate=list(er), precision=list(prec))
    assert not r["pins_infeasible"] and r["converged"]
    assert all(abs(r["frequencies"][x] - t) <= 1e-12 for x, t in pins)
    ref, _ = reference(kw, [], quad, None, prec, er, pins=pins)
    check(r, ref, kw, [], quad, None, prec, er)
    # a quad row whose nodes are all pinned (constant y): still a row, its loss counted
    whole = [(subtree(kw["parent"], 1), 0.3, 100.0)]
    r2 = fastppm.regress_copy_number(**kw, eps=EPS, node_penalty=pen, exact_pins=True, quad_rows=quad + whole,
                                     error_rate=list(er), precision=list(prec))
    if any(x == 1 for x, _ in pins):
        assert r2["converged"]
        assert abs(r2["loss"] - r["loss"] - 100.0 * (dict(pins)[1] - 0.3) ** 2) <= 1e-6 * max(1.0, r2["loss"])


# --- the pinned batch -----------------------------------------------------------------------------------------------------


def quad_pinned_trees(P, prec=35.0, e=1e-3, extra_leaf=False):
    """bbt.pinned_trees with two quad rows per tree: a + b (targets per sample, one weight 0 in sample 1) and real values.
    `extra_leaf`: a new leaf below node 1 with node 1's state and multiplicities (no SNV row uses it), and a third quad
    row that tells it from node 1 in sample 0 only (weight 0 elsewhere)."""
    trees = bbt.pinned_trees(P, prec, e)
    for q, t in enumerate(trees):
        g = np.random.default_rng(60 + q)
        if extra_leaf:
            t["parent"] = np.r_[t["parent"], 1].astype(np.int32)
            t["states"] = list(t["states"]) + [t["states"][1]]
            t["multiplicity"] = np.hstack([t["multiplicity"], t["multiplicity"][:, 1:2]]).astype(np.int32)
        k = len(t["parent"])
        c = np.array([a + b for a, b in t["states"]], float)
        m = [c, g.uniform(-0.5, 2.0, k)]
        tgt = [c.mean() + g.uniform(-0.2, 0.2, P), g.uniform(0.2, 1.0, P)]
        w = [np.full(P, 80.0), np.full(P, 15.0)]
        w[0][1 % P] = 0.0
        if extra_leaf:
            m3 = m[1].copy()
            m3[k - 1] = m3[1] + 1.0
            m[1][k - 1] = m[1][1]  # the second row does not tell the leaf from node 1
            m.append(m3)
            tgt.append(np.full(P, 0.7))
            w.append(np.r_[30.0, np.zeros(P - 1)])
        t["quad_multiplicity"] = np.array(m)
        t["quad_target"] = np.array(tgt)
        t["quad_weight"] = np.array(w)
    return trees


def contracted(t, p, kept_rows):
    """The per-sample instance of a pinned tree as Pinned.cpp builds it: used nodes, the contracted parent vector."""
    par = np.asarray(t["parent"]); k = len(par)
    used = np.zeros(k, bool)
    used[0] = True
    mats = [t["multiplicity"][r] for r in range(len(t["variant"])) if t["total"][r, p] > 0]
    mats += [t["quad_multiplicity"][j] for j in kept_rows]
    for m in mats:
        used[0] |= m[0] != 0
        used[1:] |= m[1:] != m[par[1:]]
    for x in range(1, k):
        used[x] |= tuple(t["states"][x]) != tuple(t["states"][par[x]])
    used[np.asarray(t["pin_nodes"])] = True
    kept = np.flatnonzero(used)
    pos = {x: j for j, x in enumerate(kept)}
    cpar = [-1]
    for x in kept[1:]:
        y = par[x]
        while not used[y]:
            y = par[y]
        cpar.append(pos[y])
    return kept, cpar, pos


@pytest.mark.parametrize("extra_leaf", [False, True], ids=["all-used", "contracted-leaf"])
@pytest.mark.parametrize("exact", [False, True])
def test_pinned_batch_matches_per_call(exact, extra_leaf):
    """regress_copy_number_pinned with quad rows (per-sample targets and weights, a weight 0) is regress_copy_number per
    sample on the instance it builds, bit for bit; a quad row marks the nodes it tells from their parents as used (the
    leaf only in sample 0), and a contracted node gets the sum of its children's frequencies."""
    P = 3
    tg = np.array([[0.6, 0.5, 0.55], [0.3, 0.2, 0.4]])
    e = 1e-3
    trees = quad_pinned_trees(P, 35.0, e, extra_leaf)
    r = fastppm.regress_copy_number_pinned(trees, tg, pin_weight=1e7, eps=1e-4, exact_pins=exact,
                                           exact_max_iterations=100000)
    for i, t in enumerate(trees):
        k = len(t["parent"])
        for p in range(P):
            qk = [j for j in range(len(t["quad_weight"])) if t["quad_weight"][j, p] > 0]
            kept, cpar, pos = contracted(t, p, qk)
            assert r["kept"][i, p] == len(kept)
            if extra_leaf:
                assert (k - 1 in kept) == (p == 0)
            kw = dict(parent=cpar, states=[[t["states"][x] for x in kept]], multiplicity=t["multiplicity"][:, kept],
                      segment=np.zeros(len(t["variant"]), int), variant=t["variant"][:, p], total=t["total"][:, p],
                      state_fractions=[[(1, 1, 0.55), (2, 1, 0.45)]], mean_copy_number=[1.2], segment_weight=[20.0])
            quad = [(t["quad_multiplicity"][j][kept], float(t["quad_target"][j, p]), float(t["quad_weight"][j, p]))
                    for j in qk]
            one = fastppm.regress_copy_number(**kw, eps=1e-4, quad_rows=quad, exact_pins=exact, error_rate=e,
                                              precision=35.0,
                                              node_penalty=[(pos[1], tg[0, p], 1e7), (pos[2], tg[1, p], 1e7)])
            F = r["frequencies"][i][:, p]
            assert np.array_equal(np.asarray(one["frequencies"]), F[kept])
            if exact:
                assert r["fallback"][i, p] == 0
            if extra_leaf and p > 0:
                assert F[k - 1] == 0.0  # contracted leaf: no children
    # the rows matter
    plain = bbt.pinned_trees(P, 35.0, e)
    if not extra_leaf:
        r0 = fastppm.regress_copy_number_pinned(plain, tg, pin_weight=1e7, eps=1e-4, exact_pins=exact,
                                                exact_max_iterations=100000)
        assert not all(np.array_equal(x, y) for x, y in zip(r["frequencies"], r0["frequencies"]))


def test_pinned_validation():
    P = 3
    tg = np.array([[0.6, 0.5, 0.55], [0.3, 0.2, 0.4]])
    for key, bad in (("quad_weight", lambda w: -w), ("quad_target", lambda x: x * np.nan),
                     ("quad_target", lambda x: x[:, :2]), ("quad_multiplicity", lambda m: m[:, :-1])):
        trees = quad_pinned_trees(P)
        trees[0][key] = bad(trees[0][key])
        with pytest.raises(ValueError):
            fastppm.regress_copy_number_pinned(trees, tg, eps=1e-4)


# --- the consensus ----------------------------------------------------------------------------------------------------------


def test_two_segment_consensus_with_quad_rows():
    """Two segments with quad rows share clusters 1 and 2 (nodes 3, 4): the consensus converges to the joint optimum."""
    kws = [bbt.synthetic(52, vaf_hi=True), bbt.synthetic(53)]
    quads = [synthetic_quad(kw, 52 + q, weight=200.0) for q, kw in enumerate(kws)]
    nodes = [3, 4]
    insts = [dict(kw, quad_rows=qr, precision=15.0) for kw, qr in zip(kws, quads)]
    r = fastppm.regress_copy_number_consensus(insts, [nodes, nodes], 1e3, eps_floor=1e-7, eps_abs=1e-9, eps_rel=1e-7,
                                              max_iter=5000)
    (f1, o1, c1, k1), (f2, o2, c2, k2) = [reference_terms(kw, [], qr, None, 15.0) for kw, qr in zip(kws, quads)]
    ref = rwt.solve_reference(o1 + o2, c1 + c2 + [f1[x] == f2[x] for x in nodes]) + k1 + k2
    assert np.allclose(r["z"], np.asarray(f1.value)[nodes], atol=2e-3)
    total = sum(objective(kw, [], qr, r["frequencies"][s], None, 15.0) for s, (kw, qr) in enumerate(zip(kws, quads)))
    assert abs(total - ref) <= rwt.CONSENSUS_RTOL * max(1.0, abs(ref)), (total, ref)
    r0 = fastppm.regress_copy_number_consensus([dict(kw, precision=15.0) for kw in kws], [nodes, nodes], 1e3,
                                               eps_floor=1e-7, eps_abs=1e-9, eps_rel=1e-7, max_iter=5000)
    assert not np.allclose(r0["z"], r["z"], atol=1e-3)


# --- validation ---------------------------------------------------------------------------------------------------------------


def test_validation():
    kw = bbt.synthetic(71)
    k = len(kw["parent"])
    for bad in ([(np.ones(k - 1), 1.0, 1.0)], [(np.ones(k), 1.0, -1.0)], [(np.ones(k), np.nan, 1.0)],
                [(np.ones(k), 1.0, INF)], [(np.r_[np.ones(k - 1), np.nan], 1.0, 1.0)]):
        with pytest.raises(ValueError):
            fastppm.regress_copy_number(**kw, eps=EPS, quad_rows=bad)
    with pytest.raises(ValueError):
        fastppm.regress_copy_number_consensus([dict(kw, quad_rows=[(np.ones(k), 1.0, -1.0)])], [[1, 2]], 1e3)
    # a clone that only a quad row of weight 0 tells from its parent is rejected (the row is dropped)
    kw2 = dict(parent=[-1, 0, 1], states=[[(1, 1)] * 3], multiplicity=np.array([[0, 1, 1]]), segment=np.zeros(1, int),
               variant=np.array([10.0]), total=np.array([30.0]), state_fractions=[[(1, 1, 1.0)]],
               mean_copy_number=[2.0])
    with pytest.raises(ValueError):
        fastppm.regress_copy_number(**kw2, quad_rows=[(np.array([0.0, 0.0, 1.0]), 0.2, 0.0)])
    r = fastppm.regress_copy_number(**kw2, eps=EPS, quad_rows=[(np.array([0.0, 0.0, 1.0]), 0.2, 10.0)])
    assert r["converged"]
