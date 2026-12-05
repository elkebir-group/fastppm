"""The read-error model of fastppm-CN (`error_rate`): tests against a cvxpy/Clarabel reference of the extended loss.

Run from the repository root with the python module of a build on the path:

    PYTHONPATH=build/src python -m pytest -q tests

With error rate e > 0 a read shows the variant with probability p = e + (1 - 2e) y / hat c, and each of -log p and
-log(1 - p) is continued below e by its tangent at e. In the reference the continuation is the convex program
phi_e(t) = min over u >= 0 of -log(t + u) + u / e (u = 0 for t >= e, u = e - t below), so the loss is finite for every
y and no row constrains the frequencies. With e = 0 every entry point is unchanged.
"""
import json
from pathlib import Path

import numpy as np
import pytest

fastppm = pytest.importorskip("fastppm")
cp = pytest.importorskip("cvxpy")

CASES = json.loads((Path(__file__).parent / "data" / "cn_pinned_cases.json").read_text())
EPS = 1e-5


def atol(ref):
    return 1e-4 + 1e-8 * abs(ref)


def phi(t, e):
    return np.where(t >= e, -np.log(np.maximum(t, e)), -np.log(e) - (t - e) / e)


def event_rows(kw):
    par = np.array(kw["parent"]); m = np.asarray(kw["multiplicity"], float)
    E = m.copy(); E[:, 1:] -= m[:, par[1:]]
    return par, E


def state_rows(kw):
    """Per segment the rows of E of its states (sorted) with their mu and weight: (row (k,), mu, w)."""
    par = np.array(kw["parent"]); k = len(par); out = []
    for s, st in enumerate(kw["states"]):
        calls = {}
        for a, b, x in kw["state_fractions"][s]:
            calls[(a, b)] = calls.get((a, b), 0.0) + x
        w = kw.get("segment_weight", [1.0] * len(kw["states"]))[s]
        for ab in sorted(set(map(tuple, st))):
            row = np.array([float(tuple(st[v]) == ab) - (float(tuple(st[par[v]]) == ab) if par[v] >= 0 else 0.0)
                            for v in range(k)])
            out.append((row, calls.get(ab, 0.0), w))
    return out


def objective(kw, pen, f, e):
    """The loss with error rate e at frequencies f (finite everywhere)."""
    _, E = event_rows(kw)
    den = np.asarray(kw["mean_copy_number"])[np.asarray(kw["segment"])]
    x = E @ np.asarray(f) / den
    v = np.asarray(kw["variant"], float); r = np.asarray(kw["total"], float) - v
    a = 1 - 2 * e
    L = np.sum(np.where(v > 0, v * phi(e + a * x, e), 0.0)) + np.sum(np.where(r > 0, r * phi(e + a * (1 - x), e), 0.0))
    L += sum(w * (row @ f - mu) ** 2 for row, mu, w in state_rows(kw))
    return float(L + sum(w * (f[n] - t) ** 2 for n, t, w in pen))


def reference(kw, pen, e, pins=()):
    """Clarabel on the loss with error rate e, the penalty `pen` and the exact pins `pins` [(node, target)]."""
    par, E = event_rows(kw); k = len(par)
    den = np.asarray(kw["mean_copy_number"])[np.asarray(kw["segment"])]
    v = np.asarray(kw["variant"], float); r = np.asarray(kw["total"], float) - v
    f = cp.Variable(k); C = np.zeros((k, k))
    for x in range(1, k):
        C[par[x], x] = 1.0
    x = (E @ f) / den
    a = 1 - 2 * e
    cons = [(np.eye(k) - C) @ f >= 0, f[0] == 1] + [f[n] == t for n, t in pins]
    obj = sum(w * cp.square(f[n] - t) for n, t, w in pen) + sum(w * cp.square(row @ f - mu) for row, mu, w in state_rows(kw))
    for cnt, t in ((v, e + a * x), (r, e + a * (1 - x))):
        j = np.flatnonzero(cnt > 0)
        if j.size:
            u = cp.Variable(j.size, nonneg=True)
            obj = obj + cp.sum(cp.multiply(cnt[j], -cp.log(t[j] + u) + u / e))
    pr = cp.Problem(cp.Minimize(obj), cons)
    pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-10, tol_feas=1e-10)
    return float(pr.value), np.asarray(f.value)


def synthetic(seed, k=6, n=30, depth=(20, 80), vaf_hi=False):
    """A random instance with one segment, state fractions and real-valued reads; `vaf_hi`: rows whose reads put
    their VAF near 1 (variant-only rows and rows with a few reference reads)."""
    g = np.random.default_rng(seed)
    parent = [-1] + [int(g.integers(0, x)) for x in range(1, k)]
    states = [(1, 1)] + [(1, 1) if g.random() < 0.6 else (2, 1) for _ in range(1, k)]
    kids = [[z for z in range(k) if parent[z] == y] for y in range(k)]
    mult = np.zeros((n, k), int)
    for i in range(n):
        stack = [int(g.integers(1, k))]
        while stack:
            y = stack.pop(); mult[i, y] = 1 + int(states[y] == (2, 1) and g.random() < 0.3); stack += kids[y]
    d = g.uniform(*depth, n)
    v = d * g.uniform(0.05, 0.6, n)
    if vaf_hi:
        v[: n // 3] = d[: n // 3]
        v[n // 3: n // 2] = d[n // 3: n // 2] - g.uniform(0.1, 2.0, n // 2 - n // 3)
    return dict(parent=parent, states=[states], multiplicity=mult, segment=np.zeros(n, int), variant=v, total=d,
                state_fractions=[[(1, 1, 0.55), (2, 1, 0.45)]], mean_copy_number=[1.2], segment_weight=[20.0])


def json_kwargs(case):
    return dict(case["kwargs"]), [(int(x), float(t), float(w)) for x, t, w in case["node_penalty"]]


INSTANCES = [(f"json-{c['name']}",) + json_kwargs(c) for c in CASES] + [
    (f"synthetic-{s}", synthetic(s, vaf_hi=s % 2 == 1), []) for s in range(6)
] + [(f"synthetic-pen-{s}", synthetic(10 + s, vaf_hi=True), [(1, 0.8, 1e4), (2, 0.4, 1e4)]) for s in range(3)]


def check(r, ref, kw, pen, e):
    lb, L = r["lower_bound"], r["loss"]
    assert np.isfinite(lb) and np.isfinite(L)
    assert lb <= ref + atol(ref), f"lower bound {lb} above the optimum {ref}"
    assert abs(objective(kw, pen, np.asarray(r["frequencies"]), e) - L) <= 1e-7 * max(1.0, abs(L))
    if r["converged"]:
        assert L - lb <= EPS * (1 + 1e-9)
        assert L <= ref + EPS + atol(ref), f"converged at {L}, above the optimum {ref}"


@pytest.mark.parametrize("e", [1e-3, 2e-2])
@pytest.mark.parametrize("inst", INSTANCES, ids=lambda x: x[0])
def test_matches_reference(inst, e):
    _, kw, pen = inst
    r = fastppm.regress_copy_number(**kw, node_penalty=pen, eps=EPS, error_rate=e)
    ref, _ = reference(kw, pen, e)
    assert r["converged"]
    check(r, ref, kw, pen, e)


def test_per_row_rates():
    """One rate per row, some 0: those rows keep the binomial loss and its domain."""
    kw = synthetic(3)
    n = len(kw["variant"])
    e = np.where(np.arange(n) % 3 == 0, 0.0, 5e-3)
    r = fastppm.regress_copy_number(**kw, eps=EPS, error_rate=list(e))
    r1 = fastppm.regress_copy_number(**kw, eps=EPS, error_rate=5e-3)
    r0 = fastppm.regress_copy_number(**kw, eps=EPS)
    assert r["converged"] and r1["converged"]
    # rows with rate 0 within [0, hat c]
    _, E = event_rows(kw)
    y = E @ np.asarray(r["frequencies"]) / kw["mean_copy_number"][0]
    assert np.all(y[e == 0] <= 1 + 1e-12) and np.all(y[e == 0] >= -1e-12)
    assert r1["loss"] != r0["loss"]


def domain_binding_instance():
    """Exact pins that force the VAF of a row with reference reads above 1 (hat c below the clonal copy number):
    infeasible under the binomial loss, feasible with any positive error rate."""
    kw = dict(parent=[-1, 0, 1, 1], states=[[(1, 1), (1, 1), (1, 1), (2, 1)]],
              multiplicity=np.array([[0, 1, 1, 1], [0, 0, 1, 0], [0, 0, 0, 1], [0, 1, 1, 2]]),
              segment=np.zeros(4, int), variant=np.array([49.0, 20.0, 9.0, 60.0]), total=np.array([50.0, 60.0, 40.0, 61.0]),
              state_fractions=[[(1, 1, 0.7), (2, 1, 0.3)]], mean_copy_number=[1.0], segment_weight=[10.0])
    pins = [(1, 1.0), (2, 0.6), (3, 0.3)]  # f_1 = 1 leaves no room: row 3 has y = 1 + f_3 > hat c = 1
    return kw, pins


def test_exact_pins_where_the_vaf_domain_binds():
    kw, pins = domain_binding_instance()
    pen = [(x, t, 1e7) for x, t in pins]
    r0 = fastppm.regress_copy_number(**kw, eps=EPS, node_penalty=pen, exact_pins=True)
    assert r0["pins_infeasible"]
    for e in (1e-3, 1e-2):
        r = fastppm.regress_copy_number(**kw, eps=EPS, node_penalty=pen, exact_pins=True, error_rate=e)
        assert not r["pins_infeasible"] and r["converged"]
        f = np.asarray(r["frequencies"])
        assert all(abs(f[x] - t) <= 1e-12 for x, t in pins)
        ref, _ = reference(kw, [], e, pins)
        check(r, ref, kw, [], e)


@pytest.mark.parametrize("seed", range(4))
def test_exact_pins_match_reference(seed):
    kw = synthetic(20 + seed, vaf_hi=True)
    free = fastppm.regress_copy_number(**kw, eps=EPS, error_rate=1e-3)
    f = np.asarray(free["frequencies"])
    pins = [(1, float(f[1]) * 1.05 if f[1] * 1.05 <= 1 else float(f[1])), (2, float(f[2]) * 0.9)]
    pins = [(x, t) for x, t in pins if x != 0]
    try:
        ref, _ = reference(kw, [], 1e-3, pins)
    except cp.error.SolverError:
        pytest.skip("reference failed")
    if not np.isfinite(ref):  # the pins violate the sum condition
        pytest.skip("pins infeasible for the sum condition")
    r = fastppm.regress_copy_number(**kw, eps=EPS, node_penalty=[(x, t, 1.0) for x, t in pins], exact_pins=True,
                                    error_rate=1e-3)
    assert not r["pins_infeasible"] and r["converged"]
    check(r, ref, kw, [], 1e-3)


def test_zero_is_unchanged():
    for s in range(3):
        kw = synthetic(30 + s, vaf_hi=True)
        for extra in (dict(), dict(node_penalty=[(1, 0.5, 1e3)]), dict(node_penalty=[(1, 0.5, 1e3)], exact_pins=True)):
            a = fastppm.regress_copy_number(**kw, eps=EPS, **extra)
            b = fastppm.regress_copy_number(**kw, eps=EPS, error_rate=0.0, **extra)
            c = fastppm.regress_copy_number(**kw, eps=EPS, error_rate=[0.0] * len(kw["variant"]), **extra)
            for key in ("frequencies", "loss", "lower_bound", "iterations"):
                assert a[key] == b[key] == c[key]


def pinned_trees(P=3, e=0.0):
    trees = []
    for s in range(3):
        kw = synthetic(40 + s, vaf_hi=True)
        g = np.random.default_rng(s)
        t = dict(parent=np.array(kw["parent"], np.int32), states=kw["states"][0],
                 multiplicity=kw["multiplicity"].astype(np.int32),
                 variant=kw["variant"][:, None] * g.uniform(0.8, 1.0, (1, P)), total=np.tile(kw["total"][:, None], (1, P)),
                 mu_states=[(1, 1), (2, 1)], mu=np.array([[0.55] * P, [0.45] * P]), mean_copy_number=np.full(P, 1.2),
                 weight=20.0, pin_nodes=np.array([1, 2], np.int32))
        if e:
            t["error_rate"] = e
        trees.append(t)
    return trees


@pytest.mark.parametrize("exact", [False, True])
def test_pinned_batch_matches_per_call(exact):
    """regress_copy_number_pinned with error_rate is the per-call regress_copy_number with error_rate."""
    P = 3
    tg = np.array([[0.6, 0.5, 0.55], [0.3, 0.2, 0.4]])  # node 1 is a child of the root, node 2 of the root or of 1
    trees = pinned_trees(P, 1e-3)
    r = fastppm.regress_copy_number_pinned(trees, tg, pin_weight=1e7, eps=1e-4, exact_pins=exact,
                                           exact_max_iterations=100000)
    for i, t in enumerate(trees):
        for p in range(P):
            kw = dict(parent=list(t["parent"]), states=[t["states"]], multiplicity=t["multiplicity"],
                      segment=np.zeros(len(t["variant"]), int), variant=t["variant"][:, p], total=t["total"][:, p],
                      state_fractions=[[(1, 1, 0.55), (2, 1, 0.45)]], mean_copy_number=[1.2], segment_weight=[20.0])
            one = fastppm.regress_copy_number(**kw, eps=1e-4, node_penalty=[(1, tg[0, p], 1e7), (2, tg[1, p], 1e7)],
                                              exact_pins=exact, error_rate=1e-3)
            assert np.array_equal(np.asarray(one["frequencies"]), r["frequencies"][i][:, p])
            if exact:
                assert r["fallback"][i, p] == 0
                assert abs(one["frequencies"][1] - tg[0, p]) <= 1e-12 and abs(one["frequencies"][2] - tg[1, p]) <= 1e-12


def test_pinned_zero_is_unchanged():
    tg = np.array([[0.9, 0.7, 0.8], [0.3, 0.2, 0.4]])
    a = fastppm.regress_copy_number_pinned(pinned_trees(), tg, eps=1e-4)
    trees = pinned_trees()
    for t in trees:
        t["error_rate"] = 0.0
    b = fastppm.regress_copy_number_pinned(trees, tg, eps=1e-4)
    for x, y in zip(a["frequencies"], b["frequencies"]):
        assert np.array_equal(x, y)


def test_consensus_carries_the_rate():
    """A one-segment consensus converges to the instance's own optimum under the read-error loss."""
    kw = synthetic(50, vaf_hi=True)
    inst = dict(kw, error_rate=1e-2)
    r = fastppm.regress_copy_number_consensus([inst], [[1, 2]], 1e3, eps_floor=1e-7, eps_abs=1e-9, eps_rel=1e-7,
                                               max_iter=2000)
    ref, f = reference(kw, [], 1e-2)
    assert np.allclose(r["z"], f[[1, 2]], atol=2e-3)
    r0 = fastppm.regress_copy_number_consensus([kw], [[1, 2]], 1e3, eps_floor=1e-7, eps_abs=1e-9, eps_rel=1e-7,
                                                max_iter=2000)
    assert not np.allclose(r0["z"], r["z"], atol=1e-6)


# --- the tangent point (error_threshold): rows with their own tau, rows with rate 0 and tau > 0 ------------------


def rows_objective(kw, pen, f, e, tau):
    """The loss at frequencies f with per-row rates `e` and tangent points `tau` (arrays (n,); tau 0: binomial)."""
    _, E = event_rows(kw)
    den = np.asarray(kw["mean_copy_number"])[np.asarray(kw["segment"])]
    x = E @ np.asarray(f) / den
    v = np.asarray(kw["variant"], float); r = np.asarray(kw["total"], float) - v
    a = 1 - 2 * e
    L = 0.0
    for cnt, t in ((v, e + a * x), (r, e + a * (1 - x))):
        j = cnt > 0
        ph = np.where(tau[j] > 0, phi(t[j], np.maximum(tau[j], 1e-300)), -np.log(np.maximum(t[j], 1e-300)))
        L += float(np.sum(cnt[j] * ph))
    L += sum(w * (row @ f - mu) ** 2 for row, mu, w in state_rows(kw))
    return float(L + sum(w * (f[n] - t) ** 2 for n, t, w in pen))


def rows_reference(kw, e, tau, pins=()):
    """Clarabel on the loss with per-row rates `e` and tangent points `tau` (tau > 0 everywhere) and exact pins."""
    par, E = event_rows(kw); k = len(par)
    den = np.asarray(kw["mean_copy_number"])[np.asarray(kw["segment"])]
    v = np.asarray(kw["variant"], float); r = np.asarray(kw["total"], float) - v
    f = cp.Variable(k); C = np.zeros((k, k))
    for x in range(1, k):
        C[par[x], x] = 1.0
    x = cp.multiply(E @ f, 1 / den)
    a = 1 - 2 * e
    cons = [(np.eye(k) - C) @ f >= 0, f[0] == 1] + [f[n] == t for n, t in pins]
    obj = sum(w * cp.square(row @ f - mu) for row, mu, w in state_rows(kw))
    for cnt, t in ((v, cp.multiply(a, x) + e), (r, cp.multiply(a, 1 - x) + e)):
        j = np.flatnonzero(cnt > 0)
        if j.size:
            u = cp.Variable(j.size, nonneg=True)
            obj = obj + cp.sum(cp.multiply(cnt[j], -cp.log(t[j] + u)) + cp.multiply(cnt[j] / tau[j], u))
    pr = cp.Problem(cp.Minimize(obj), cons)
    pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-10, tol_feas=1e-10)
    return float(pr.value), np.asarray(f.value)


def depth_baf_like(seed, loh=True):
    """A segment as decifer2's depth/BAF loss builds it: SNV rows, a BAF row (multiplicity b_v, mean copy number c)
    and a depth row (multiplicity a_v + b_v, variant n/2 of n, in a twin segment with mean copy number 2 D_hat), no
    state fractions. With `loh` the tree is (1, 1) -> (0, 1) and c, D_hat are just below 1, so pins that put all
    mass on the LOH clone force B / c > 1 and D / (2 D_hat) > 1/2 ... and pins on the root force D > 2 D_hat."""
    g = np.random.default_rng(seed)
    parent = [-1, 0, 1, 1]
    st = [(1, 1), (0, 1), (0, 1), (0, 1)] if loh else [(1, 1), (1, 1), (2, 1), (1, 1)]
    n = 12
    mult = np.zeros((n, 4), int)
    for i in range(n):
        y = int(g.integers(1, 4)); mult[i, y] = 1
        if y == 1:
            mult[i, 2:] = 1
    b = np.array([s[1] for s in st]); ab = np.array([s[0] + s[1] for s in st])
    d = g.uniform(30, 60, n); v = d * g.uniform(0.2, 0.95, n)
    c, dh, nD = 0.97, 0.98, 400.0
    kw = dict(parent=parent, states=[st, st], multiplicity=np.vstack([mult, b, ab]).astype(np.int32),
              segment=np.r_[np.zeros(n + 1, int), 1], variant=np.r_[v, 0.93 * 300.0, nD / 2],
              total=np.r_[d, 300.0, nD], state_fractions=[[], []], mean_copy_number=[c, 2 * dh],
              segment_weight=[1e-12, 1e-12])
    return kw, nD


def row_params(kw, nD, e):
    n = len(kw["variant"])
    er = np.r_[np.full(n - 1, e), 0.0]
    tau = np.r_[np.full(n - 1, e), 0.5 / (nD + 1.0)]
    return er, tau


@pytest.mark.parametrize("e", [1e-4, 1e-2])
@pytest.mark.parametrize("seed", range(3))
def test_tangent_point_rows_match_reference(seed, e):
    kw, nD = depth_baf_like(seed)
    er, tau = row_params(kw, nD, e)
    r = fastppm.regress_copy_number(**kw, eps=EPS, error_rate=list(er), error_threshold=list(tau))
    ref, _ = rows_reference(kw, er, tau)
    assert r["converged"]
    lb, L = r["lower_bound"], r["loss"]
    assert lb <= ref + atol(ref) and L <= ref + EPS + atol(ref)
    assert abs(rows_objective(kw, [], np.asarray(r["frequencies"]), er, tau) - L) <= 1e-7 * max(1.0, abs(L))


@pytest.mark.parametrize("pins", [[(1, 1.0), (2, 0.4)], [(1, 0.0)], [(1, 0.5), (2, 0.5)]])
def test_tangent_point_exact_pins(pins):
    """Pins that make the BAF or depth row infinite under the binomial loss: feasible and optimal with the tangent
    points, and the pins hold exactly."""
    kw, nD = depth_baf_like(7)
    er, tau = row_params(kw, nD, 1e-3)
    pen = [(x, t, 1.0) for x, t in pins]
    r0 = fastppm.regress_copy_number(**kw, eps=EPS, node_penalty=pen, exact_pins=True, error_rate=list(np.r_[er[:-2], 0, 0]),
                                     error_threshold=list(np.r_[tau[:-2], 0, 0]))
    assert r0["pins_infeasible"]
    r = fastppm.regress_copy_number(**kw, eps=EPS, node_penalty=pen, exact_pins=True, error_rate=list(er),
                                    error_threshold=list(tau))
    assert not r["pins_infeasible"] and r["converged"]
    f = np.asarray(r["frequencies"])
    assert all(abs(f[x] - t) <= 1e-12 for x, t in pins)
    ref, _ = rows_reference(kw, er, tau, pins)
    L, lb = r["loss"], r["lower_bound"]
    assert lb <= ref + atol(ref) and L <= ref + EPS + atol(ref)
    assert abs(rows_objective(kw, [], f, er, tau) - L) <= 1e-7 * max(1.0, abs(L))


def test_threshold_equal_to_rate_is_the_default():
    for s in range(3):
        kw = synthetic(60 + s, vaf_hi=True)
        n = len(kw["variant"])
        for extra in (dict(), dict(node_penalty=[(1, 0.5, 1e3)], exact_pins=True)):
            a = fastppm.regress_copy_number(**kw, eps=EPS, error_rate=2e-3, **extra)
            b = fastppm.regress_copy_number(**kw, eps=EPS, error_rate=2e-3, error_threshold=2e-3, **extra)
            c = fastppm.regress_copy_number(**kw, eps=EPS, error_rate=2e-3, error_threshold=[2e-3] * n, **extra)
            d = fastppm.regress_copy_number(**kw, eps=EPS, error_threshold=0.0, **extra)
            z = fastppm.regress_copy_number(**kw, eps=EPS, **extra)
            for key in ("frequencies", "loss", "lower_bound", "iterations"):
                assert a[key] == b[key] == c[key]
                assert d[key] == z[key]


def test_threshold_only_rows():
    """Rate 0 and tau > 0 on every row: the binomial loss of y / hat c continued below tau; on an instance whose
    optimum keeps every VAF in [tau, 1 - tau] the result equals the binomial fit."""
    kw = synthetic(70)
    n = len(kw["variant"])
    r = fastppm.regress_copy_number(**kw, eps=1e-7, error_threshold=[1e-6] * n)
    r0 = fastppm.regress_copy_number(**kw, eps=1e-7)
    assert r["converged"] and r0["converged"]
    assert abs(r["loss"] - r0["loss"]) <= 1e-6
    tau = np.full(n, 1e-6)
    ref, _ = rows_reference(kw, np.zeros(n), tau)
    assert r["lower_bound"] <= ref + atol(ref)


def test_threshold_validation():
    kw = synthetic(71)
    n = len(kw["variant"])
    with pytest.raises(ValueError):
        fastppm.regress_copy_number(**kw, error_rate=1e-3, error_threshold=[0.0] * n)
    with pytest.raises(ValueError):
        fastppm.regress_copy_number(**kw, error_threshold=0.5)
    with pytest.raises(ValueError):
        fastppm.regress_copy_number(**kw, error_threshold=[1e-3, 1e-3])


def test_consensus_carries_the_threshold():
    kw, nD = depth_baf_like(3, loh=False)
    er, tau = row_params(kw, nD, 1e-3)
    a = fastppm.regress_copy_number_consensus([dict(kw, error_rate=list(er), error_threshold=list(tau))], [[1, 2]], 1e3,
                                              eps_floor=1e-7, eps_abs=1e-9, eps_rel=1e-7, max_iter=2000)
    ref, f = rows_reference(kw, er, tau)
    assert np.allclose(a["z"], f[[1, 2]], atol=2e-3)
