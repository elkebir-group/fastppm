"""The beta-binomial SNV loss of fastppm-CN (`precision`): the row loss against FuncBetaBinomLlh, scipy and exact sums,
and full solves against a cvxpy/Clarabel reference.

Run from the repository root with the python module of a build on the path:

    PYTHONPATH=build/src python -m pytest -q tests

With precision s (finite), read-error rate e and the variant probability p = e + (1 - 2e) y / hat c, the loss of an
SNV row is

    L = -[lnGamma(s p + v) - lnGamma(s p)] - [lnGamma(s (1 - p) + d - v) - lnGamma(s (1 - p))] + lnGamma(s + d) - lnGamma(s),

minus the beta-binomial log pmf plus log binom(d, v), which tends to the binomial loss as s -> inf. With a tangent point
tau > 0 (error_threshold) each bracket is continued below tau by its tangent. For integer counts
L = -sum_{k<v} log(s p + k) - sum_{k<d-v} log(s (1 - p) + k) + sum_{k<d} log(s + k), which is DCP; in the reference the
continuation of a bracket sum_k -log(s t + k) is min over u >= 0 of sum_k -log(s (t + u) + k) + u sum_k s / (s tau + k).
precision +inf (the default) keeps the binomial or read-error loss bit-identical.
"""
import json
import math
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

fastppm = pytest.importorskip("fastppm")
cp = pytest.importorskip("cvxpy")
sps = pytest.importorskip("scipy.special")
stats = pytest.importorskip("scipy.stats")
opt = pytest.importorskip("scipy.optimize")

CASES = json.loads((Path(__file__).parent / "data" / "cn_pinned_cases.json").read_text())
EPS = 1e-5
INF = float("inf")


def atol(ref):
    return 1e-4 + 1e-8 * abs(ref)


# --- the row loss -----------------------------------------------------------------------------------------------------


def row_loss(p, v, d, s, e=0.0, tau=0.0, deriv=0):
    return fastppm._snv_row_loss(p, v, d, s, e, tau, deriv)


def sum_reference(p, v, d, s):
    """(L, L', L'') at p for integer counts, e = tau = 0, by exact sums (math.fsum)."""
    a, b, dv = s * p, s * (1 - p), d - v
    L = -math.fsum([math.log(a + k) for k in range(v)] + [math.log(b + k) for k in range(dv)]
                   + [-math.log(s + k) for k in range(d)])
    g = math.fsum([-s / (a + k) for k in range(v)] + [s / (b + k) for k in range(dv)])
    h = math.fsum([s * s / (a + k) ** 2 for k in range(v)] + [s * s / (b + k) ** 2 for k in range(dv)])
    return L, g, h


def scipy_reference(p, v, d, s):
    """(L, L', L'') at p for real counts, e = tau = 0, by gammaln, digamma and trigamma, and the magnitude of the
    terms they cancel (for the tolerance)."""
    a, b, dv = s * p, s * (1 - p), d - v
    lg = [sps.gammaln(a + v), sps.gammaln(a), sps.gammaln(b + dv), sps.gammaln(b), sps.gammaln(s + d), sps.gammaln(s)]
    L = -(lg[0] - lg[1]) - (lg[2] - lg[3]) + lg[4] - lg[5]
    dg = [sps.digamma(a + v), sps.digamma(a), sps.digamma(b + dv), sps.digamma(b)]
    g = -s * (dg[0] - dg[1]) + s * (dg[2] - dg[3])
    tg = [sps.polygamma(1, a), sps.polygamma(1, a + v), sps.polygamma(1, b), sps.polygamma(1, b + dv)]
    h = s * s * (tg[0] - tg[1]) + s * s * (tg[2] - tg[3])
    return (L, g, h), (sum(map(abs, lg)), s * sum(map(abs, dg)), s * s * sum(map(abs, tg)))


GRID_S = [0.3, 2.0, 17.0, 150.0, 3000.0, 1e6]
GRID_P = [1e-6, 0.01, 0.3, 0.5, 0.9, 0.999]


@pytest.mark.parametrize("s", GRID_S)
def test_row_loss_integer_counts(s):
    """Value and derivatives against exact sums, FuncBetaBinomLlh and scipy.stats.betabinom.logpmf: small s, large d,
    v = 0 and v = d."""
    for d in (0, 1, 7, 60, 1000, 25000):
        for v in sorted({0, d, int(0.3 * d), int(0.81 * d)}):
            for p in GRID_P:
                ours = [row_loss(p, v, d, s, deriv=k) for k in range(3)]
                ref = sum_reference(p, v, d, s)
                # absolute error of the value: rounding of terms of size up to d log(s + d) that cancel
                assert abs(ours[0] - ref[0]) <= 1e-14 * d * (abs(math.log(s)) + math.log(d + 2)) + 1e-12
                for k in (1, 2):
                    assert abs(ours[k] - ref[k]) <= 1e-9 * abs(ref[k]) + 1e-12 * s ** k * d / (s * min(p, 1 - p)) ** k
                # FuncBetaBinomLlh(s, v, d - v, p) + lnGamma(s + d) - lnGamma(s), and -logpmf + log binom(d, v)
                mag = abs(math.lgamma(s * p + v)) + abs(math.lgamma(s * p)) + abs(math.lgamma(s * (1 - p) + d - v)) \
                    + abs(math.lgamma(s * (1 - p))) + abs(math.lgamma(s + d)) + abs(math.lgamma(s))
                func = fastppm._func_beta_binom_llh(s, v, d - v, p) + math.lgamma(s + d) - math.lgamma(s)
                assert abs(ours[0] - func) <= 1e-14 * mag + 1e-12
                logc = math.lgamma(d + 1) - math.lgamma(v + 1) - math.lgamma(d - v + 1)
                pmf = -stats.betabinom.logpmf(v, d, s * p, s * (1 - p)) + logc
                assert abs(ours[0] - pmf) <= 1e-14 * (mag + abs(logc)) + 1e-12


@pytest.mark.parametrize("s", GRID_S[:-1])
def test_row_loss_real_counts(s):
    """Non-integer effective counts: value and derivatives against gammaln, digamma and trigamma."""
    for d in (0.5, 1.7, 7.3, 60.2, 1000.9):
        for v in (0.0, d, 0.3 * d, 0.81 * d):
            for p in GRID_P:
                ours = [row_loss(p, v, d, s, deriv=k) for k in range(3)]
                ref, mag = scipy_reference(p, v, d, s)
                for k in range(3):
                    assert abs(ours[k] - ref[k]) <= 1e-14 * mag[k] + 1e-12 * max(1.0, abs(ref[k])), (d, v, p, k)
                assert abs(ours[0] - (fastppm._func_beta_binom_llh(s, v, d - v, p) + sps.gammaln(s + d)
                                      - sps.gammaln(s))) <= 1e-14 * mag[0] + 1e-12


def test_row_loss_tends_to_binomial():
    for d, v in ((40, 12), (300, 0), (300, 300), (5000, 1700), (12.5, 3.25)):
        for p in (0.01, 0.3, 0.77):
            b = [row_loss(p, v, d, INF, deriv=k) for k in range(3)]
            prev = INF
            for s in (1e2, 1e4, 1e6, 1e8, 1e10):
                gap = abs(row_loss(p, v, d, s) - b[0])
                assert gap <= prev * 1.0001 + 1e-9
                prev = gap
            for k in range(3):  # relative difference O(d / (s min(p, 1 - p)))
                assert abs(row_loss(p, v, d, 1e12, deriv=k) - b[k]) <= (1e-8 + 2 * d / (1e12 * min(p, 1 - p))) * max(1.0, abs(b[k]))


@pytest.mark.parametrize("e,tau", [(0.0, 1e-3), (1e-3, 1e-3), (2e-2, 2e-2), (1e-3, 5e-3)])
def test_row_loss_tangent_continuation(e, tau):
    """With tau > 0: the binomial argument e + (1 - 2e) p, each bracket linear below tau, C^1, convex, finite on R."""
    a = 1 - 2 * e
    for s in (0.5, 30.0, 800.0):
        for d, v in ((60, 17), (60, 0), (60, 60), (7.5, 2.5)):
            ps = np.linspace(-0.5, 1.5, 801)
            L = np.array([row_loss(p, v, d, s, e, tau) for p in ps])
            g = np.array([row_loss(p, v, d, s, e, tau, 1) for p in ps])
            assert np.all(np.isfinite(L)) and np.all(np.isfinite(g))
            assert np.all(np.diff(g) >= -1e-9 * np.max(np.abs(g)))            # convex
            mid = 0.5 * (L[2:] + L[:-2]) - L[1:-1]
            assert np.all(mid >= -1e-9 * np.max(np.abs(L)))
            # where both arguments are at least tau it is the loss without the continuation, of e + a p
            for p in (0.2, 0.5, 0.8):
                t = e + a * p
                ref, _ = scipy_reference(t, v, d, s)
                assert abs(row_loss(p, v, d, s, e, tau) - ref[0]) <= 1e-9 * max(1.0, abs(ref[0]))
                assert abs(row_loss(p, v, d, s, e, tau, 1) - a * ref[1]) <= 1e-9 * max(1.0, abs(ref[1]))
            # C^1 at the kinks: the derivative is continuous, and the value meets the tangent from both sides
            for pk in ((tau - e) / a, (1 - tau - e) / a):
                h = 1e-8
                l0, l1, l2 = (row_loss(pk + x, v, d, s, e, tau) for x in (-h, 0.0, h))
                g0, g1, g2 = (row_loss(pk + x, v, d, s, e, tau, 1) for x in (-h, 0.0, h))
                curv = max(row_loss(pk + x, v, d, s, e, tau, 2) for x in (-h, h))
                assert abs(g2 - g0) <= 2 * h * curv + 1e-9 * max(1.0, abs(g1))
                for l, x in ((l0, -h), (l2, h)):
                    assert abs(l - l1 - g1 * x) <= h * h * curv + 1e-12 * max(1.0, abs(l1))
            # linear beyond a kink where the other bracket has no reads
            for vv, side in ((d, -1), (0.0, 1)):
                pk = (tau - e) / a if side < 0 else (1 - tau - e) / a
                lq = [row_loss(pk + side * x, vv, d, s, e, tau) for x in (0.1, 0.2, 0.3)]
                assert abs((lq[2] - lq[1]) - (lq[1] - lq[0])) <= 1e-9 * max(1.0, abs(lq[0]))
                assert row_loss(pk + side * 0.2, vv, d, s, e, tau, 2) == 0.0


@pytest.mark.parametrize("e,tau", [(0.0, 0.0), (0.0, 1e-3), (1e-3, 1e-3)])
def test_prox_and_lower_bound_term(e, tau):
    """The y-update and h_i(beta) against scipy's bounded scalar minimization."""
    g = np.random.default_rng(1)
    for _ in range(60):
        s = float(np.exp(g.uniform(np.log(0.5), np.log(5e3))))
        d = float(g.choice([0.0, 3.0, 40.0, 700.0])) + (0.5 if g.random() < 0.3 else 0.0)
        v = float(g.choice([0.0, d, np.round(g.uniform(0, d))]))
        r, w = float(np.exp(g.uniform(0, 9))), float(g.uniform(-0.5, 1.5))
        p = fastppm._snv_row_prox_bb(r, w, v, d, s, e, tau)
        f = lambda x: row_loss(x, v, d, s, e, tau) + 0.5 * r * (x - w) ** 2
        lo, hi = (0.0, 1.0) if tau == 0 else (w - 2e3, w + 2e3)
        best = opt.minimize_scalar(f, bounds=(lo, hi), method="bounded", options=dict(xatol=1e-12))
        assert f(p) <= f(best.x) + 1e-9 * max(1.0, abs(f(best.x)))
        if lo < p < hi and np.isfinite(row_loss(p, v, d, s, e, tau, 1)):
            assert abs(r * (p - w) + row_loss(p, v, d, s, e, tau, 1)) <= 1e-7 * (r + abs(row_loss(p, v, d, s, e, tau, 1)))
        c = float(g.uniform(0.8, 2.2))
        beta = float(g.normal(0, 3 * d / c + 1))
        ylo, yhi = sorted(g.uniform(-0.3 * c, 1.3 * c, 2))
        h = fastppm._snv_row_h_bb(beta, c, v, d, s, e, tau, ylo, yhi)
        a, b = (0.0, c) if tau == 0 else (ylo, yhi)
        fy = lambda y: row_loss(y / c, v, d, s, e, tau) - beta * y
        ys = np.linspace(a, b, 4001)
        grid = min(fy(y) for y in ys)
        best = opt.minimize_scalar(fy, bounds=(a, b), method="bounded", options=dict(xatol=1e-13))
        ref = min(grid, fy(best.x), fy(a), fy(b))
        assert np.isfinite(h)
        assert h <= ref + 1e-9 * max(1.0, abs(ref)), (s, d, v, beta, h, ref)
        assert h >= ref - 1e-6 * max(1.0, abs(ref))


def pair_loss_ref(t1, t2, v, d, s):
    """L at the variant probabilities (t1, t2 = 1 - t1) by gammaln (tau = 0), with the magnitude of its terms."""
    lg = [sps.gammaln(s * t1 + v), sps.gammaln(s * t1), sps.gammaln(s * t2 + d - v), sps.gammaln(s * t2),
          sps.gammaln(s + d), sps.gammaln(s)]
    if v == 0:
        lg[0] = lg[1] = 0.0
    if d - v == 0:
        lg[2] = lg[3] = 0.0
    return -(lg[0] - lg[1]) - (lg[2] - lg[3]) + lg[4] - lg[5], sum(map(abs, lg))


H_MARGINS = []


@pytest.mark.parametrize("sign", [1.0, -1.0])
def test_lower_bound_term_is_certified_for_large_beta(sign):
    """h_i(beta) with tangent point 0 and |beta hat c| up to 1e16, both signs: never above the minimum of
    L(p) - beta hat c p found by minimizing in log p and in log(1 - p) (up to rounding of the terms)."""
    g = np.random.default_rng(7 if sign > 0 else 8)
    eps = np.finfo(float).eps
    for _ in range(300):
        s = float(np.exp(g.uniform(np.log(0.5), np.log(1e6))))
        d = float(g.choice([1.0, 2.0, 9.0, 60.0, 1000.0])) + (0.37 if g.random() < 0.3 else 0.0)
        v = float(g.choice([0.0, d, g.uniform(0, d), np.round(g.uniform(0, d))]))
        c = float(g.uniform(0.5, 4.0))
        b = sign * 10.0 ** g.uniform(0.0, 16.0)
        h = fastppm._snv_row_h_bb(b / c, c, v, d, s, 0.0, 0.0, 0.0, c)
        assert np.isfinite(h)

        def f_low(u):  # p = e^u
            p = math.exp(u); L, _ = pair_loss_ref(p, 1.0 - p, v, d, s)
            return L - b * p

        def f_high(u):  # q = 1 - p = e^u
            q = math.exp(u); L, _ = pair_loss_ref(1.0 - q, q, v, d, s)
            return L - b + b * q

        cands = []
        for f in (f_low, f_high):
            us = np.linspace(-700.0, math.log(0.5), 1401)
            fs = np.array([f(u) for u in us])
            j = int(np.nanargmin(fs))
            lo, hi = us[max(j - 1, 0)], us[min(j + 1, len(us) - 1)]
            best = opt.minimize_scalar(f, bounds=(lo, hi), method="bounded", options=dict(xatol=1e-13))
            cands += [fs[j], best.fun]
        for p in (0.0, 1.0):  # the ends, where finite
            L, _ = pair_loss_ref(p, 1.0 - p, v, d, s)
            if np.isfinite(L):
                cands.append(L - b * p)
        ref = float(np.nanmin(cands))
        _, mag = pair_loss_ref(0.5, 0.5, v, d, s)
        tol = 16 * eps * (abs(b) + mag + abs(ref)) + 1e-12
        H_MARGINS.append(((ref - h) / max(1.0, abs(ref)), (h - ref) / tol, b))
        assert h <= ref + tol, (s, v, d, b, h, ref)
        assert h >= ref - 1e-6 * max(1.0, abs(ref)) - tol, (s, v, d, b, h, ref)


def test_series_differences_for_tiny_counts():
    """Counts far below one ulp of s t: B_n' and B_n'' from n itself, against their Taylor series in n to the cubic
    term."""
    for s, t in ((1e6, 0.3), (40.0, 0.7), (3e3, 1e-3)):
        x = s * t
        for n in (1e-14, 1e-11, 1e-8, 1e-5):
            g = row_loss(t, n, n, s, deriv=1)
            ref = -s * sum(n ** j / math.factorial(j) * sps.polygamma(j, x) for j in (1, 2, 3))
            h2 = row_loss(t, n, n, s, deriv=2)
            ref2 = -s * s * sum(n ** j / math.factorial(j) * sps.polygamma(j + 1, x) for j in (1, 2, 3))
            assert abs(g / ref - 1) <= 1e-12 and abs(h2 / ref2 - 1) <= 1e-12, (s, t, n, g, ref, h2, ref2)


def test_precision_above_the_cap_is_binomial():
    """Precisions above 1e100 are +inf (bit-identical binomial); just below, every derivative is finite."""
    kw = synthetic(9)
    a = fastppm.regress_copy_number(**kw, eps=EPS)
    b = fastppm.regress_copy_number(**kw, eps=EPS, precision=1e101)
    for key in ("frequencies", "loss", "lower_bound", "iterations"):
        assert a[key] == b[key]
    for k in range(3):
        assert row_loss(0.3, 17, 60, 1e101, deriv=k) == row_loss(0.3, 17, 60, INF, deriv=k)
        x = row_loss(0.3, 17, 60, 1e99, deriv=k)
        assert np.isfinite(x) and abs(x - row_loss(0.3, 17, 60, INF, deriv=k)) <= 1e-9 * max(1.0, abs(x))
    r = fastppm.regress_copy_number(**kw, eps=EPS, precision=1e99)
    assert r["converged"] and abs(r["loss"] - a["loss"]) <= 2 * EPS


# --- full solves against Clarabel -------------------------------------------------------------------------------------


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


def per_row(x, n):
    return np.broadcast_to(np.asarray(INF if x is None else x, float), (n,)).copy()


def bb_bracket(t, cnt, s, tau):
    """B_n(t) = -[lnGamma(s t + n) - lnGamma(s t)] + n log s, continued below tau > 0 (numpy, real counts)."""
    def B(x):
        return -(sps.gammaln(s * x + cnt) - sps.gammaln(s * x)) + cnt * np.log(s)
    def dB(x):
        return -s * (sps.digamma(s * x + cnt) - sps.digamma(s * x))
    x = np.maximum(t, np.where(tau > 0, tau, 1e-300))
    out = np.where(t >= tau, B(x), B(x) + dB(x) * (t - x))
    return np.where(cnt > 0, out, 0.0)


def objective(kw, pen, f, s, e, tau):
    """The loss at frequencies f with per-row precision s (inf: binomial / read-error), rate e and tangent point tau."""
    _, E = event_rows(kw)
    n = len(kw["variant"])
    s, e, tau = per_row(s, n), per_row(e if e is not None else 0.0, n), per_row(tau if tau is not None else 0.0, n)
    den = np.asarray(kw["mean_copy_number"])[np.asarray(kw["segment"])]
    x = E @ np.asarray(f) / den
    v = np.asarray(kw["variant"], float); d = np.asarray(kw["total"], float); r = d - v
    a = 1 - 2 * e
    t1, t2 = e + a * x, e + a * (1 - x)
    L = 0.0
    for i in range(n):
        if np.isfinite(s[i]):
            L += float(bb_bracket(t1[i], v[i], s[i], tau[i]) + bb_bracket(t2[i], r[i], s[i], tau[i])
                       + sps.gammaln(s[i] + d[i]) - sps.gammaln(s[i]) - d[i] * np.log(s[i]))
        else:
            for cnt, t in ((v[i], t1[i]), (r[i], t2[i])):
                if cnt > 0:
                    L += cnt * (-np.log(t) if t >= tau[i] else -np.log(tau[i]) - (t - tau[i]) / tau[i])
    L += sum(w * (row @ f - mu) ** 2 for row, mu, w in state_rows(kw))
    return float(L + sum(w * (f[nd] - t) ** 2 for nd, t, w in pen))


def reference(kw, pen, s, e=None, tau=None, pins=()):
    """Clarabel on the loss with per-row precision s (inf: binomial / read-error; integer counts on beta-binomial
    rows), rate e, tangent point tau (default e), the penalty `pen` and exact pins [(node, target)]."""
    par, E = event_rows(kw); k = len(par)
    n = len(kw["variant"])
    s = per_row(s, n); e = per_row(0.0 if e is None else e, n); tau = e.copy() if tau is None else per_row(tau, n)
    den = np.asarray(kw["mean_copy_number"])[np.asarray(kw["segment"])]
    v = np.asarray(kw["variant"], float); d = np.asarray(kw["total"], float); r = d - v
    f = cp.Variable(k); C = np.zeros((k, k))
    for x in range(1, k):
        C[par[x], x] = 1.0
    x = cp.multiply(E @ f, 1 / den)
    a = 1 - 2 * e
    t1, t2 = cp.multiply(a, x) + e, cp.multiply(a, 1 - x) + e
    cons = [(np.eye(k) - C) @ f >= 0, f[0] == 1] + [f[nd] == t for nd, t in pins]
    dom = np.flatnonzero(tau == 0)
    if dom.size:
        cons += [x[dom] >= 0, x[dom] <= 1]
    obj = sum(w * cp.square(f[nd] - t) for nd, t, w in pen) + sum(w * cp.square(row @ f - mu) for row, mu, w in state_rows(kw))
    const = 0.0
    bb = np.isfinite(s)
    for cnt, t in ((v, t1), (r, t2)):
        # binomial / read-error rows
        j = np.flatnonzero(~bb & (cnt > 0))
        jt, j0 = j[tau[j] > 0], j[tau[j] == 0]
        if j0.size:
            obj = obj + cp.sum(cp.multiply(cnt[j0], -cp.log(t[j0])))
        if jt.size:
            u = cp.Variable(jt.size, nonneg=True)
            obj = obj + cp.sum(cp.multiply(cnt[jt], -cp.log(t[jt] + u)) + cp.multiply(cnt[jt] / tau[jt], u))
        # beta-binomial rows: sum_k -log(s (t + u) + k) + u sum_k s / (s tau + k)
        j = np.flatnonzero(bb & (cnt > 0))
        if j.size:
            assert np.all(cnt[j] == np.round(cnt[j])), "the reference needs integer counts on beta-binomial rows"
            nk = cnt[j].astype(int)
            rep = np.repeat(np.arange(j.size), nk)
            ks = np.concatenate([np.arange(m) for m in nk]).astype(float)
            sj = s[j]
            ext = tau[j] > 0
            arg = t[j]
            if ext.any():
                u = cp.Variable(j.size, nonneg=True)
                arg = arg + cp.multiply(ext.astype(float), u)
                slope = np.array([np.sum(sj[q] / (sj[q] * tau[j][q] + np.arange(nk[q]))) if ext[q] else 0.0
                                  for q in range(j.size)])
                obj = obj + slope @ u
            obj = obj + cp.sum(-cp.log(cp.multiply(sj[rep], arg[rep]) + ks))
    for i in np.flatnonzero(bb):
        const += math.fsum(math.log(s[i] + kk) for kk in range(int(d[i])))
    pr = cp.Problem(cp.Minimize(obj), cons)
    # Clarabel stalls on some stored instances with the default equilibration (many exponential cones of weight 1
    # next to binomial rows with counts in the thousands); retry without it, then with shorter steps
    for extra in (dict(), dict(equilibrate_enable=False), dict(max_step_fraction=0.9)):
        try:
            pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-10, tol_feas=1e-10, **extra)
            break
        except cp.error.SolverError:
            if extra.get("max_step_fraction"):
                raise
    return float(pr.value) + const, np.asarray(f.value)


def synthetic(seed, k=6, n=30, depth=(20, 80), vaf_hi=False):
    """A random instance with one segment, state fractions and integer reads; `vaf_hi`: rows whose reads put their VAF
    near 1 (variant-only rows and rows with a few reference reads)."""
    g = np.random.default_rng(seed)
    parent = [-1] + [int(g.integers(0, x)) for x in range(1, k)]
    states = [(1, 1)] + [(1, 1) if g.random() < 0.6 else (2, 1) for _ in range(1, k)]
    kids = [[z for z in range(k) if parent[z] == y] for y in range(k)]
    mult = np.zeros((n, k), int)
    for i in range(n):
        stack = [int(g.integers(1, k))]
        while stack:
            y = stack.pop(); mult[i, y] = 1 + int(states[y] == (2, 1) and g.random() < 0.3); stack += kids[y]
    d = np.round(g.uniform(*depth, n))
    v = np.round(d * g.uniform(0.05, 0.6, n))
    if vaf_hi:
        v[: n // 3] = d[: n // 3]
        v[n // 3: n // 2] = d[n // 3: n // 2] - np.round(g.uniform(1, 3, n // 2 - n // 3))
    return dict(parent=parent, states=[states], multiplicity=mult, segment=np.zeros(n, int), variant=v, total=d,
                state_fractions=[[(1, 1, 0.55), (2, 1, 0.45)]], mean_copy_number=[1.2], segment_weight=[20.0])


def rounded(kw):
    """A stored instance with integer reads (the reference needs them on beta-binomial rows)."""
    kw = dict(kw)
    v = np.round(np.asarray(kw["variant"], float)); d = np.maximum(np.round(np.asarray(kw["total"], float)), v)
    kw["variant"], kw["total"] = v, d
    return kw


def json_kwargs(case):
    return rounded(case["kwargs"]), [(int(x), float(t), float(w)) for x, t, w in case["node_penalty"]]


def snv_precision(kw, s):
    """Precision s on the SNV rows of a stored decifer2 instance, +inf on its BAF and depth rows (the last two)."""
    n = len(kw["variant"])
    return np.r_[np.full(n - 2, s), INF, INF]


INSTANCES = [(f"json-{i}",) + json_kwargs(c) for i, c in enumerate(CASES) if c["name"].startswith("decifer2")] + [
    (f"synthetic-{q}", synthetic(q, vaf_hi=q % 2 == 1), []) for q in range(4)
] + [(f"synthetic-pen-{q}", synthetic(10 + q, vaf_hi=True), [(1, 0.8, 1e4), (2, 0.4, 1e4)]) for q in range(2)]


def check(r, ref, kw, pen, s, e=None, tau=None):
    lb, L = r["lower_bound"], r["loss"]
    assert np.isfinite(lb) and np.isfinite(L)
    assert lb <= ref + atol(ref), f"lower bound {lb} above the optimum {ref}"
    assert abs(objective(kw, pen, np.asarray(r["frequencies"]), s, e, tau if tau is not None else e) - L) <= 1e-7 * max(1.0, abs(L))
    if r["converged"]:
        assert L - lb <= EPS * (1 + 1e-9)
        assert L <= ref + EPS + atol(ref), f"converged at {L}, above the optimum {ref}"


def vafs(kw, f):
    _, E = event_rows(kw)
    return E @ np.asarray(f) / np.asarray(kw["mean_copy_number"])[np.asarray(kw["segment"])]


@pytest.mark.parametrize("s", [8.0, 120.0])
@pytest.mark.parametrize("inst", INSTANCES, ids=lambda x: x[0])
def test_matches_reference(inst, s):
    name, kw, pen = inst
    prec = snv_precision(kw, s) if name.startswith("json") else s
    r = fastppm.regress_copy_number(**kw, node_penalty=pen, eps=EPS, precision=prec)
    ref, f = reference(kw, pen, prec)
    assert r["converged"]
    check(r, ref, kw, pen, prec)
    # the VAFs of the rows with reads (unique: the loss is strictly convex in them) and, on the synthetic instances,
    # the frequencies
    has = np.asarray(kw["total"]) > 0
    assert np.allclose(vafs(kw, r["frequencies"])[has], vafs(kw, f)[has], atol=2e-3)
    if name.startswith("synthetic"):
        assert np.allclose(r["frequencies"], f, atol=2e-3)


@pytest.mark.parametrize("e", [1e-3, 2e-2])
@pytest.mark.parametrize("inst", INSTANCES[:3] + INSTANCES[-3:], ids=lambda x: x[0])
def test_matches_reference_with_error_rate(inst, e):
    """The beta-binomial loss of e + (1 - 2e) y / hat c with its tangent continuation below e."""
    name, kw, pen = inst
    prec = snv_precision(kw, 40.0) if name.startswith("json") else 40.0
    r = fastppm.regress_copy_number(**kw, node_penalty=pen, eps=EPS, precision=prec, error_rate=e)
    ref, _ = reference(kw, pen, prec, e)
    assert r["converged"]
    check(r, ref, kw, pen, prec, e)


# --- the sentinel and the binomial limit -------------------------------------------------------------------------------


def test_sentinel_is_bit_identical():
    for q in range(3):
        kw = synthetic(30 + q, vaf_hi=True)
        n = len(kw["variant"])
        for extra in (dict(), dict(node_penalty=[(1, 0.5, 1e3)]), dict(node_penalty=[(1, 0.5, 1e3)], exact_pins=True),
                      dict(error_rate=2e-3), dict(error_rate=2e-3, node_penalty=[(1, 0.5, 1e3)], exact_pins=True)):
            a = fastppm.regress_copy_number(**kw, eps=EPS, **extra)
            for prec in (None, INF, [INF] * n, np.full(n, INF)):
                b = fastppm.regress_copy_number(**kw, eps=EPS, precision=prec, **extra)
                for key in ("frequencies", "loss", "lower_bound", "iterations"):
                    assert a[key] == b[key]


def test_large_precision_tends_to_binomial():
    kw = synthetic(5)
    r0 = fastppm.regress_copy_number(**kw, eps=1e-8)
    gaps = []
    for s in (1e2, 1e4, 1e6, 1e9):
        r = fastppm.regress_copy_number(**kw, eps=1e-8, precision=s)
        assert r["converged"]
        gaps.append((abs(r["loss"] - r0["loss"]), np.max(np.abs(np.asarray(r["frequencies"]) - r0["frequencies"]))))
    assert all(b[0] < a[0] for a, b in zip(gaps, gaps[1:]))
    assert gaps[-1][0] <= 1e-5 and gaps[-1][1] <= 1e-4


def test_numpy_scalars():
    """precision and error_rate accept NumPy scalars (float32, int64) and 0-d arrays like Python numbers."""
    kw = synthetic(72)
    a = fastppm.regress_copy_number(**kw, eps=EPS, precision=30.0, error_rate=float(np.float32(1e-3)))
    for prec in (np.float32(30.0), np.int64(30), np.array(30.0), np.float64(30.0)):
        for er in (np.float32(1e-3), np.array(np.float32(1e-3))):
            b = fastppm.regress_copy_number(**kw, eps=EPS, precision=prec, error_rate=er)
            for key in ("frequencies", "loss", "lower_bound", "iterations"):
                assert a[key] == b[key]
    z = fastppm.regress_copy_number(**kw, eps=EPS)
    for zero in (np.float32(0.0), np.int64(0), np.array(0.0)):
        assert fastppm.regress_copy_number(**kw, eps=EPS, error_rate=zero)["frequencies"] == z["frequencies"]
    for inf in (np.float64(INF), np.array(INF)):
        assert fastppm.regress_copy_number(**kw, eps=EPS, precision=inf)["frequencies"] == z["frequencies"]
    tg = np.array([[0.6, 0.5, 0.55], [0.3, 0.2, 0.4]])
    r1 = fastppm.regress_copy_number_pinned(pinned_trees(3, 35.0), tg, eps=1e-4)
    r2 = fastppm.regress_copy_number_pinned(pinned_trees(3, np.float32(35.0)), tg, eps=1e-4)
    for x, y in zip(r1["frequencies"], r2["frequencies"]):
        assert np.array_equal(x, y)


BASELINE = os.environ.get("FASTPPM_BASELINE")


@pytest.mark.skipif(not BASELINE, reason="FASTPPM_BASELINE (the src directory of a build of 49abd87) not set")
def test_sentinel_matches_the_baseline_build():
    """precision +inf (and no precision) gives the results of the build before this change (49abd87), bit for bit:
    the same solves in a subprocess with the baseline module."""
    script = r"""
import json, sys, numpy as np, fastppm
out = []
for kw, extra in json.loads(sys.stdin.read()):
    r = fastppm.regress_copy_number(**kw, **extra)
    out.append([list(map(float, r["frequencies"])), r["loss"], r["lower_bound"], r["iterations"]])
print(json.dumps(out))
"""
    jobs = []
    for q in range(10):
        kw = synthetic(80 + q, vaf_hi=q % 2 == 1)
        kw = {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in kw.items()}
        for extra in (dict(eps=EPS), dict(eps=EPS, error_rate=1e-3),
                      dict(eps=EPS, node_penalty=[[1, 0.5, 1e3]], exact_pins=True)):
            jobs.append((kw, extra))
    env = dict(os.environ, PYTHONPATH=BASELINE)
    res = subprocess.run([sys.executable, "-c", script], input=json.dumps(jobs), capture_output=True, text=True,
                         env=env, check=True)
    base = json.loads(res.stdout)
    for (kw, extra), (f, L, lb, it) in zip(jobs, base):
        for prec in ({}, dict(precision=INF), dict(precision=[INF] * len(kw["variant"]))):
            r = fastppm.regress_copy_number(**kw, **extra, **prec)
            assert list(map(float, r["frequencies"])) == f and r["loss"] == L and r["lower_bound"] == lb
            assert r["iterations"] == it


def test_validation():
    kw = synthetic(71)
    n = len(kw["variant"])
    for bad in (0.0, -1.0, float("nan"), [50.0, 50.0], [50.0] * (n - 1) + [0.0]):
        with pytest.raises(ValueError):
            fastppm.regress_copy_number(**kw, precision=bad)


# --- per-row precision, depth/BAF rows at the sentinel, the read-error rate --------------------------------------------


def test_per_row_precision():
    """Rows at +inf keep the binomial loss and its domain next to beta-binomial rows."""
    kw = synthetic(3)
    n = len(kw["variant"])
    prec = np.where(np.arange(n) % 3 == 0, INF, 25.0)
    r = fastppm.regress_copy_number(**kw, eps=EPS, precision=list(prec))
    ref, _ = reference(kw, [], prec)
    assert r["converged"]
    check(r, ref, kw, [], prec)
    y = vafs(kw, r["frequencies"])
    assert np.all(y[~np.isfinite(prec)] <= 1 + 1e-12) and np.all(y[~np.isfinite(prec)] >= -1e-12)
    # different precisions per row
    prec2 = np.exp(np.random.default_rng(0).uniform(np.log(3.0), np.log(3e3), n))
    r2 = fastppm.regress_copy_number(**kw, eps=EPS, precision=prec2)
    ref2, _ = reference(kw, [], prec2)
    assert r2["converged"]
    check(r2, ref2, kw, [], prec2)


def depth_baf_like(seed, loh=True):
    """A segment as decifer2's depth/BAF loss builds it: SNV rows, a BAF row (multiplicity b_v, mean copy number c)
    and a depth row (multiplicity a_v + b_v, variant n/2 of n, in a twin segment with mean copy number 2 D_hat), no
    state fractions; integer reads. With `loh` the tree is (1, 1) -> (0, 1) and c, D_hat are just below 1, so pins
    that put all mass on the LOH clone force B / c > 1 and D / (2 D_hat) > 1/2; without it c, D_hat are above 1, so
    every row is finite somewhere without tangent points."""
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
    d = np.round(g.uniform(30, 60, n)); v = np.round(d * g.uniform(0.2, 0.95, n))
    c, dh, nD = (0.97, 0.98, 400.0) if loh else (1.05, 1.1, 400.0)
    kw = dict(parent=parent, states=[st, st], multiplicity=np.vstack([mult, b, ab]).astype(np.int32),
              segment=np.r_[np.zeros(n + 1, int), 1], variant=np.r_[v, 279.0, nD / 2],
              total=np.r_[d, 300.0, nD], state_fractions=[[], []], mean_copy_number=[c, 2 * dh],
              segment_weight=[1e-12, 1e-12])
    return kw, nD


def row_params(kw, nD, e, s):
    """decifer2's rows under the read-error rate e: SNV and BAF rows rate and tangent point e, the depth row rate 0
    and tangent point 1 / (2 (n_D + 1)); precision s on the SNV rows, +inf on the BAF and depth rows."""
    n = len(kw["variant"])
    er = np.r_[np.full(n - 1, e), 0.0]
    tau = np.r_[np.full(n - 1, e), 0.5 / (nD + 1.0)]
    prec = np.r_[np.full(n - 2, s), INF, INF]
    return er, tau, prec


@pytest.mark.parametrize("e", [0.0, 1e-3])
@pytest.mark.parametrize("seed", range(3))
def test_depth_baf_rows_at_the_sentinel(seed, e):
    kw, nD = depth_baf_like(seed, loh=False)
    er, tau, prec = row_params(kw, nD, e, 30.0)
    if e == 0:
        er, tau = np.zeros_like(er), np.r_[np.zeros(len(er) - 1), tau[-1]]
    r = fastppm.regress_copy_number(**kw, eps=EPS, error_rate=list(er), error_threshold=list(tau), precision=list(prec))
    ref, _ = reference(kw, [], prec, er, tau)
    assert r["converged"]
    check(r, ref, kw, [], prec, er, tau)
    # the BAF and depth rows keep exactly their loss: same solve with their loss and without the SNV rows' precision
    # differs, and the rows' own terms are those of the read-error loss
    r0 = fastppm.regress_copy_number(**kw, eps=EPS, error_rate=list(er), error_threshold=list(tau))
    assert r0["loss"] != r["loss"]


# --- exact pins, the lower bound, batched solves, the consensus ---------------------------------------------------------


@pytest.mark.parametrize("pins", [[(1, 1.0), (2, 0.4)], [(1, 0.0)], [(1, 0.5), (2, 0.5)]])
def test_exact_pins(pins):
    """Pins that make the BAF or depth row infinite without tangent points: infeasible with tau = 0 on them, feasible
    and optimal with tau > 0, the pins hold exactly; the SNV rows are beta-binomial."""
    kw, nD = depth_baf_like(7)
    er, tau, prec = row_params(kw, nD, 1e-3, 30.0)
    pen = [(x, t, 1.0) for x, t in pins]
    r0 = fastppm.regress_copy_number(**kw, eps=EPS, node_penalty=pen, exact_pins=True, error_rate=list(np.r_[er[:-2], 0, 0]),
                                     error_threshold=list(np.r_[tau[:-2], 0, 0]), precision=list(prec))
    assert r0["pins_infeasible"]
    r = fastppm.regress_copy_number(**kw, eps=EPS, node_penalty=pen, exact_pins=True, error_rate=list(er),
                                    error_threshold=list(tau), precision=list(prec))
    assert not r["pins_infeasible"] and r["converged"]
    f = np.asarray(r["frequencies"])
    assert all(abs(f[x] - t) <= 1e-12 for x, t in pins)
    ref, _ = reference(kw, [], prec, er, tau, pins)
    check(r, ref, kw, [], prec, er, tau)


def test_exact_pins_where_the_vaf_domain_binds():
    """Exact pins that force the VAF of a beta-binomial row with reference reads above 1: infeasible with tau = 0 (the
    binomial domain), feasible and optimal with a positive error rate."""
    kw = dict(parent=[-1, 0, 1, 1], states=[[(1, 1), (1, 1), (1, 1), (2, 1)]],
              multiplicity=np.array([[0, 1, 1, 1], [0, 0, 1, 0], [0, 0, 0, 1], [0, 1, 1, 2]]),
              segment=np.zeros(4, int), variant=np.array([49.0, 20.0, 9.0, 60.0]), total=np.array([50.0, 60.0, 40.0, 61.0]),
              state_fractions=[[(1, 1, 0.7), (2, 1, 0.3)]], mean_copy_number=[1.0], segment_weight=[10.0])
    pins = [(1, 1.0), (2, 0.6), (3, 0.3)]  # row 3 has y = 1 + f_3 > hat c = 1
    pen = [(x, t, 1e7) for x, t in pins]
    r0 = fastppm.regress_copy_number(**kw, eps=EPS, node_penalty=pen, exact_pins=True, precision=20.0)
    assert r0["pins_infeasible"]
    for e in (1e-3, 1e-2):
        r = fastppm.regress_copy_number(**kw, eps=EPS, node_penalty=pen, exact_pins=True, error_rate=e, precision=20.0)
        assert not r["pins_infeasible"] and r["converged"]
        f = np.asarray(r["frequencies"])
        assert all(abs(f[x] - t) <= 1e-12 for x, t in pins)
        ref, _ = reference(kw, [], 20.0, e, pins=pins)
        check(r, ref, kw, [], 20.0, e)


@pytest.mark.parametrize("e", [0.0, 1e-3])
@pytest.mark.parametrize("seed", range(3))
def test_exact_pins_match_reference(seed, e):
    kw = synthetic(20 + seed)
    free = fastppm.regress_copy_number(**kw, eps=EPS, precision=60.0, error_rate=e)
    f = np.asarray(free["frequencies"])
    pins = [(1, float(f[1]) * 1.05 if f[1] * 1.05 <= 1 else float(f[1])), (2, float(f[2]) * 0.9)]
    try:
        ref, _ = reference(kw, [], 60.0, e, pins=pins)
    except cp.error.SolverError:
        pytest.skip("reference failed")
    if not np.isfinite(ref):
        pytest.skip("pins infeasible for the sum condition")
    r = fastppm.regress_copy_number(**kw, eps=EPS, node_penalty=[(x, t, 1.0) for x, t in pins], exact_pins=True,
                                    precision=60.0, error_rate=e)
    assert not r["pins_infeasible"] and r["converged"]
    check(r, ref, kw, [], 60.0, e)


def test_lower_bound_is_valid_along_the_run():
    """Every certificate of an unconverged run is below the optimum (h_i minimized numerically)."""
    kw = synthetic(11, vaf_hi=True)
    ref, _ = reference(kw, [], 15.0)
    for it in (10, 20, 40, 80):
        r = fastppm.regress_copy_number(**kw, eps=1e-12, precision=15.0, max_iterations=it)
        assert r["lower_bound"] <= ref + 1e-7 * max(1.0, abs(ref))
        assert r["loss"] >= ref - 1e-7 * max(1.0, abs(ref))


def pinned_trees(P=3, prec=None, e=0.0):
    trees = []
    for q in range(3):
        kw = synthetic(40 + q, vaf_hi=True)
        g = np.random.default_rng(q)
        t = dict(parent=np.array(kw["parent"], np.int32), states=kw["states"][0],
                 multiplicity=kw["multiplicity"].astype(np.int32),
                 variant=kw["variant"][:, None] * g.uniform(0.8, 1.0, (1, P)), total=np.tile(kw["total"][:, None], (1, P)),
                 mu_states=[(1, 1), (2, 1)], mu=np.array([[0.55] * P, [0.45] * P]), mean_copy_number=np.full(P, 1.2),
                 weight=20.0, pin_nodes=np.array([1, 2], np.int32))
        if prec is not None:
            t["precision"] = prec
        if e:
            t["error_rate"] = e
        trees.append(t)
    return trees


@pytest.mark.parametrize("exact", [False, True])
@pytest.mark.parametrize("prec", [35.0, [20.0, INF, 400.0]], ids=["one", "per-sample"])
def test_pinned_batch_matches_per_call(prec, exact):
    """regress_copy_number_pinned with precision is the per-call regress_copy_number with precision."""
    P = 3
    tg = np.array([[0.6, 0.5, 0.55], [0.3, 0.2, 0.4]])
    e = 1e-3 if exact else 0.0
    trees = pinned_trees(P, prec, e)
    r = fastppm.regress_copy_number_pinned(trees, tg, pin_weight=1e7, eps=1e-4, exact_pins=exact,
                                           exact_max_iterations=100000)
    sp = np.broadcast_to(np.asarray(prec, float), (P,))
    for i, t in enumerate(trees):
        for p in range(P):
            kw = dict(parent=list(t["parent"]), states=[t["states"]], multiplicity=t["multiplicity"],
                      segment=np.zeros(len(t["variant"]), int), variant=t["variant"][:, p], total=t["total"][:, p],
                      state_fractions=[[(1, 1, 0.55), (2, 1, 0.45)]], mean_copy_number=[1.2], segment_weight=[20.0])
            one = fastppm.regress_copy_number(**kw, eps=1e-4, node_penalty=[(1, tg[0, p], 1e7), (2, tg[1, p], 1e7)],
                                              exact_pins=exact, error_rate=e, precision=float(sp[p]))
            assert np.array_equal(np.asarray(one["frequencies"]), r["frequencies"][i][:, p])
            if exact:
                assert r["fallback"][i, p] == 0
    # +inf everywhere is the binomial batch, bit for bit
    a = fastppm.regress_copy_number_pinned(pinned_trees(P), tg, eps=1e-4)
    b = fastppm.regress_copy_number_pinned(pinned_trees(P, [INF] * P), tg, eps=1e-4)
    for x, y in zip(a["frequencies"], b["frequencies"]):
        assert np.array_equal(x, y)
    with pytest.raises(ValueError):
        fastppm.regress_copy_number_pinned(pinned_trees(P, [1.0, 2.0]), tg, eps=1e-4)


def test_consensus_carries_per_row_precision():
    """A per-row precision vector in a consensus instance: depth/BAF-like rows at +inf next to beta-binomial SNV
    rows, converging to the instance's own optimum."""
    kw, nD = depth_baf_like(4, loh=False)
    er, tau, prec = row_params(kw, nD, 1e-3, 25.0)
    inst = dict(kw, error_rate=list(er), error_threshold=list(tau), precision=list(prec))
    a = fastppm.regress_copy_number_consensus([inst], [[1, 2]], 1e3, eps_floor=1e-7, eps_abs=1e-9, eps_rel=1e-7,
                                              max_iter=2000)
    ref, f = reference(kw, [], prec, er, tau)
    assert np.allclose(a["z"], f[[1, 2]], atol=2e-3)
    b = fastppm.regress_copy_number_consensus([dict(kw, error_rate=list(er), error_threshold=list(tau))], [[1, 2]], 1e3,
                                              eps_floor=1e-7, eps_abs=1e-9, eps_rel=1e-7, max_iter=2000)
    assert not np.allclose(a["z"], b["z"], atol=1e-6)


def test_consensus_carries_the_precision():
    """A one-segment consensus converges to the instance's own optimum under the beta-binomial loss."""
    kw = synthetic(50, vaf_hi=True)
    inst = dict(kw, precision=12.0)
    r = fastppm.regress_copy_number_consensus([inst], [[1, 2]], 1e3, eps_floor=1e-7, eps_abs=1e-9, eps_rel=1e-7,
                                               max_iter=2000)
    ref, f = reference(kw, [], 12.0)
    assert np.allclose(r["z"], f[[1, 2]], atol=2e-3)
    r0 = fastppm.regress_copy_number_consensus([kw], [[1, 2]], 1e3, eps_floor=1e-7, eps_abs=1e-9, eps_rel=1e-7,
                                                max_iter=2000)
    assert not np.allclose(r0["z"], r["z"], atol=1e-6)
    rinf = fastppm.regress_copy_number_consensus([dict(kw, precision=INF)], [[1, 2]], 1e3, eps_floor=1e-7, eps_abs=1e-9,
                                                  eps_rel=1e-7, max_iter=2000)
    assert np.array_equal(rinf["z"], r0["z"])
