"""Regression tests: fastppm-CN (regress_copy_number) returns points that satisfy the sum condition.

Run from the repository root with the python module of a build on the path:

    PYTHONPATH=build/src python -m pytest -q tests

Issue #4: with node_penalty targets that violate the sum condition (and, in the real case, with exact pins), the
solver returned negative usages, a root frequency of 3 or NaN, with converged true. The cause was the tree solver
of the f-update with a fixed root frequency, which solved for the root's multiplier through the root's own weight;
when that weight is tiny next to the weights below it, every digit was lost.
"""
import numpy as np
import pytest

fastppm = pytest.importorskip("fastppm")

try:
    import cvxpy as cp
except ImportError:  # the reference comparisons are skipped, visibly; the feasibility tests still run
    cp = None
needs_cvxpy = pytest.mark.skipif(cp is None, reason="cvxpy (Clarabel) is needed for the reference optimum")

TOL = 1e-9


def ancestors_matrix(parent):
    """A[v, w] = 1 if v is an ancestor-or-self of w (f = A u)."""
    k = len(parent)
    A = np.zeros((k, k))
    for w in range(k):
        v = w
        while v >= 0:
            A[v, w] = 1.0
            v = parent[v]
    return A


def assert_feasible(r, parent):
    f = np.asarray(r["frequencies"], float)
    u = np.asarray(r["usages"], float)
    assert np.isfinite(f).all() and np.isfinite(u).all()
    root = parent.index(-1)
    assert abs(f[root] - 1.0) <= TOL
    assert u.min() >= -TOL, f"usage {u.min()}"
    assert np.allclose(ancestors_matrix(parent) @ u, f, atol=TOL)


def penalty_reference(parent, targets, weights):
    """min sum_j w_j (f_{v_j} - t_j)^2 over the frequencies of the tree (Clarabel)."""
    A = ancestors_matrix(parent)
    u = cp.Variable(len(parent), nonneg=True)
    f = A @ u
    obj = sum(w * cp.square(f[v] - t) for v, t, w in zip(range(1, len(parent)), targets, weights))
    prob = cp.Problem(cp.Minimize(obj), [cp.sum(u) == 1])
    prob.solve(solver="CLARABEL")
    return prob.value


def rowless(parent, targets, weights, **kw):
    """The projection of node targets onto the frequencies of the tree: no SNV rows, one segment of one state."""
    k = len(parent)
    return fastppm.regress_copy_number(
        parent=parent, states=[[(1, 1)] * k], multiplicity=np.zeros((0, k), np.int32),
        segment=np.zeros(0, np.int32), variant=np.zeros(0), total=np.zeros(0), state_fractions=[[]],
        mean_copy_number=[2.0], segment_weight=[1e-12],
        node_penalty=[(c + 1, float(targets[c]), float(weights[c])) for c in range(k - 1)], **kw)


# --- issue 4, minimal case -------------------------------------------------------------------------------------------

MIN_PARENT, MIN_TARGETS, MIN_WEIGHTS = [-1, 0, 1, 1], [0.999, 0.9976, 1.0], [10598.0, 1109.0, 828.0]


def issue4_minimal(rows):
    m = np.array([[0, 1, 1, 1]], np.int32) if rows else np.zeros((0, 4), np.int32)
    return fastppm.regress_copy_number(
        parent=MIN_PARENT, states=[[(1, 1)] * 4], multiplicity=m, segment=np.zeros(len(m), np.int32),
        variant=np.full(len(m), 50.0), total=np.full(len(m), 100.0), state_fractions=[[]],
        mean_copy_number=[2.0], segment_weight=[1e-12], eps=1e-9, max_iterations=2000,
        node_penalty=[(c + 1, MIN_TARGETS[c], MIN_WEIGHTS[c]) for c in range(3)])


@pytest.mark.parametrize("rows", [0, 1])
def test_issue4_minimal(rows):
    r = issue4_minimal(rows)
    assert r["converged"]
    assert_feasible(r, MIN_PARENT)
    assert r["lower_bound"] <= r["loss"] + 1e-9


@needs_cvxpy
def test_issue4_minimal_reference():
    r = issue4_minimal(0)
    assert r["loss"] == pytest.approx(penalty_reference(MIN_PARENT, MIN_TARGETS, MIN_WEIGHTS) + 1e-12, rel=1e-7)


# --- issue 4, row-less projections that gave a root frequency of 3 and NaN -------------------------------------------

F = [[0.9877666686542926, 0.9975417073659615, 0.9990255411068482, 0.9916514295013853, 0.9950440306635985, 0.9956310688313472, 0.9996730489759881, 0.9941030179999439, 0.9933429747790535, 0.9976633696278538, 0.9979791074712366, 0.9984908388767733, 0.993372511554167, 0.997396591718339],
     [0.9859033048957274, 0.9962905619641522, 0.9975535068154907, 0.9904283012851738, 0.9941408422789441, 0.9954598454688182, 0.9994894848279505, 0.9940602544900892, 0.9932564535584493, 0.9974666442929608, 0.9978392939925584, 0.9977788571176552, 0.9931949539149749, 0.9968883269905013],
     [0.9577814690506973, 0.9999960405813056, 0.9999960165060866, 0.9015754900700788, 0.9951292042065739, 0.8859693503793725, 0.5148585615520603, 0.9999960791996169, 1.0, 0.9999960239465524, 0.9999960027262853, 1.0, 1.0, 0.9999960519519018]]
SE = [[0.006798102735276272, 0.007595322646495856, 0.006868742063194102, 0.005658772276142358, 0.0063971673201196795, 0.006070092520503677, 0.007203938247380997, 0.0064562326417650995, 0.00668735678348921, 0.0062781869095870765, 0.006572407723305742, 0.006029122465915341, 0.00625849914090263, 0.006734057908846268],
      [0.02109638508627659, 0.02343158116989551, 0.021235348737778378, 0.0175068315227676, 0.019757340441287637, 0.01882055090956319, 0.0223166990462246, 0.01992159464706813, 0.02058151235997341, 0.01936514632030032, 0.02029218630330001, 0.018607691471392067, 0.019290119820968028, 0.02079374579402007],
      [0.024300552502511168, 0.027082314432740957, 0.024574772071579706, 0.01949429152646764, 0.022644038028128016, 0.021713358781774897, 0.02186722373271769, 0.02330897411562528, 0.024872975120076482, 0.022033131705365375, 0.023016914724485915, 0.022086938248777246, 0.02269013613985719, 0.02432898570417674]]


def issue4_rowless(p, eps):
    parent = [-1, 0, 1, 1]
    t = [F[c][p] for c in range(3)]
    w = [1.0 / SE[c][p] ** 2 for c in range(3)]
    return parent, t, w, rowless(parent, t, w, eps=eps)


@pytest.mark.parametrize("eps", [1.0, 1e-9])
@pytest.mark.parametrize("p", range(14))
def test_issue4_rowless(p, eps):
    parent, t, w, r = issue4_rowless(p, eps)
    assert r["converged"] and r["iterations"] < 100000
    assert_feasible(r, parent)


@needs_cvxpy
@pytest.mark.parametrize("eps", [1.0, 1e-9])
@pytest.mark.parametrize("p", range(14))
def test_issue4_rowless_reference(p, eps):
    parent, t, w, r = issue4_rowless(p, eps)
    assert r["loss"] <= penalty_reference(parent, t, w) + 1e-12 + max(eps, 1e-7 * r["loss"])


def random_penalty_projections():
    """Targets anywhere in [-0.5, 1.5], weights over eight orders of magnitude, a negligible weight on the root."""
    rng = np.random.default_rng(4)
    for _ in range(40):
        k = int(rng.integers(2, 8))
        parent = [-1] + [int(rng.integers(0, v)) for v in range(1, k)]
        t = rng.uniform(-0.5, 1.5, k - 1)
        w = 10.0 ** rng.uniform(-3, 5, k - 1)
        yield parent, t, w


def test_random_penalty_projections():
    """Every returned point is feasible, converged or not; a call that reports convergence has a gap within eps."""
    for parent, t, w in random_penalty_projections():
        eps = 1e-7
        r = rowless(parent, t, w, eps=eps, max_iterations=20000)
        assert_feasible(r, parent)
        assert r["lower_bound"] <= r["loss"] + 1e-12
        if r["converged"]:
            assert r["loss"] - r["lower_bound"] <= eps


@needs_cvxpy
def test_random_penalty_projections_reference():
    """Against the optimum: the loss of a feasible point is never below it and the lower bound never above it, at
    any iteration; a call that reports convergence has its loss within eps of it."""
    for parent, t, w in random_penalty_projections():
        ref = penalty_reference(parent, t, w) + 1e-12
        eps = 1e-7 * max(1.0, ref)
        r = rowless(parent, t, w, eps=eps, max_iterations=20000)
        assert_feasible(r, parent)
        tol = 1e-7 * max(1.0, ref)  # the accuracy of the reference
        assert r["loss"] >= ref - tol
        assert r["lower_bound"] <= ref + tol
        if r["converged"]:
            assert r["loss"] <= ref + eps + tol


# --- exact pins: the candidate-scoring call of the DeCiFer-CN client -------------------------------------------------

REAL = dict(
    parent=[-1, 0, 1, 2, 3, 0, 5, 5, 7, 8, 0],
    states=[[(1, 1)] * 9 + [(0, 1), (1, 0)]] * 2,
    multiplicity=np.array([[1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 0], [2, 2, 2, 2, 2, 2, 2, 2, 2, 1, 1]], np.int32),
    segment=np.array([0, 1], np.int32),
    variant=np.array([47.734714725046686, 1914.9413191213835]),
    total=np.array([14252.44055468067, 3829.882638242767]),
    state_fractions=[[], []],
    mean_copy_number=[1.0030350394344736, 1.9885263281882093],
    segment_weight=[1e-12, 1e-12],
    eps=1e-06,
    max_iterations=1000,
    node_penalty=[(1, 0.9992333800568077, 1.0), (2, 0.9991612854069737, 1.0), (5, 0.0007666199431921669, 1.0),
                  (3, 0.997545137332164, 1.0), (6, 2.514823052014647e-06, 1.0), (4, 0.9974091739733789, 1.0),
                  (7, 0.0007641051201401522, 1.0), (8, 0.0007641051201401522, 1.0)],
    exact_pins=True,
)


def test_exact_pins_infinite_loss_everywhere():
    """The pins leave clones 9 and 10 a total frequency of at most 7.6e-4, but the second row has VAF
    (2 - f_9 - f_10) / 1.9885 and reference reads, so it needs f_9 + f_10 > 0.0115: the loss is infinite at every
    point that keeps the pins. The solver returned f_9 = 0.0122 above its pinned parent (usage -0.0115)."""
    r = fastppm.regress_copy_number(**REAL)
    assert r["pins_infeasible"] and not r["converged"]


def exact_reference(kw):
    """The optimum of the feasible variant by enumeration: with these pins the only free frequency is f_9 in
    [0, f_8] (the root's component has mass 1 - f_1 - f_5 < 1e-9, which the solver fixes at 0, so f_10 = 0, and
    clone 6 is a pinned leaf). The 1e-12-weighted state rows are left out."""
    pins = {v: t for v, t, w in kw["node_penalty"]}
    m = np.asarray(kw["multiplicity"], float)
    best = np.inf
    for f9 in np.linspace(0.0, pins[8], 20001):
        f = np.zeros(len(kw["parent"]))
        f[0] = 1.0
        for v, t in pins.items():
            f[v] = t
        f[9] = f9
        u = f - np.array([sum(f[w] for w in range(len(f)) if kw["parent"][w] == v) for v in range(len(f))])
        loss = 0.0
        for i in range(len(m)):
            p = m[i] @ u / kw["mean_copy_number"][kw["segment"][i]]
            v, d = kw["variant"][i], kw["total"][i]
            loss += -v * np.log(p) - (d - v) * np.log1p(-p)
        best = min(best, loss)
    return best


def test_exact_pins_feasible_variant():
    """The same call with a second-row denominator that the pins can reach (f_9 + f_10 > 5e-4): the free clone 9
    sits under clone 8 (pinned at 7.6e-4, a component whose head has damping 1 next to rows of curvature ~1e4)."""
    kw = dict(REAL, mean_copy_number=[1.0030350394344736, 1.9995], max_iterations=100000)
    r = fastppm.regress_copy_number(**kw)
    assert not r["pins_infeasible"] and r["converged"]
    assert_feasible(r, kw["parent"])
    f = np.asarray(r["frequencies"])
    for v, t, w in kw["node_penalty"]:
        assert f[v] == pytest.approx(t, abs=1e-9)
    ref = exact_reference(kw)
    assert r["loss"] <= ref + kw["eps"]
    assert r["lower_bound"] <= ref + 1e-9 * ref


def test_exact_pins_infeasible_tree():
    """Pins jointly infeasible with the tree (clone 2 pinned above its pinned parent 1) set pins_infeasible."""
    pins = [(v, 0.9995 if v == 2 else t, w) for v, t, w in REAL["node_penalty"]]
    r = fastppm.regress_copy_number(**dict(REAL, node_penalty=pins))
    assert r["pins_infeasible"] and not r["converged"]
