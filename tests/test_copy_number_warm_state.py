"""Warm state and merged rows of fastppm-CN (`initial_state`, `return_state`, `row_snvs`).

Run from the repository root with the python module of a build on the path:

    PYTHONPATH=build/src python -m pytest -q tests

A state returned by one run (frequencies, unscaled multipliers, y-update starts) continues it in the next run, so
2 x 20 iterations equal 40 (Anderson off, so the state is complete); only the start changes, never the optimum.
Rows that sum the reads of SNVs with the same segment and multiplicities have the same loss as a function of f
under the binomial and read-error losses; `row_snvs` only sets the resolution of the warm start's VAF clip.
"""
import numpy as np
import pytest

fastppm = pytest.importorskip("fastppm")
from test_copy_number_read_error import synthetic  # noqa: E402

EPS = 1e-5
RATES = [0.0, 1e-3]


def kwargs(seed, vaf_hi=False):
    kw = synthetic(seed, vaf_hi=vaf_hi)
    kw["multiplicity"] = np.ascontiguousarray(kw["multiplicity"], dtype=np.int32)
    return kw


@pytest.mark.parametrize("e", RATES)
@pytest.mark.parametrize("seed", range(4))
def test_round_trip(seed, e):
    kw = kwargs(seed, vaf_hi=seed % 2 == 1)
    common = dict(eps=1e-12, anderson_memory=0, return_state=True, error_rate=e)
    full = fastppm.regress_copy_number(max_iterations=40, **kw, **common)
    half = fastppm.regress_copy_number(max_iterations=20, **kw, **common)
    rest = fastppm.regress_copy_number(max_iterations=20, initial_state=half["state"], **kw, **common)
    for key in ("frequencies", "multipliers", "prox"):
        x, y = np.asarray(full["state"][key], float), np.asarray(rest["state"][key], float)
        assert x.shape == y.shape
        same = np.isnan(x) == np.isnan(y)
        assert same.all(), key
        assert np.allclose(x[~np.isnan(x)], y[~np.isnan(y)], rtol=1e-7, atol=1e-9), (key, np.nanmax(np.abs(x - y)))
    assert rest["lower_bound"] == pytest.approx(full["lower_bound"], rel=1e-9)


@pytest.mark.parametrize("e", RATES)
def test_nan_multipliers_start_from_frequencies(e):
    kw = kwargs(3, vaf_hi=True)
    half = fastppm.regress_copy_number(max_iterations=20, eps=1e-12, return_state=True, error_rate=e, **kw)
    f = half["state"]["frequencies"]
    nan = [np.nan] * len(half["state"]["multipliers"])
    a = fastppm.regress_copy_number(max_iterations=20, eps=1e-12, error_rate=e,
                                    initial_state=dict(frequencies=f, multipliers=nan), **kw)
    b = fastppm.regress_copy_number(max_iterations=20, eps=1e-12, error_rate=e, initial_state=dict(frequencies=f), **kw)
    assert a["loss"] == b["loss"] and a["lower_bound"] == b["lower_bound"]


@pytest.mark.parametrize("e", RATES)
@pytest.mark.parametrize("seed", range(4))
def test_state_changes_only_the_start(seed, e):
    """Solving to eps from the state of a run on perturbed reads ends at the same optimum."""
    kw = kwargs(seed, vaf_hi=seed % 2 == 1)
    cold = fastppm.regress_copy_number(eps=EPS, error_rate=e, **kw)
    other = dict(kw, variant=np.asarray(kw["variant"]) * 0.7)
    st = fastppm.regress_copy_number(max_iterations=30, eps=1e-12, return_state=True, error_rate=e, **other)["state"]
    warm = fastppm.regress_copy_number(eps=EPS, error_rate=e, initial_state=st, **kw)
    assert warm["lower_bound"] <= cold["loss"] + 1e-9 and cold["lower_bound"] <= warm["loss"] + 1e-9
    assert abs(warm["loss"] - cold["loss"]) <= 2 * EPS + 1e-8 * abs(cold["loss"])


def merged(kw):
    """The rows of kw summed over SNVs with the same multiplicities (one segment), and the SNVs per row."""
    rows = {}
    for i, m in enumerate(map(tuple, kw["multiplicity"])):
        rows.setdefault(m, []).append(i)
    keys = sorted(rows)
    v, d = np.asarray(kw["variant"], float), np.asarray(kw["total"], float)
    out = dict(kw, multiplicity=np.ascontiguousarray(keys, dtype=np.int32), segment=np.zeros(len(keys), int),
               variant=np.array([v[rows[m]].sum() for m in keys]), total=np.array([d[rows[m]].sum() for m in keys]))
    return out, [float(len(rows[m])) for m in keys]


@pytest.mark.parametrize("e", RATES)
@pytest.mark.parametrize("seed", range(6))
def test_merged_rows_same_optimum(seed, e):
    kw = kwargs(seed, vaf_hi=seed % 2 == 1)
    mk, nsnv = merged(kw)
    assert len(nsnv) < len(kw["variant"])
    a = fastppm.regress_copy_number(eps=EPS, error_rate=e, **kw)
    b = fastppm.regress_copy_number(eps=EPS, error_rate=e, row_snvs=nsnv, **mk)
    c = fastppm.regress_copy_number(eps=EPS, error_rate=e, **mk)  # without row_snvs: same problem, other start
    tol = 2 * EPS + 1e-7 * abs(a["loss"])
    assert abs(a["loss"] - b["loss"]) <= tol and abs(b["loss"] - c["loss"]) <= tol
    assert b["lower_bound"] <= a["loss"] + tol and a["lower_bound"] <= b["loss"] + tol


def test_row_snvs_checked():
    kw = kwargs(0)
    with pytest.raises(Exception):
        fastppm.regress_copy_number(eps=EPS, row_snvs=[1.0] * (len(kw["variant"]) - 1), **kw)
    with pytest.raises(Exception):
        fastppm.regress_copy_number(eps=EPS, row_snvs=[0.5] * len(kw["variant"]), **kw)
