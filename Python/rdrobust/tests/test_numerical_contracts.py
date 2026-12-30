import contextlib
import io

import numpy as np
import pytest
from scipy.linalg import fractional_matrix_power

from rdrobust import rdbwselect, rdplot, rdrobust
from rdrobust.datasets import rdrobust_RDsenate
from rdrobust.funs import covs_drop_fun


def senate_covariate_data():
    data = rdrobust_RDsenate()
    return (
        data["vote"],
        data["margin"],
        data[["termshouse", "termssenate", "population"]],
    )


def test_covariate_bandwidths_match_type2_iqr_baseline():
    y, x, covs = senate_covariate_data()
    result = rdbwselect(y, x, covs=covs, vce="hc1")

    np.testing.assert_allclose(
        result.bws.loc["mserd"].to_numpy(dtype=float),
        np.array([17.976890, 17.976890, 28.963712, 28.963712]),
        rtol=1e-7,
        atol=1e-7,
    )


def test_manual_bandwidth_masspoint_counts_match_r_baseline():
    y, x, covs = senate_covariate_data()
    result = rdrobust(y, x, covs=covs, h=[10, 10], b=[20, 20], vce="hc1")

    assert result.N == [491, 617]
    assert result.M == [491, 580]
    assert list(result.N_h) == [215, 181]
    assert list(result.N_b) == [336, 300]


def test_repr_returns_text_without_printing():
    y, x, _ = senate_covariate_data()
    result = rdrobust(y, x)

    stream = io.StringIO()
    with contextlib.redirect_stdout(stream):
        text = repr(result)

    assert stream.getvalue() == ""
    assert "Call: rdrobust" in text
    assert "Sharp RD estimates" in text
def test_bin_edges_stay_attached_to_their_own_bin_when_a_side_has_holes():
    # The left support has a gap in [-0.55, -0.25], so several evenly-spaced
    # left bins come out empty while the right side is fully occupied. Empty
    # bins are dropped from vars_bins, and the surviving rows must keep the
    # edges of the bins they were actually computed from.
    rng = np.random.default_rng(20260813)
    x = np.concatenate([
        rng.uniform(-1, -0.55, 200),
        rng.uniform(-0.25, 0, 200),
        rng.uniform(0, 1, 400),
    ])
    y = 3 + 2 * x + 4 * (x >= 0) + rng.normal(0, 0.3, len(x))

    out = rdplot(y, x, nbins=[12, 12], binselect="es", hide=True)
    vb = out.vars_bins

    # The gap must actually have emptied some left bins, or the test is vacuous.
    assert int((vb.rdplot_mean_x < 0).sum()) < out.J[0]

    # Each bin's mean falls inside that bin, and the reported edges bracket the
    # midpoint that rdplot computed independently.
    assert (vb.rdplot_mean_x >= vb.rdplot_min_bin).all()
    assert (vb.rdplot_mean_x <= vb.rdplot_max_bin).all()
    np.testing.assert_allclose(
        (vb.rdplot_min_bin + vb.rdplot_max_bin) / 2,
        vb.rdplot_mean_bin,
        rtol=0, atol=1e-12,
    )


def test_fuzzy_scalepar_scales_estimates_and_standard_errors_linearly():
    rng = np.random.default_rng(2026)
    n = 600
    x = rng.uniform(-1, 1, n)
    z = rng.normal(0, 1, n)
    u = rng.normal(0, 1, n)
    d = (0.2 + 0.6 * (x >= 0) + 0.3 * z + 0.4 * u + rng.normal(0, 0.2, n) > 0.5).astype(float)
    y = 2 * d + 0.5 * x + 0.4 * z + u + rng.normal(0, 0.5, n)

    for covs in (None, z):
        base = rdrobust(y, x, fuzzy=d, covs=covs, h=0.4, b=0.6)
        for s in (-1.0, 2.0):
            scaled = rdrobust(y, x, fuzzy=d, covs=covs, h=0.4, b=0.6, scalepar=s)
            direct = rdrobust(s * y, x, fuzzy=d, covs=covs, h=0.4, b=0.6, scalepar=1.0)
            np.testing.assert_allclose(
                scaled.coef.to_numpy(dtype=float),
                s * base.coef.to_numpy(dtype=float),
                rtol=1e-10, atol=1e-10,
            )
            np.testing.assert_allclose(
                scaled.se.to_numpy(dtype=float),
                abs(s) * base.se.to_numpy(dtype=float),
                rtol=1e-10, atol=1e-10,
            )
            np.testing.assert_allclose(
                scaled.se.to_numpy(dtype=float),
                direct.se.to_numpy(dtype=float),
                rtol=1e-10, atol=1e-10,
            )
            np.testing.assert_allclose(
                scaled.pv.to_numpy(dtype=float),
                direct.pv.to_numpy(dtype=float),
                rtol=1e-10, atol=1e-10,
            )


def test_rdplot_covariates_with_one_bin_on_either_side():
    rng = np.random.default_rng(22)
    x = rng.uniform(-1, 1, 800)
    z = rng.normal(size=(800, 2))
    y = x + z[:, 0] + rng.normal(size=len(x))
    ref = rdplot(y, x, covs=z, nbins=5, hide=True)
    for bins in (1, [1, 5], [5, 1]):
        adj = rdplot(y, x, covs=z, nbins=bins, hide=True)
        raw = rdplot(y, x, nbins=bins, hide=True)
        means = adj.vars_bins.rdplot_mean_y
        np.testing.assert_allclose(means, raw.vars_bins.rdplot_mean_y)
        np.testing.assert_allclose(adj.vars_poly, ref.vars_poly)
        if bins == 1:
            np.testing.assert_allclose(means, [y[x < 0].mean(), y[x >= 0].mean()])


def cr_by_definition(y, x, g, h, b, p, vce, q=None):
    """CR1 to CR3 standard errors by their definitions, without the package internals.

    An estimate is a sum of a*y, and cluster k enters its variance as
    sum(a*r)**2 over k. CR3: r is the prediction error of the fit without k.
    CR2: r is (I - H_kk)^(-1/2) e_k. CR1: r is e_k, and the sum has a factor for
    the degrees of freedom. The fit is the one that gives the residuals: order p
    and h for the conventional standard error, order q (p + 1 by default) and b
    for the robust one.
    """
    q = p + 1 if q is None else q

    def coefs(R, w):
        return np.linalg.solve(R.T @ (w[:, None]*R), (w[:, None]*R).T)

    def adjusted(y, R, w, j):
        if vce == "cr3":
            return y[j] - R[j] @ (coefs(R[~j], w[~j]) @ y[~j])
        B = coefs(R, w)
        e = y[j] - R[j] @ (B @ y)
        if vce == "cr1":
            return e
        half = fractional_matrix_power(np.eye(j.sum()) - R[j] @ B[:, j], -0.5)
        return half.real @ e

    V = np.zeros(2)
    for side in (x < 0, x >= 0):
        i = side & (np.abs(x) < max(h, b))
        R_q = x[i, None]**np.arange(q + 1)
        R_p = R_q[:, :p + 1]
        w_h, w_b = (np.maximum(1 - np.abs(x[i])/bw, 0) for bw in (h, b))
        a = coefs(R_p, w_h)[0]
        a_bc = a - np.sum(a*R_q[:, p + 1])*coefs(R_q, w_b)[p + 1]
        df = 1
        if vce == "cr1":
            n = np.array([np.sum(w_h > 0), np.sum(i)])
            G = np.array([len(np.unique(g[i][w_h > 0])), len(np.unique(g[i]))])
            df = (n - 1)/(n - 1 - np.array([p, q]))*G/(G - 1)
        for k in np.unique(g[i]):
            j = g[i] == k
            V += df*np.array([np.sum(a[j]*adjusted(y[i], R_p, w_h, j)),
                              np.sum(a_bc[j]*adjusted(y[i], R_q, w_b, j))])**2
    return np.sqrt(V)


def cluster_data():
    rng = np.random.default_rng(7)
    x = rng.uniform(-1, 1, 200)
    y = 1 + 2*x + 0.7*(x >= 0) + rng.normal(size=200)
    return y, x, np.arange(200) % 40


@pytest.mark.filterwarnings("ignore:Only")  # few clusters
@pytest.mark.parametrize("h,b", [(0.6, 0.8), (0.7, 0.7), (0.8, 0.6)])
@pytest.mark.parametrize("vce", ["cr2", "cr3"])
def test_cr2_and_cr3_follow_their_definitions(vce, h, b):
    y, x, cluster = cluster_data()
    bins = np.ceil(8*np.abs(x))  # high leverage next to the cutoff
    for g in (cluster, bins):
        for p in range(3):
            est = rdrobust(y, x, h=h, b=b, p=p, cluster=g, vce=vce)
            np.testing.assert_allclose(est.se.to_numpy(dtype=float).ravel()[[0, 2]],
                                       cr_by_definition(y, x, g, h, b, p, vce), rtol=1e-8)


@pytest.mark.parametrize("b", [0.7, 0.8])
@pytest.mark.parametrize("vce", ["cr1", "cr2", "cr3"])
def test_clustered_standard_errors_follow_their_definitions_with_q_above_p_plus_1(vce, b):
    # With b = h the robust one was that of the fit of order q, another estimate.
    y, x, g = cluster_data()
    t = (np.random.default_rng(8).uniform(size=200) < np.where(x >= 0, 0.85, 0.2)) + 0.0

    def check(se, y):
        np.testing.assert_allclose(se.to_numpy(dtype=float).ravel()[[0, 2]],
                                   cr_by_definition(y, x, g, 0.7, b, p, vce, q=p + 2), rtol=1e-8)

    for p in (0, 1):
        opts = dict(h=0.7, b=b, p=p, q=p + 2, cluster=g, vce=vce)
        check(rdrobust(y, x, **opts).se, y)
        est = rdrobust(y, x, fuzzy=t, **opts)
        check(est.se, (y - est.coef.iloc[0, 0]*t)/est.tau_T.iloc[0, 0])
        check(est.se_T, t)


@pytest.mark.parametrize("p", [1, 2])
@pytest.mark.parametrize("vce", ["cr2", "cr3"])
def test_cr2_and_cr3_do_not_depend_on_the_units_of_x(vce, p):
    y, x, cluster = cluster_data()
    opts = dict(p=p, cluster=cluster, vce=vce)
    for h, b in ((0.6, 0.8), (0.7, 0.7), (0.8, 0.6)):
        se = [rdrobust(y, s*x, h=s*h, b=s*b, **opts).se.to_numpy(dtype=float)
              for s in (1, 1e-4, 1e4)]
        np.testing.assert_allclose(se[1], se[0], rtol=1e-8)
        np.testing.assert_allclose(se[2], se[0], rtol=1e-8)
    bw = [rdbwselect(y, s*x, stdvars=False, **opts).bws.to_numpy(dtype=float)/s for s in (1, 1e4)]
    np.testing.assert_allclose(bw[1], bw[0], rtol=1e-7)


@pytest.mark.filterwarnings("ignore:")
@pytest.mark.parametrize("vce", ["cr2", "cr3"])
def test_cr2_and_cr3_use_a_generalized_inverse_for_a_cluster_with_leverage_1(vce):
    # Without the large cluster of a side, one point is left there (order 1) or
    # the fit of order 2 has too few points.
    rng = np.random.default_rng(4)
    x = np.r_[-rng.uniform(size=30), rng.uniform(size=30)]
    g = np.repeat([1, 2], 30)
    g[[4, 34]] = 3, 4
    y = x + rng.normal(size=60)
    V = np.zeros(2)
    for side in (x < 0, x > 0):
        for p in (1, 2):
            R = x[side, None]**np.arange(p + 1)
            B = np.linalg.solve(R.T @ R, R.T)
            e = y[side] - R @ (B @ y[side])
            for k in np.unique(g[side]):
                j = g[side] == k
                l, U = np.linalg.eigh(np.eye(j.sum()) - R[j] @ B[:, j])
                f = np.where(l < 1e-8, 0, np.maximum(l, 1e-8)**(-0.5 if vce == "cr2" else -1.0))
                V[p - 1] += np.sum(B[0, j]*(U @ (f*(U.T @ e[j]))))**2
    for s in (1, 1e4):
        est = rdrobust(y, s*x, h=s, b=s, cluster=g, kernel="uniform", vce=vce)
        np.testing.assert_allclose(est.se.to_numpy(dtype=float).ravel()[[0, 2]], np.sqrt(V), rtol=1e-8)


@pytest.mark.parametrize(
    "p, q, expected",
    [
        (1, 3, [11.4172968, 11.4172968, 36.6528642, 36.6528642]),
        (2, 4, [13.6639328, 13.6639328, 39.9175881, 39.9175881]),
    ],
)
def test_bandwidths_with_higher_order_bias_match_r(p, q, expected):
    y, x, _ = senate_covariate_data()
    for stdvars in (True, False):
        for unit in (1, 10):
            result = rdbwselect(y, x * unit, p=p, q=q, stdvars=stdvars)
            np.testing.assert_allclose(
                result.bws.loc["mserd"].to_numpy(dtype=float) / unit,
                np.array(expected),
                rtol=1e-7,
            )


@pytest.mark.parametrize(
    "options,expected",
    [
        ({"scale": 0.9}, [14, 32]),  # 13.5 and 31.5
        ({"scale": 1.02}, [15, 36]),  # 15.3 and 35.7
        ({"scale": 0.01}, [1, 1]),
        ({"nbins": [7.5, 12.2]}, [8, 12]),
    ],
)
def test_rdplot_rounds_the_number_of_bins_as_in_r(options, expected):
    # 15 and 35 bins on the Senate data with the default options.
    y, x, _ = senate_covariate_data()
    with contextlib.redirect_stdout(io.StringIO()):
        result = rdplot(y, x, hide=True, **options)
    assert list(result.J) == expected


@pytest.mark.parametrize("binselect,expected", [("es", [1, 9]), ("qs", [1, 16])])
def test_rdplot_uses_one_bin_where_the_outcome_is_constant(binselect, expected):
    y, x, _ = senate_covariate_data()
    with contextlib.redirect_stdout(io.StringIO()):
        result = rdplot(y.mask(x < 0, 50.0), x, binselect=binselect, hide=True)
    assert list(result.J) == expected  # as in R


@pytest.mark.parametrize(
    "binselect,expected",
    [("es", [8, 9]), ("esmvpr", [21, 36]), ("qs", [21, 16]), ("qsmvpr", [29, 50])],
)
def test_rdplot_bins_do_not_depend_on_where_the_scores_are(binselect, expected):
    # Bins on the Senate data from 100-digit arithmetic.
    y, x, _ = senate_covariate_data()
    cases = [(x, 0), (x + 5000, 5000)]
    if binselect in ("qs", "qsmvpr"):
        # Quantile-spaced bins do not use the distance from the scores to the cutoff.
        cases.append((x + 5000 * (x >= 0), 5000))
    for score, c in cases:
        with contextlib.redirect_stdout(io.StringIO()):
            result = rdplot(y, score, c=c, p=1, binselect=binselect, hide=True)
        assert list(result.J) == expected


@pytest.mark.parametrize("dtype, unit", [("int8", 2), ("uint8", 2), ("int16", 2), ("int32", 0.1), ("int64", 0.001)])
def test_rdplot_with_integers_equals_the_plot_with_floats(dtype, unit):
    # Powers of integers overflow, and so does c + h or c - h in the small types.
    y, x, _ = senate_covariate_data()
    y, x = y[y.notna()].round(), (x[y.notna()] / unit).round() + 60
    c = np.dtype(dtype).type(60)
    with contextlib.redirect_stdout(io.StringIO()):
        expected = rdplot(y, x, c=60, h=140 / unit, hide=True)
        result = rdplot(y.astype("int8"), x.astype(dtype), c=c, h=140 / unit, hide=True)
    assert list(result.J) == list(expected.J)
    np.testing.assert_allclose(result.vars_poly, expected.vars_poly, rtol=1e-8)


def test_rdplot_keeps_float32_scores_equal_to_the_cutoff_on_its_right():
    # float32(2.3) is below 2.3: the comparison has to be made in float32.
    x = np.repeat(np.arange(41), 10) / 10
    y = x + (x >= 2.3) + np.tile([-0.1, 0.1], 205)
    with contextlib.redirect_stdout(io.StringIO()):
        result = rdplot(y, x.astype("float32"), c=2.3, hide=True)
    assert list(result.N) == [230, 180]


def test_rdplot_with_float32_scores_and_a_numpy_integer_cutoff():
    # The powers of order 8 overflow in float32, not in float64.
    y, x, _ = senate_covariate_data()
    x = (1000 * x).round()
    with contextlib.redirect_stdout(io.StringIO()):
        expected = rdplot(y, x, p=8, hide=True)
        result = rdplot(y, x.astype("float32"), c=np.int64(0), p=8, hide=True)
    np.testing.assert_allclose(result.vars_poly, expected.vars_poly, rtol=1e-8)


@pytest.mark.parametrize("units", [(1, 1, 1, 1), (1, 1, 1, 1e8), (1e-8, 1, 1e4, 1), (1e-9, 1e-9, 1e-9, 1e-9)])
def test_the_units_of_the_covariates_do_not_matter(units):
    # A covariate was left out, without a message, when another one was tens of
    # millions of times larger. Expected values from 60-digit arithmetic. The three
    # dummies add up to 1 on the left, except far from the cutoff.
    i = np.arange(1, 1001)
    x = (i - 500.5) / 500
    none = (i % 5 == 0) & ((x > 0) | (x < -0.6))
    covs = np.column_stack([(i % 3 == j) & ~none for j in range(3)] + [np.sin(i**2)])
    y = 1 + x + 0.5 * (x >= 0) + covs @ [0.3, 0.5, 0.4, 0.8] + 0.5 * np.cos(i**2 / 3)
    est = rdrobust(y, x, covs=covs * units)
    with contextlib.redirect_stdout(io.StringIO()):
        fit = rdplot(y, x, covs=covs * units, hide=True)
    np.testing.assert_allclose(
        [est.bws.iloc[0, 0], est.coef.iloc[0, 0], est.se.iloc[2, 0], *fit.coef.iloc[0]],
        [0.226690518331, 0.493946438308, 0.129892454751, 1.17845321861, 1.57057689214],
        rtol=1e-9,
    )


@pytest.mark.parametrize("units", [1.0, np.array([1, 1, 100, 100, 100])])
@pytest.mark.parametrize("dtype", ["float64", "float32", "bool"])
def test_the_units_do_not_decide_which_collinear_covariate_is_left_out(units, dtype):
    # Two full sets of dummies. As in R, the last one is left out.
    i = np.arange(1500)
    covs = np.column_stack([i % 2 == j for j in range(2)] + [i % 3 == j for j in range(3)])
    np.testing.assert_array_equal(covs_drop_fun((covs * units).astype(dtype)) > 0, covs[:, :4])
