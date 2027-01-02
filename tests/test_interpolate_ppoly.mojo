"""
Tests for Piecewise Polynomial and Barycentric Interpolation (`scijo.interpolate.ppoly`)
======================================================================================
Compares `PPoly`, `CubicHermiteSpline`, `CubicSpline`, and `BarycentricInterpolator`
against SciPy 1.18.1 (`scipy.interpolate`).
"""

# ===----------------------------------------------------------------------=== #
# Stdlib
# ===----------------------------------------------------------------------=== #
from std.math import abs, cos, isnan, sin
from std.python import Python, PythonObject
from std.testing import assert_almost_equal, assert_true, TestSuite
from std.utils.numerics import nan

# ===----------------------------------------------------------------------=== #
# External
# ===----------------------------------------------------------------------=== #
import numojo as nm
from numojo.core.ndarray import NDArray

# ===----------------------------------------------------------------------=== #
# SciJo
# ===----------------------------------------------------------------------=== #
from scijo.interpolate import (
    BarycentricInterpolator,
    CubicHermiteSpline,
    CubicSpline,
    PPoly,
)


def _to_py_list(arr: NDArray[DType.float64]) raises -> PythonObject:
    var py_list = Python.evaluate("[]")
    for i in range(arr.size):
        _ = py_list.append(Float64(arr.item(i)))
    return py_list


def _to_py_2d_list(arr: NDArray[DType.float64]) raises -> PythonObject:
    var py_rows = Python.evaluate("[]")
    for i in range(arr.shape[0]):
        var row = Python.evaluate("[]")
        for j in range(arr.shape[1]):
            _ = row.append(Float64(arr.item(i, j)))
        _ = py_rows.append(row)
    return py_rows


def test_ppoly_eval_deriv_antideriv() raises:
    var scipy_interp = Python.import_module("scipy.interpolate")
    var np = Python.import_module("numpy")

    # Cubic piecewise polynomial on 3 intervals
    var c = nm.array[nm.f64](
        [
            1.0,
            -0.5,
            0.25,
            -2.0,
            1.0,
            0.5,
            0.5,
            2.0,
            -1.0,
            1.0,
            0.5,
            2.5,
        ],
        [4, 3],
    )
    var x = nm.array[nm.f64]([0.0, 1.5, 3.0, 5.0], [4])

    var pp = PPoly(c, x)
    var py_pp = scipy_interp.PPoly(
        np.array(_to_py_2d_list(c)), np.array(_to_py_list(x))
    )

    var xq = nm.array[nm.f64](
        [-0.5, 0.0, 0.75, 1.5, 2.2, 3.0, 4.1, 5.0, 5.8], [9]
    )
    var py_xq = np.array(_to_py_list(xq))

    # Scalar & array eval for nu = 0, 1, 2, 3, 4
    for nu in range(0, 5):
        var y_mojo = pp(xq, nu=nu)
        var y_py = py_pp(py_xq, nu=nu)
        for i in range(xq.size):
            assert_almost_equal(
                y_mojo.item(i), Float64(py=y_py[i]), atol=1e-12, rtol=1e-12
            )

    # Negative nu delegates to antiderivative(-nu)
    var y_mojo_m1 = pp(xq, nu=-1)
    var y_py_m1 = py_pp.antiderivative(1)(py_xq)
    for i in range(xq.size):
        assert_almost_equal(
            y_mojo_m1.item(i), Float64(py=y_py_m1[i]), atol=1e-12, rtol=1e-12
        )

    assert_almost_equal(
        pp(Scalar[nm.f64](2.2)),
        Float64(py=py_pp(2.2)),
        atol=1e-13,
    )
    assert_true(isnan(pp(nan[nm.f64]())))

    # Extrapolation modes: "false" and "periodic"
    var pp_false = PPoly(c, x, extrapolate="false")
    assert_true(isnan(pp_false(Scalar[nm.f64](-0.1))))
    assert_true(isnan(pp_false(Scalar[nm.f64](5.1))))
    assert_almost_equal(
        pp_false(Scalar[nm.f64](2.2)),
        Float64(py=py_pp(2.2)),
        atol=1e-13,
    )
    assert_true(isnan(pp(Scalar[nm.f64](-0.1), extrapolate="false")))

    var pp_per = PPoly(c, x, extrapolate="periodic")
    var py_pp_per = scipy_interp.PPoly(
        np.array(_to_py_2d_list(c)),
        np.array(_to_py_list(x)),
        extrapolate="periodic",
    )
    var y_per_mojo = pp_per(xq)
    var y_per_py = py_pp_per(py_xq)
    for i in range(xq.size):
        assert_almost_equal(
            y_per_mojo.item(i), Float64(py=y_per_py[i]), atol=1e-12
        )

    # derivative() and antiderivative()
    var d1 = pp.derivative(1)
    var py_d1 = py_pp.derivative(1)
    var a1 = pp.antiderivative(1)
    var py_a1 = py_pp.antiderivative(1)
    for i in range(xq.size):
        assert_almost_equal(
            d1(xq.item(i)), Float64(py=py_d1(Float64(xq.item(i)))), atol=1e-12
        )
        assert_almost_equal(
            a1(xq.item(i)), Float64(py=py_a1(Float64(xq.item(i)))), atol=1e-12
        )

    # High-order derivative >= k returns 0
    var d_high = pp.derivative(5)
    assert_almost_equal(d_high(Scalar[nm.f64](2.0)), 0.0, atol=1e-14)


def test_ppoly_descending_and_integrate() raises:
    var scipy_interp = Python.import_module("scipy.interpolate")
    var np = Python.import_module("numpy")

    var c = nm.array[nm.f64]([1.0, 2.0, 0.0, 1.0], [2, 2])
    var x = nm.array[nm.f64]([0.0, 1.0, 2.0], [3])
    var pp = PPoly(c, x)
    var py_pp = scipy_interp.PPoly(
        np.array(_to_py_2d_list(c)), np.array(_to_py_list(x))
    )

    assert_almost_equal(
        pp.integrate(0.0, 2.0),
        Float64(py=py_pp.integrate(0.0, 2.0)),
        atol=1e-13,
    )
    assert_almost_equal(
        pp.integrate(-1.0, 3.0),
        Float64(py=py_pp.integrate(-1.0, 3.0)),
        atol=1e-13,
    )
    assert_true(isnan(pp.integrate(-1.0, 3.0, extrapolate="false")))
    assert_almost_equal(
        pp.integrate(0.25, 1.75, extrapolate="false"),
        Float64(py=py_pp.integrate(0.25, 1.75, extrapolate=False)),
        atol=1e-13,
    )
    assert_almost_equal(
        pp.integrate(-1.0, 3.0, extrapolate="periodic"),
        Float64(py=py_pp.integrate(-1.0, 3.0, extrapolate="periodic")),
        atol=1e-13,
    )
    assert_almost_equal(
        pp.integrate(2.5, 0.5, extrapolate="periodic"),
        Float64(py=py_pp.integrate(2.5, 0.5, extrapolate="periodic")),
        atol=1e-13,
    )

    # Descending x
    var x_dec = nm.array[nm.f64]([2.0, 1.0, 0.0], [3])
    var pp_dec = PPoly(c, x_dec)
    var py_pp_dec = scipy_interp.PPoly(
        np.array(_to_py_2d_list(c)), np.array(_to_py_list(x_dec))
    )
    assert_almost_equal(
        pp_dec(Scalar[nm.f64](1.5)),
        Float64(py=py_pp_dec(1.5)),
        atol=1e-13,
    )
    assert_almost_equal(
        pp_dec.integrate(0.0, 2.0),
        Float64(py=py_pp_dec.integrate(0.0, 2.0)),
        atol=1e-13,
    )


def test_ppoly_roots() raises:
    var scipy_interp = Python.import_module("scipy.interpolate")
    var np = Python.import_module("numpy")

    # Degree 2: x^2 - 1 on [-2, 2] -> (t + 2)^2 - 4(t + 2) + 3
    var c2 = nm.array[nm.f64]([1.0, -4.0, 3.0], [3, 1])
    var x2 = nm.array[nm.f64]([-2.0, 2.0], [2])
    var pp2 = PPoly(c2, x2)
    var r2 = pp2.roots()
    assert_true(r2.size == 2)
    assert_almost_equal(r2.item(0), -1.0, atol=1e-12)
    assert_almost_equal(r2.item(1), 1.0, atol=1e-12)

    # Degree 4: (t - 0.5)(t - 1.5)(t - 2.5)(t - 3.5) on [0, 4]
    # Expanded around x[0] = 0: t^4 - 8 t^3 + 21.5 t^2 - 22 t + 6.5625
    var c4 = nm.array[nm.f64]([1.0, -8.0, 21.5, -22.0, 6.5625], [5, 1])
    var x4 = nm.array[nm.f64]([0.0, 4.0], [2])
    var pp4 = PPoly(c4, x4)
    var r4 = pp4.roots()
    var py_r4 = scipy_interp.PPoly(
        np.array(_to_py_2d_list(c4)), np.array(_to_py_list(x4))
    ).roots()
    assert_true(r4.size == Int(py=len(py_r4)))
    for i in range(r4.size):
        assert_almost_equal(r4.item(i), Float64(py=py_r4[i]), atol=1e-10)

    # Jump discontinuity at x = 0
    var c_jump = nm.array[nm.f64]([-1.0, 1.0], [1, 2])
    var x_jump = nm.array[nm.f64]([-1.0, 0.0, 1.0], [3])
    var pp_jump = PPoly(c_jump, x_jump)
    var r_disc = pp_jump.roots(discontinuity=True)
    var r_nodisc = pp_jump.roots(discontinuity=False)
    assert_true(r_disc.size == 1)
    assert_almost_equal(r_disc.item(0), 0.0, atol=1e-14)
    assert_true(r_nodisc.size == 0)


def test_cubic_hermite_spline() raises:
    var scipy_interp = Python.import_module("scipy.interpolate")
    var np = Python.import_module("numpy")

    var x = nm.array[nm.f64]([0.0, 0.8, 2.1, 3.5, 5.0], [5])
    var y = nm.array[nm.f64]([0.0, 1.2, -0.5, 2.0, 0.3], [5])
    var dydx = nm.array[nm.f64]([1.0, 0.0, -1.5, 0.5, -0.8], [5])

    var chs = CubicHermiteSpline(x, y, dydx)
    var py_chs = scipy_interp.CubicHermiteSpline(
        np.array(_to_py_list(x)),
        np.array(_to_py_list(y)),
        np.array(_to_py_list(dydx)),
    )

    # Check coefficients match
    for i in range(chs.c.shape[0]):
        for j in range(chs.c.shape[1]):
            assert_almost_equal(
                chs.c.item(i, j), Float64(py=py_chs.c[i, j]), atol=1e-12
            )

    var xq = nm.array[nm.f64]([-0.2, 0.0, 0.4, 1.5, 2.8, 4.9, 5.3], [7])
    var py_xq = np.array(_to_py_list(xq))
    for nu in range(0, 3):
        var y_m = chs(xq, nu=nu)
        var y_p = py_chs(py_xq, nu=nu)
        for i in range(xq.size):
            assert_almost_equal(y_m.item(i), Float64(py=y_p[i]), atol=1e-12)

    assert_almost_equal(
        chs.integrate(0.5, 4.2),
        Float64(py=py_chs.integrate(0.5, 4.2)),
        atol=1e-12,
    )
    var r_m = chs.roots()
    var r_p = py_chs.roots()
    assert_true(r_m.size == Int(py=len(r_p)))
    for i in range(r_m.size):
        assert_almost_equal(r_m.item(i), Float64(py=r_p[i]), atol=1e-10)


def test_cubic_spline_bcs_and_edge_cases() raises:
    var scipy_interp = Python.import_module("scipy.interpolate")
    var np = Python.import_module("numpy")

    # Non-uniform x with n = 5
    var x = nm.array[nm.f64]([0.0, 0.5, 1.7, 3.0, 4.5], [5])
    var y = nm.array[nm.f64]([1.0, 2.1, 0.4, -1.2, 1.0], [5])
    var xq = nm.array[nm.f64]([-0.3, 0.0, 1.1, 2.4, 3.8, 4.5, 4.9], [7])
    var py_x = np.array(_to_py_list(x))
    var py_y = np.array(_to_py_list(y))
    var py_xq = np.array(_to_py_list(xq))

    var bcs = [
        String("not-a-knot"),
        String("natural"),
        String("clamped"),
        String("periodic"),
    ]
    for b_idx in range(len(bcs)):
        var bc = bcs[b_idx]
        var cs = CubicSpline(x, y, bc_type=bc)
        var py_cs = scipy_interp.CubicSpline(py_x, py_y, bc_type=bc)
        for nu in range(0, 3):
            var y_m = cs(xq, nu=nu)
            var y_p = py_cs(py_xq, nu=nu)
            for i in range(xq.size):
                assert_almost_equal(y_m.item(i), Float64(py=y_p[i]), atol=1e-11)
        assert_almost_equal(
            cs.integrate(-0.5, 5.2),
            Float64(py=py_cs.integrate(-0.5, 5.2)),
            atol=1e-11,
        )

    # Explicit endpoint derivative BCs
    var cs_exp = CubicSpline(
        x, y, bc_left=(1, Float64(0.5)), bc_right=(2, Float64(-1.0))
    )
    var py_cs_exp = scipy_interp.CubicSpline(
        py_x,
        py_y,
        bc_type=Python.tuple(Python.tuple(1, 0.5), Python.tuple(2, -1.0)),
    )
    var y_em = cs_exp(xq)
    var y_ep = py_cs_exp(py_xq)
    for i in range(xq.size):
        assert_almost_equal(y_em.item(i), Float64(py=y_ep[i]), atol=1e-11)

    # Edge cases n = 2 and n = 3
    var x2 = nm.array[nm.f64]([0.0, 2.0], [2])
    var y2 = nm.array[nm.f64]([1.0, 5.0], [2])
    var bcs_small = [
        String("not-a-knot"),
        String("natural"),
        String("clamped"),
    ]
    for b_idx in range(len(bcs_small)):
        var bc = bcs_small[b_idx]
        var cs2 = CubicSpline(x2, y2, bc_type=bc)
        var py_cs2 = scipy_interp.CubicSpline(
            np.array(_to_py_list(x2)), np.array(_to_py_list(y2)), bc_type=bc
        )
        assert_almost_equal(
            cs2(Scalar[nm.f64](0.7)), Float64(py=py_cs2(0.7)), atol=1e-12
        )

    var x3 = nm.array[nm.f64]([0.0, 1.0, 3.0], [3])
    var y3 = nm.array[nm.f64]([1.0, 2.0, 1.0], [3])
    for b_idx in range(len(bcs)):
        var bc = bcs[b_idx]
        var cs3 = CubicSpline(x3, y3, bc_type=bc)
        var py_cs3 = scipy_interp.CubicSpline(
            np.array(_to_py_list(x3)), np.array(_to_py_list(y3)), bc_type=bc
        )
        assert_almost_equal(
            cs3(Scalar[nm.f64](1.8)), Float64(py=py_cs3(1.8)), atol=1e-12
        )

    # Periodic error when y[0] != y[-1]
    var caught = False
    try:
        var _ = CubicSpline(
            nm.array[nm.f64]([0.0, 1.0, 2.0], [3]),
            nm.array[nm.f64]([0.0, 1.0, 0.5], [3]),
            bc_type="periodic",
        )
    except:
        caught = True
    assert_true(caught, "Periodic CubicSpline must reject y[0] != y[-1]")


def test_barycentric_interpolator() raises:
    var scipy_interp = Python.import_module("scipy.interpolate")
    var np = Python.import_module("numpy")

    var xi = nm.array[nm.f64]([0.0, 1.0, 2.0, 3.0], [4])
    var yi = nm.array[nm.f64]([1.0, 2.0, 5.0, 10.0], [4])  # x^2 + 1

    var bi = BarycentricInterpolator(xi, yi)
    var py_bi = scipy_interp.BarycentricInterpolator(
        np.array(_to_py_list(xi)), np.array(_to_py_list(yi))
    )

    var xq = nm.array[nm.f64]([-0.5, 0.0, 1.0, 1.5, 2.5, 3.0, 4.0], [7])
    var py_xq = np.array(_to_py_list(xq))
    for der in range(0, 4):
        var y_m = bi.derivative(xq, der=der)
        var y_p = py_bi.derivative(py_xq, der=der)
        for i in range(xq.size):
            assert_almost_equal(
                y_m.item(i), Float64(py=y_p[i]), atol=1e-11, rtol=1e-11
            )

    # set_yi and add_xi
    var yi_new = nm.array[nm.f64]([0.0, 1.0, 8.0, 27.0], [4])  # x^3
    bi.set_yi(yi_new)
    py_bi.set_yi(np.array(_to_py_list(yi_new)))
    assert_almost_equal(
        bi(Scalar[nm.f64](1.5)), Float64(py=py_bi(1.5)), atol=1e-12
    )

    var xi_add = nm.array[nm.f64]([4.0], [1])
    var yi_add = nm.array[nm.f64]([64.0], [1])
    bi.add_xi(xi_add, yi_add)
    # Exact polynomial is x^3; 2.25^3 = 11.390625
    var py_bi_full = scipy_interp.BarycentricInterpolator(
        np.array([0.0, 1.0, 2.0, 3.0, 4.0]),
        np.array([0.0, 1.0, 8.0, 27.0, 64.0]),
    )
    assert_almost_equal(
        bi(Scalar[nm.f64](2.25)), Float64(py=py_bi_full(2.25)), atol=1e-12
    )

    # Capacity scaling test on 40 Chebyshev nodes over [-100, 100]
    var n_large = 40
    var xi_ch = nm.zeros[nm.f64](nm.Shape(n_large))
    var yi_ch = nm.zeros[nm.f64](nm.Shape(n_large))
    var pi = 3.14159265358979323846
    for j in range(n_large):
        var t = 100.0 * cos(pi * Float64(j) / Float64(n_large - 1))
        xi_ch.store(j, val=t)
        yi_ch.store(j, val=sin(0.03 * t))
    var bi_ch = BarycentricInterpolator(xi_ch, yi_ch)
    var val_ch = bi_ch(Scalar[nm.f64](12.345))
    assert_almost_equal(val_ch, sin(0.03 * 12.345), atol=1e-12)

    # Duplicate xi raises
    var caught = False
    try:
        var _ = BarycentricInterpolator(
            nm.array[nm.f64]([0.0, 1.0, 1.0], [3]),
            nm.array[nm.f64]([1.0, 2.0, 3.0], [3]),
        )
    except:
        caught = True
    assert_true(caught, "Duplicate xi must raise ScijoError")


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
