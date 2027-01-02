"""
Tests for B-Spline and RBF Interpolation (`scijo.interpolate.bspline`,
`scijo.interpolate.rbf`) compared against SciPy 1.18.1.
"""

# ===----------------------------------------------------------------------=== #
# Stdlib
# ===----------------------------------------------------------------------=== #
from std.math import isnan, sin, cos
from std.python import Python, PythonObject
from std.testing import (
    assert_almost_equal,
    assert_true,
    TestSuite,
)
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
    BSpline,
    make_interp_spline,
    make_lsq_spline,
    RBFInterpolator,
    RectBivariateSpline,
)


def _to_py_1d(
    py_np: PythonObject, arr: NDArray[DType.float64]
) raises -> PythonObject:
    """Converts a 1-D Float64 NDArray to a NumPy 1-D array."""
    var py_list = Python.list()
    for i in range(arr.size):
        py_list.append(Float64(arr.item(i)))
    return py_np.array(py_list, dtype=py_np.float64)


def _to_py_2d(
    py_np: PythonObject, arr: NDArray[DType.float64]
) raises -> PythonObject:
    """Converts a 2-D Float64 NDArray to a NumPy 2-D array."""
    var rows = Python.list()
    for i in range(arr.shape[0]):
        var row = Python.list()
        for j in range(arr.shape[1]):
            row.append(Float64(arr.item(i, j)))
        rows.append(row)
    return py_np.array(rows, dtype=py_np.float64)


def _assert_close_1d(
    actual: NDArray[DType.float64],
    expected_py: PythonObject,
    atol: Float64 = 1e-10,
) raises:
    """Asserts 1-D NDArray matches 1-D Python/NumPy array within `atol`."""
    var n = Int(py=len(expected_py))
    assert_true(actual.size == n, "size mismatch")
    for i in range(n):
        var exp_v = Float64(py=expected_py[i])
        var act_v = Float64(actual.item(i))
        if isnan(exp_v):
            assert_true(isnan(act_v), "expected NaN")
        else:
            assert_almost_equal(act_v, exp_v, atol=atol)


def _assert_close_2d(
    actual: NDArray[DType.float64],
    expected_py: PythonObject,
    atol: Float64 = 1e-10,
) raises:
    """Asserts 2-D NDArray matches 2-D Python/NumPy array within `atol`."""
    var m = actual.shape[0]
    var n = actual.shape[1]
    assert_true(m == Int(py=len(expected_py)), "row mismatch")
    assert_true(n == Int(py=len(expected_py[0])), "col mismatch")
    for i in range(m):
        for j in range(n):
            var exp_v = Float64(py=expected_py[i][j])
            var act_v = Float64(actual.item(i, j))
            assert_almost_equal(act_v, exp_v, atol=atol)


# ===----------------------------------------------------------------------=== #
# BSpline Tests
# ===----------------------------------------------------------------------=== #


def test_bspline_eval_and_extrapolate() raises:
    """Test BSpline evaluation, derivatives, antiderivatives, and extrapolation.
    """
    var py_np = Python.import_module("numpy")
    var py_si = Python.import_module("scipy.interpolate")

    var t = nm.array[nm.f64](
        [0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0, 3.0], [10]
    )
    var c = nm.array[nm.f64]([1.0, 2.0, 0.0, -1.0, 3.0, 2.0], [6])
    var pt = _to_py_1d(py_np, t)
    var pc = _to_py_1d(py_np, c)

    var bsp = BSpline[DType.float64](t, c, 3, extrapolate="true")
    var py_bsp = py_si.BSpline(pt, pc, 3, extrapolate=True)

    var xq = nm.array[nm.f64]([-0.5, 0.0, 0.5, 1.0, 1.75, 2.5, 3.0, 3.5], [8])
    var pxq = _to_py_1d(py_np, xq)

    _assert_close_1d(bsp(xq), py_bsp(pxq))
    _assert_close_1d(bsp(xq, nu=1), py_bsp(pxq, nu=1))
    _assert_close_1d(bsp(xq, nu=2), py_bsp(pxq, nu=2))
    _assert_close_1d(bsp(xq, nu=3), py_bsp(pxq, nu=3))
    _assert_close_1d(bsp(xq, nu=4), py_bsp(pxq, nu=4))

    # Scalar evaluation and NaN propagation
    assert_almost_equal(
        Float64(bsp(Scalar[DType.float64](1.25))),
        Float64(py=py_bsp(1.25)),
        atol=1e-12,
    )
    assert_true(isnan(bsp(nan[DType.float64]())))

    # extrapolate="false"
    var bsp_f = BSpline[DType.float64](t, c, 3, extrapolate="false")
    var py_bsp_f = py_si.BSpline(pt, pc, 3, extrapolate=False)
    _assert_close_1d(bsp_f(xq), py_bsp_f(pxq))
    _assert_close_1d(bsp_f(xq, nu=4), py_bsp_f(pxq, nu=4))

    # extrapolate="periodic"
    var bsp_p = BSpline[DType.float64](t, c, 3, extrapolate="periodic")
    var py_bsp_p = py_si.BSpline(pt, pc, 3, extrapolate="periodic")
    _assert_close_1d(bsp_p(xq), py_bsp_p(pxq))


def test_bspline_deriv_antideriv_integrate() raises:
    """Test BSpline derivative, antiderivative, and integrate."""
    var py_np = Python.import_module("numpy")
    var py_si = Python.import_module("scipy.interpolate")

    var t = nm.array[nm.f64](
        [0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0, 3.0], [10]
    )
    var c = nm.array[nm.f64]([1.0, 2.0, 0.0, -1.0, 3.0, 2.0], [6])
    var pt = _to_py_1d(py_np, t)
    var pc = _to_py_1d(py_np, c)

    var bsp = BSpline[DType.float64](t, c, 3)
    var py_bsp = py_si.BSpline(pt, pc, 3)

    var xq = nm.array[nm.f64]([0.2, 1.1, 2.4, 2.9], [4])
    var pxq = _to_py_1d(py_np, xq)

    var d1 = bsp.derivative(1)
    var d2 = bsp.derivative(2)
    var d3 = bsp.derivative(3)
    _assert_close_1d(d1(xq), py_bsp.derivative(1)(pxq))
    _assert_close_1d(d2(xq), py_bsp.derivative(2)(pxq))
    _assert_close_1d(d3(xq), py_bsp.derivative(3)(pxq))

    # nu > k raises
    var raised = False
    try:
        var _ = bsp.derivative(4)
    except:
        raised = True
    assert_true(raised, "derivative(4) on k=3 should raise")

    # Antiderivative and negative derivative
    var a1 = bsp.antiderivative(1)
    var a2 = bsp.antiderivative(2)
    _assert_close_1d(a1(xq), py_bsp.antiderivative(1)(pxq))
    _assert_close_1d(a2(xq), py_bsp.antiderivative(2)(pxq))
    _assert_close_1d(bsp(xq, nu=-1), py_bsp.antiderivative(1)(pxq))

    # Integrate
    assert_almost_equal(
        Float64(bsp.integrate(0.5, 2.5)),
        Float64(py=py_bsp.integrate(0.5, 2.5)),
        atol=1e-12,
    )
    assert_almost_equal(
        Float64(bsp.integrate(2.0, 0.5)),
        Float64(py=py_bsp.integrate(2.0, 0.5)),
        atol=1e-12,
    )
    assert_almost_equal(
        Float64(bsp.integrate(-1.0, 4.0, Optional[String]("false"))),
        Float64(py=py_bsp.integrate(-1.0, 4.0, extrapolate=False)),
        atol=1e-12,
    )
    assert_almost_equal(
        Float64(bsp.integrate(-1.0, 4.0, Optional[String]("true"))),
        Float64(py=py_bsp.integrate(-1.0, 4.0, extrapolate=True)),
        atol=1e-12,
    )
    var bsp_p = BSpline[DType.float64](t, c, 3, extrapolate="periodic")
    var py_bsp_p = py_si.BSpline(pt, pc, 3, extrapolate="periodic")
    assert_almost_equal(
        Float64(bsp_p.integrate(-1.0, 4.0)),
        Float64(py=py_bsp_p.integrate(-1.0, 4.0)),
        atol=1e-12,
    )


def test_bspline_basis_and_design_matrix() raises:
    """Test BSpline.basis_element and BSpline.design_matrix."""
    var py_np = Python.import_module("numpy")
    var py_si = Python.import_module("scipy.interpolate")

    var t_elem = nm.array[nm.f64]([0.0, 1.0, 2.5, 3.0, 5.0], [5])
    var pt_elem = _to_py_1d(py_np, t_elem)
    var elem = BSpline[DType.float64].basis_element(t_elem)
    var py_elem = py_si.BSpline.basis_element(pt_elem)

    var xq = nm.array[nm.f64]([-0.5, 0.5, 1.5, 2.75, 4.2, 5.5], [6])
    var pxq = _to_py_1d(py_np, xq)
    _assert_close_1d(elem(xq), py_elem(pxq))

    var t = nm.array[nm.f64](
        [0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0, 3.0], [10]
    )
    var x_dm = nm.array[nm.f64]([0.0, 0.4, 1.0, 1.7, 2.5, 3.0], [6])
    var dm = BSpline[DType.float64].design_matrix(x_dm, t, 3, extrapolate=False)
    var py_dm = py_si.BSpline.design_matrix(
        _to_py_1d(py_np, x_dm), _to_py_1d(py_np, t), 3, extrapolate=False
    ).toarray()
    _assert_close_2d(dm, py_dm)


def test_make_interp_spline() raises:
    """Test make_interp_spline across degrees k=0..5 and boundary conditions."""
    var py_np = Python.import_module("numpy")
    var py_si = Python.import_module("scipy.interpolate")

    var x = nm.array[nm.f64]([0.0, 0.8, 1.7, 2.9, 4.1, 5.0, 6.2], [7])
    var y = nm.array[nm.f64](
        [0.0, 0.717, 0.991, 0.239, -0.818, -0.958, -0.083], [7]
    )
    var px = _to_py_1d(py_np, x)
    var py = _to_py_1d(py_np, y)

    var xq = nm.array[nm.f64]([0.0, 0.4, 1.2, 2.3, 3.5, 4.6, 5.7, 6.2], [8])
    var pxq = _to_py_1d(py_np, xq)

    # k = 0..5 with not-a-knot
    for k in range(6):
        var sp = make_interp_spline[DType.float64](x, y, k=k)
        var py_sp = py_si.make_interp_spline(px, py, k=k)
        _assert_close_1d(sp.t, py_sp.t, atol=1e-12)
        _assert_close_1d(sp.c, py_sp.c, atol=1e-10)
        _assert_close_1d(sp(xq), py_sp(pxq), atol=1e-10)

    # k = 3 natural & clamped
    var sp_nat = make_interp_spline[DType.float64](x, y, k=3, bc_type="natural")
    var py_nat = py_si.make_interp_spline(px, py, k=3, bc_type="natural")
    _assert_close_1d(sp_nat.t, py_nat.t, atol=1e-12)
    _assert_close_1d(sp_nat(xq), py_nat(pxq), atol=1e-10)
    assert_almost_equal(
        Float64(sp_nat(Scalar[DType.float64](0.0), nu=2)), 0.0, atol=1e-10
    )
    assert_almost_equal(
        Float64(sp_nat(Scalar[DType.float64](6.2), nu=2)), 0.0, atol=1e-10
    )

    var sp_clp = make_interp_spline[DType.float64](x, y, k=3, bc_type="clamped")
    var py_clp = py_si.make_interp_spline(px, py, k=3, bc_type="clamped")
    _assert_close_1d(sp_clp.t, py_clp.t, atol=1e-12)
    _assert_close_1d(sp_clp(xq), py_clp(pxq), atol=1e-10)
    assert_almost_equal(
        Float64(sp_clp(Scalar[DType.float64](0.0), nu=1)), 0.0, atol=1e-10
    )
    assert_almost_equal(
        Float64(sp_clp(Scalar[DType.float64](6.2), nu=1)), 0.0, atol=1e-10
    )

    # k = 3 periodic
    var yp = nm.array[nm.f64](
        [0.0, 0.717, 0.991, 0.239, -0.818, -0.958, 0.0], [7]
    )
    var pyp = _to_py_1d(py_np, yp)
    var sp_per = make_interp_spline[DType.float64](
        x, yp, k=3, bc_type="periodic"
    )
    var py_per = py_si.make_interp_spline(px, pyp, k=3, bc_type="periodic")
    _assert_close_1d(sp_per.t, py_per.t, atol=1e-12)
    _assert_close_1d(sp_per.c, py_per.c, atol=1e-10)
    var xq_per = nm.array[nm.f64]([-1.0, 0.5, 3.1, 7.0], [4])
    _assert_close_1d(
        sp_per(xq_per), py_per(_to_py_1d(py_np, xq_per)), atol=1e-10
    )


def test_make_lsq_spline() raises:
    """Test make_lsq_spline with and without weights against SciPy."""
    var py_np = Python.import_module("numpy")
    var py_si = Python.import_module("scipy.interpolate")

    var x = nm.linspace[nm.f64](0.0, 10.0, 21)
    var y = nm.zeros[nm.f64](nm.Shape(21))
    var w = nm.zeros[nm.f64](nm.Shape(21))
    for i in range(21):
        var xi = x.item(i)
        y.store(
            i,
            val=sin(xi)
            + Scalar[DType.float64](0.05)
            * cos(Scalar[DType.float64](3.0) * xi),
        )
        w.store(
            i,
            val=Scalar[DType.float64](1.0)
            + Scalar[DType.float64](0.1) * Scalar[DType.float64](i),
        )

    var t = nm.array[nm.f64](
        [0.0, 0.0, 0.0, 0.0, 2.5, 5.0, 7.5, 10.0, 10.0, 10.0, 10.0], [11]
    )
    var px = _to_py_1d(py_np, x)
    var py = _to_py_1d(py_np, y)
    var pt = _to_py_1d(py_np, t)
    var pw = _to_py_1d(py_np, w)

    var sp_unw = make_lsq_spline[DType.float64](x, y, t, k=3)
    var py_unw = py_si.make_lsq_spline(px, py, pt, k=3)
    _assert_close_1d(sp_unw.c, py_unw.c, atol=1e-9)

    var sp_w = make_lsq_spline[DType.float64](
        x, y, t, k=3, w=Optional[NDArray[DType.float64]](w.copy())
    )
    var py_w = py_si.make_lsq_spline(px, py, pt, k=3, w=pw)
    _assert_close_1d(sp_w.c, py_w.c, atol=1e-9)


def test_rect_bivariate_spline() raises:
    """Test RectBivariateSpline ev, __call__, derivatives, and integral."""
    var py_np = Python.import_module("numpy")
    var py_si = Python.import_module("scipy.interpolate")

    var x = nm.array[nm.f64]([0.0, 0.8, 2.0, 3.3, 4.5], [5])
    var y = nm.array[nm.f64]([1.0, 2.0, 3.5, 5.0, 6.0, 7.2], [6])
    var z = nm.zeros[nm.f64](nm.Shape(x.size, y.size))
    for i in range(x.size):
        for j in range(y.size):
            var xi = x.item(i)
            var yj = y.item(j)
            z.store(i * y.size + j, val=xi * xi + sin(yj))

    var rbs = RectBivariateSpline[DType.float64](x, y, z, kx=3, ky=3)
    var py_rbs = py_si.RectBivariateSpline(
        _to_py_1d(py_np, x),
        _to_py_1d(py_np, y),
        _to_py_2d(py_np, z),
        kx=3,
        ky=3,
    )

    # Scalar ev and out-of-bounds clamping
    assert_almost_equal(
        Float64(rbs.ev(Scalar[DType.float64](1.4), Scalar[DType.float64](4.1))),
        Float64(py=py_rbs.ev(1.4, 4.1)),
        atol=1e-10,
    )
    assert_almost_equal(
        Float64(
            rbs.ev(Scalar[DType.float64](-1.0), Scalar[DType.float64](9.0))
        ),
        Float64(py=py_rbs.ev(-1.0, 9.0)),
        atol=1e-10,
    )
    assert_almost_equal(
        Float64(
            rbs.ev(
                Scalar[DType.float64](1.4),
                Scalar[DType.float64](4.1),
                dx=1,
                dy=1,
            )
        ),
        Float64(py=py_rbs.ev(1.4, 4.1, dx=1, dy=1)),
        atol=1e-10,
    )

    # Grid and paired evaluation
    var gx = nm.array[nm.f64]([0.5, 1.5, 3.0], [3])
    var gy = nm.array[nm.f64]([1.5, 4.0, 6.5], [3])
    var pgx = _to_py_1d(py_np, gx)
    var pgy = _to_py_1d(py_np, gy)
    _assert_close_2d(
        rbs(gx, gy, grid=True), py_rbs(pgx, pgy, grid=True), atol=1e-10
    )
    _assert_close_1d(
        rbs(gx, gy, dx=1, dy=0, grid=False),
        py_rbs(pgx, pgy, dx=1, dy=0, grid=False),
        atol=1e-10,
    )

    # Integral (in-bounds and clamped)
    assert_almost_equal(
        Float64(rbs.integral(0.5, 3.8, 1.5, 6.0)),
        Float64(py=py_rbs.integral(0.5, 3.8, 1.5, 6.0)),
        atol=1e-9,
    )
    assert_almost_equal(
        Float64(rbs.integral(-2.0, 10.0, 0.0, 10.0)),
        Float64(py=py_rbs.integral(-2.0, 10.0, 0.0, 10.0)),
        atol=1e-9,
    )


# ===----------------------------------------------------------------------=== #
# RBFInterpolator Tests
# ===----------------------------------------------------------------------=== #


def test_rbf_all_kernels_and_options() raises:
    """Test RBFInterpolator across all 8 kernels, smoothing, degree, and 2D d.
    """
    var py_np = Python.import_module("numpy")
    var py_si = Python.import_module("scipy.interpolate")

    # 8 points in 2D (>= 6 needed for quintic default degree=2)
    var pts = nm.array[nm.f64](
        [
            0.0,
            0.0,
            1.0,
            0.0,
            0.0,
            1.0,
            1.0,
            1.0,
            0.5,
            0.5,
            0.2,
            0.8,
            0.8,
            0.2,
            0.3,
            0.4,
        ],
        shape=[8, 2],
    )
    var vals = nm.array[nm.f64]([0.0, 1.0, 1.0, 2.2, 1.4, 1.1, 1.3, 0.9], [8])
    var qry = nm.array[nm.f64]([0.25, 0.75, 0.6, 0.1, 0.9, 0.9], shape=[3, 2])

    var py_pts = _to_py_2d(py_np, pts)
    var py_vals = _to_py_1d(py_np, vals)
    var py_qry = _to_py_2d(py_np, qry)

    var kernels = List[String]()
    kernels.append("linear")
    kernels.append("thin_plate_spline")
    kernels.append("cubic")
    kernels.append("quintic")
    kernels.append("multiquadric")
    kernels.append("inverse_multiquadric")
    kernels.append("inverse_quadratic")
    kernels.append("gaussian")

    for idx in range(len(kernels)):
        var kern = kernels[idx]
        var needs_eps = (
            kern == "multiquadric"
            or kern == "inverse_multiquadric"
            or kern == "inverse_quadratic"
            or kern == "gaussian"
        )
        if needs_eps:
            var rbf = RBFInterpolator[DType.float64](
                pts,
                vals,
                kernel=kern,
                epsilon=Optional[Float64](1.5),
            )
            var py_rbf = py_si.RBFInterpolator(
                py_pts, py_vals, kernel=kern, epsilon=1.5
            )
            _assert_close_1d(rbf(qry), py_rbf(py_qry), atol=1e-9)
        else:
            var rbf = RBFInterpolator[DType.float64](pts, vals, kernel=kern)
            var py_rbf = py_si.RBFInterpolator(py_pts, py_vals, kernel=kern)
            _assert_close_1d(rbf(qry), py_rbf(py_qry), atol=1e-9)

    # Scalar smoothing and degree=-1 with gaussian
    var rbf_sm = RBFInterpolator[DType.float64](
        pts,
        vals,
        smoothing=0.05,
        kernel="gaussian",
        epsilon=Optional[Float64](2.0),
        degree=Optional[Int](-1),
    )
    var py_rbf_sm = py_si.RBFInterpolator(
        py_pts,
        py_vals,
        smoothing=0.05,
        kernel="gaussian",
        epsilon=2.0,
        degree=-1,
    )
    _assert_close_1d(rbf_sm(qry), py_rbf_sm(py_qry), atol=1e-9)

    # 1-D array smoothing
    var sm_arr = nm.array[nm.f64](
        [0.0, 0.01, 0.02, 0.0, 0.05, 0.01, 0.02, 0.03], [8]
    )
    var rbf_arr = RBFInterpolator[DType.float64](
        pts, vals, smoothing=sm_arr, kernel="thin_plate_spline"
    )
    var py_rbf_arr = py_si.RBFInterpolator(
        py_pts,
        py_vals,
        smoothing=_to_py_1d(py_np, sm_arr),
        kernel="thin_plate_spline",
    )
    _assert_close_1d(rbf_arr(qry), py_rbf_arr(py_qry), atol=1e-9)

    # Multi-output 2-D d
    var d2 = nm.zeros[nm.f64](nm.Shape(8, 2))
    for i in range(8):
        d2.store(i * 2, val=vals.item(i))
        d2.store(
            i * 2 + 1,
            val=vals.item(i) * Scalar[DType.float64](2.0)
            + Scalar[DType.float64](1.0),
        )
    var rbf_2d = RBFInterpolator[DType.float64](pts, d2, kernel="cubic")
    var py_rbf_2d = py_si.RBFInterpolator(
        py_pts, _to_py_2d(py_np, d2), kernel="cubic"
    )
    _assert_close_2d(rbf_2d(qry), py_rbf_2d(py_qry), atol=1e-9)

    # Error: scale-variant kernel without epsilon
    var raised = False
    try:
        var _ = RBFInterpolator[DType.float64](pts, vals, kernel="gaussian")
    except:
        raised = True
    assert_true(raised, "gaussian without epsilon should raise")


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
