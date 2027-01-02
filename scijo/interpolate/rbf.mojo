# ===----------------------------------------------------------------------=== #
# SciJo: Radial Basis Function Interpolation for Mojo
# Distributed under the Apache 2.0 License.
# ===----------------------------------------------------------------------=== #
"""Radial Basis Function Interpolation (`scijo.interpolate.rbf`)
==============================================================
Scattered N-D Radial Basis Function (RBF) interpolation matching SciPy 1.18.1
`RBFInterpolator` conventions (Fasshauer 2007).
"""

# ===----------------------------------------------------------------------=== #
# Stdlib
# ===----------------------------------------------------------------------=== #
from std.math import exp, isfinite, log, sqrt

# ===----------------------------------------------------------------------=== #
# External
# ===----------------------------------------------------------------------=== #
from numojo import zeros
from numojo.core import Shape
from numojo.core.ndarray import NDArray

# ===----------------------------------------------------------------------=== #
# SciJo
# ===----------------------------------------------------------------------=== #
from scijo.errors import ScijoError
from scijo.linalg.solvers_ext import lu_factor, lu_solve


# ===----------------------------------------------------------------------=== #
# Kernel & Monomial Helpers
# ===----------------------------------------------------------------------=== #


def _kernel_defaults(kernel: String) raises -> Tuple[Bool, Int, Int]:
    """Returns `(is_scale_variant, min_degree, default_degree)` for a kernel.

    Args:
        kernel: Kernel name.

    Returns:
        Tuple `(is_scale_variant, min_degree, default_degree)`.

    Raises:
        ScijoError: If `kernel` is not a recognized RBF kernel name.
    """
    if kernel == "linear":
        return (False, 0, 0)
    if kernel == "thin_plate_spline":
        return (False, 1, 1)
    if kernel == "cubic":
        return (False, 1, 1)
    if kernel == "quintic":
        return (False, 2, 2)
    if kernel == "multiquadric":
        return (True, 0, 0)
    if kernel == "inverse_multiquadric":
        return (True, -1, 0)
    if kernel == "inverse_quadratic":
        return (True, -1, 0)
    if kernel == "gaussian":
        return (True, -1, 0)
    raise ScijoError.invalid_argument(
        "unknown RBF kernel '" + kernel + "'", "RBFInterpolator"
    )


def _eval_kernel[
    dtype: DType
](kernel: String, r: Scalar[dtype]) -> Scalar[dtype]:
    """Evaluates the RBF kernel at scaled distance `r = epsilon * ||x - y||_2`.

    Parameters:
        dtype: The floating-point data type.

    Args:
        kernel: Validated RBF kernel name.
        r: Non-negative scaled Euclidean distance.

    Returns:
        Kernel value `phi(r)`.
    """
    var rf = Float64(r)
    if kernel == "linear":
        return Scalar[dtype](-rf)
    if kernel == "thin_plate_spline":
        if rf == 0.0:
            return Scalar[dtype](0.0)
        return Scalar[dtype](rf * rf * log(rf))
    if kernel == "cubic":
        return Scalar[dtype](rf * rf * rf)
    if kernel == "quintic":
        var r2 = rf * rf
        return Scalar[dtype](-r2 * r2 * rf)
    if kernel == "multiquadric":
        return Scalar[dtype](-sqrt(1.0 + rf * rf))
    if kernel == "inverse_multiquadric":
        return Scalar[dtype](1.0 / sqrt(1.0 + rf * rf))
    if kernel == "inverse_quadratic":
        return Scalar[dtype](1.0 / (1.0 + rf * rf))
    # gaussian
    return Scalar[dtype](exp(-(rf * rf)))


def _generate_powers_recurse(
    dim: Int,
    rem: Int,
    mut cur: List[Int],
    mut out_list: List[List[Int]],
    n_dim: Int,
):
    """Recursive helper for `_generate_powers`."""
    if dim == n_dim - 1:
        for p in range(rem + 1):
            cur[dim] = p
            var copy_p = List[Int](capacity=n_dim)
            for j in range(n_dim):
                copy_p.append(cur[j])
            out_list.append(copy_p^)
        return
    for p in range(rem + 1):
        cur[dim] = p
        _generate_powers_recurse(dim + 1, rem - p, cur, out_list, n_dim)


def _generate_powers(ndim: Int, degree: Int) -> List[List[Int]]:
    """Generates all `ndim`-dimensional monomial exponent tuples with total
    degree `<= degree`.

    Args:
        ndim: Number of spatial dimensions.
        degree: Maximum total polynomial degree (`-1` yields an empty list).

    Returns:
        List of exponent lists, each of length `ndim`.
    """
    var powers = List[List[Int]]()
    if degree < 0:
        return powers^

    var current = List[Int](capacity=ndim)
    for _ in range(ndim):
        current.append(0)

    _generate_powers_recurse(0, degree, current, powers, ndim)
    return powers^


def _eval_monomial[
    dtype: DType
](
    x_hat: List[Scalar[dtype]],
    exponents: List[Int],
    ndim: Int,
) -> Scalar[
    dtype
]:
    """Evaluates a single multivariate monomial at scaled coordinates `x_hat`.
    """
    var prod: Scalar[dtype] = 1.0
    for j in range(ndim):
        var p = exponents[j]
        if p > 0:
            var v = x_hat[j]
            var term: Scalar[dtype] = 1.0
            for _ in range(p):
                term *= v
            prod *= term
    return prod


# ===----------------------------------------------------------------------=== #
# RBFInterpolator
# ===----------------------------------------------------------------------=== #


struct RBFInterpolator[dtype: DType = DType.float64](Copyable, Movable):
    """Radial Basis Function (RBF) interpolator in N dimensions.

    Interpolates scattered data `(y, d)` where `y` has shape `(n, ndim)` and
    `d` has shape `(n,)` or `(n, m)` using a radial basis kernel augmented
    with multivariate polynomials up to `degree` (Fasshauer 2007).

    Parameters:
        dtype: The floating-point data type. Defaults to `DType.float64`.
    """

    var y: NDArray[Self.dtype]
    """Data point coordinates of shape `(n, ndim)`."""
    var kernel: String
    """RBF kernel name."""
    var epsilon: Scalar[Self.dtype]
    """Shape parameter multiplying distances."""
    var degree: Int
    """Degree of the added polynomial (`-1` for no polynomial)."""
    var ndim: Int
    """Spatial dimension of the data points."""
    var n_points: Int
    """Number of data points `n`."""
    var n_outputs: Int
    """Number of output components (`1` for 1-D `d`, `m` for 2-D `d`)."""
    var multi_output: Bool
    """Whether `d` was 2-D `(n, m)`."""
    var shift: NDArray[Self.dtype]
    """Center shift of shape `(ndim,)` for monomial conditioning."""
    var scale: NDArray[Self.dtype]
    """Half-range scale of shape `(ndim,)` for monomial conditioning."""
    var powers: List[List[Int]]
    """Monomial exponent tuples."""
    var weights: NDArray[Self.dtype]
    """Solved RBF weights of shape `(n, n_outputs)`."""
    var poly_coeffs: NDArray[Self.dtype]
    """Solved polynomial coefficients of shape `(r_poly, n_outputs)`."""

    def __init__(
        out self,
        y: NDArray[Self.dtype],
        d: NDArray[Self.dtype],
        smoothing: Scalar[Self.dtype] = 0.0,
        kernel: String = "thin_plate_spline",
        epsilon: Optional[Scalar[Self.dtype]] = None,
        degree: Optional[Int] = None,
    ) raises:
        """Constructs an `RBFInterpolator` with scalar smoothing.

        Args:
            y: 2-D data point coordinates of shape `(n, ndim)`.
            d: Data values of shape `(n,)` or `(n, m)`.
            smoothing: Non-negative scalar smoothing parameter. Defaults to
                `0.0` (exact interpolation).
            kernel: Kernel name (`"linear"`, `"thin_plate_spline"`, `"cubic"`,
                `"quintic"`, `"multiquadric"`, `"inverse_multiquadric"`,
                `"inverse_quadratic"`, or `"gaussian"`).
            epsilon: Shape parameter. Required for `"multiquadric"`,
                `"inverse_multiquadric"`, `"inverse_quadratic"`, and
                `"gaussian"`; defaults to `1.0` for scale-invariant kernels.
            degree: Degree of added polynomial (`-1` for none). Defaults to
                the kernel-specific SciPy default.

        Raises:
            ScijoError: If inputs have invalid shapes, non-finite values,
                missing required `epsilon`, invalid `degree`, or singular system.
        """
        comptime assert (
            Self.dtype.is_floating_point()
        ), "SciJo [RBFInterpolator]: dtype must be floating-point"
        if y.ndim != 2 or y.shape[0] < 1 or y.shape[1] < 1:
            raise ScijoError.shape(
                "y must be a non-empty 2-D array of shape (n, ndim)",
                "RBFInterpolator.__init__",
            )
        var n = y.shape[0]
        if not isfinite(smoothing) or smoothing < 0:
            raise ScijoError.domain(
                "smoothing must be finite and >= 0", "RBFInterpolator.__init__"
            )
        var smooth_arr = zeros[Self.dtype](Shape(n))
        for i in range(n):
            smooth_arr.store(i, val=smoothing)

        self = Self._build(y, d, smooth_arr, kernel, epsilon, degree)

    def __init__(
        out self,
        y: NDArray[Self.dtype],
        d: NDArray[Self.dtype],
        smoothing: NDArray[Self.dtype],
        kernel: String = "thin_plate_spline",
        epsilon: Optional[Scalar[Self.dtype]] = None,
        degree: Optional[Int] = None,
    ) raises:
        """Constructs an `RBFInterpolator` with per-point smoothing.

        Args:
            y: 2-D data point coordinates of shape `(n, ndim)`.
            d: Data values of shape `(n,)` or `(n, m)`.
            smoothing: 1-D array of non-negative smoothing parameters of length
                `n`.
            kernel: Kernel name (`"linear"`, `"thin_plate_spline"`, `"cubic"`,
                `"quintic"`, `"multiquadric"`, `"inverse_multiquadric"`,
                `"inverse_quadratic"`, or `"gaussian"`).
            epsilon: Shape parameter. Required for `"multiquadric"`,
                `"inverse_multiquadric"`, `"inverse_quadratic"`, and
                `"gaussian"`; defaults to `1.0` for scale-invariant kernels.
            degree: Degree of added polynomial (`-1` for none). Defaults to
                the kernel-specific SciPy default.

        Raises:
            ScijoError: If inputs have invalid shapes, non-finite values,
                missing required `epsilon`, invalid `degree`, or singular system.
        """
        comptime assert (
            Self.dtype.is_floating_point()
        ), "SciJo [RBFInterpolator]: dtype must be floating-point"
        if y.ndim != 2 or y.shape[0] < 1 or y.shape[1] < 1:
            raise ScijoError.shape(
                "y must be a non-empty 2-D array of shape (n, ndim)",
                "RBFInterpolator.__init__",
            )
        var n = y.shape[0]
        if smoothing.ndim != 1 or smoothing.size != n:
            raise ScijoError.shape(
                "smoothing must be a 1-D array of length n",
                "RBFInterpolator.__init__",
            )
        for i in range(n):
            var s = smoothing.unsafe_load(i)
            if not isfinite(s) or s < 0:
                raise ScijoError.domain(
                    "smoothing entries must be finite and >= 0",
                    "RBFInterpolator.__init__",
                )

        self = Self._build(y, d, smoothing, kernel, epsilon, degree)

    @staticmethod
    def _build(
        y: NDArray[Self.dtype],
        d: NDArray[Self.dtype],
        smoothing: NDArray[Self.dtype],
        kernel: String,
        epsilon: Optional[Scalar[Self.dtype]],
        degree: Optional[Int],
    ) raises -> RBFInterpolator[Self.dtype]:
        """Shared constructor implementation."""
        var n = y.shape[0]
        var ndim = y.shape[1]

        for i in range(y.size):
            if not isfinite(y.unsafe_load(i)):
                raise ScijoError.domain(
                    "y must contain only finite values", "RBFInterpolator"
                )

        var multi_output = False
        var n_outputs = 1
        if d.ndim == 1:
            if d.size != n:
                raise ScijoError.shape(
                    "1-D d must have length y.shape[0]", "RBFInterpolator"
                )
        elif d.ndim == 2:
            if d.shape[0] != n or d.shape[1] < 1:
                raise ScijoError.shape(
                    "2-D d must have shape (y.shape[0], m) with m >= 1",
                    "RBFInterpolator",
                )
            multi_output = True
            n_outputs = d.shape[1]
        else:
            raise ScijoError.shape("d must be 1-D or 2-D", "RBFInterpolator")

        for i in range(d.size):
            if not isfinite(d.unsafe_load(i)):
                raise ScijoError.domain(
                    "d must contain only finite values", "RBFInterpolator"
                )

        var kinfo = _kernel_defaults(kernel)
        var is_scale_variant = kinfo[0]
        var min_degree = kinfo[1]
        var default_degree = kinfo[2]

        var eps: Scalar[Self.dtype] = 1.0
        if epsilon:
            eps = epsilon.value()
            if not isfinite(eps) or eps <= 0:
                raise ScijoError.domain(
                    "epsilon must be finite and > 0", "RBFInterpolator"
                )
        elif is_scale_variant:
            raise ScijoError.invalid_argument(
                "epsilon must be specified for kernel '" + kernel + "'",
                "RBFInterpolator",
            )

        var deg = degree.value() if degree else default_degree
        if deg < -1:
            raise ScijoError.invalid_argument(
                "degree must be >= -1", "RBFInterpolator"
            )
        if deg < min_degree:
            raise ScijoError.invalid_argument(
                "degree is too small for kernel '" + kernel + "'",
                "RBFInterpolator",
            )

        var powers = _generate_powers(ndim, deg)
        var r_poly = len(powers)
        if n < r_poly:
            raise ScijoError.domain(
                (
                    "number of data points n must be >= number of polynomial"
                    " monomials"
                ),
                "RBFInterpolator",
            )

        # Compute shift and scale for monomial conditioning (matching SciPy)
        var shift = zeros[Self.dtype](Shape(ndim))
        var scale = zeros[Self.dtype](Shape(ndim))
        for j in range(ndim):
            var ymin = y.item(0, j)
            var ymax = ymin
            for i in range(1, n):
                var v = y.item(i, j)
                if v < ymin:
                    ymin = v
                if v > ymax:
                    ymax = v
            shift.store(j, val=(ymin + ymax) * Scalar[Self.dtype](0.5))
            var sc = (ymax - ymin) * Scalar[Self.dtype](0.5)
            if sc == 0:
                sc = Scalar[Self.dtype](1.0)
            scale.store(j, val=sc)

        var sys_size = n + r_poly
        var A = zeros[Self.dtype](Shape(sys_size, sys_size))

        # Fill kernel block K + diag(smoothing)
        for i in range(n):
            for j in range(i, n):
                var dist2: Scalar[Self.dtype] = 0.0
                for dim in range(ndim):
                    var diff = y.item(i, dim) - y.item(j, dim)
                    dist2 += diff * diff
                var r = eps * sqrt(dist2)
                var kval = _eval_kernel[Self.dtype](kernel, r)
                if i == j:
                    kval += smoothing.unsafe_load(i)
                A.store(i * sys_size + j, val=kval)
                if i != j:
                    A.store(j * sys_size + i, val=kval)

        # Fill polynomial blocks P and P^T
        if r_poly > 0:
            var x_hat = List[Scalar[Self.dtype]](capacity=ndim)
            for _ in range(ndim):
                x_hat.append(0.0)
            for i in range(n):
                for dim in range(ndim):
                    x_hat[dim] = (
                        y.item(i, dim) - shift.unsafe_load(dim)
                    ) / scale.unsafe_load(dim)
                for m in range(r_poly):
                    var pval = _eval_monomial[Self.dtype](
                        x_hat, powers[m], ndim
                    )
                    A.store(i * sys_size + (n + m), val=pval)
                    A.store((n + m) * sys_size + i, val=pval)

        var rhs = zeros[Self.dtype](Shape(sys_size, n_outputs))
        for i in range(n):
            if multi_output:
                for col in range(n_outputs):
                    rhs.store(i * n_outputs + col, val=d.item(i, col))
            else:
                rhs.store(i * n_outputs, val=d.unsafe_load(i))

        var fac = lu_factor[Self.dtype](A)
        var sol = lu_solve[Self.dtype](fac, rhs)

        var weights = zeros[Self.dtype](Shape(n, n_outputs))
        for i in range(n):
            for col in range(n_outputs):
                weights.store(
                    i * n_outputs + col,
                    val=sol.unsafe_load(i * n_outputs + col),
                )

        var poly_coeffs = zeros[Self.dtype](Shape(r_poly, n_outputs))
        for m in range(r_poly):
            for col in range(n_outputs):
                poly_coeffs.store(
                    m * n_outputs + col,
                    val=sol.unsafe_load((n + m) * n_outputs + col),
                )

        return RBFInterpolator[Self.dtype](
            _internal_y=y.copy(),
            _internal_kernel=kernel,
            _internal_epsilon=eps,
            _internal_degree=deg,
            _internal_ndim=ndim,
            _internal_n_points=n,
            _internal_n_outputs=n_outputs,
            _internal_multi_output=multi_output,
            _internal_shift=shift^,
            _internal_scale=scale^,
            _internal_powers=powers^,
            _internal_weights=weights^,
            _internal_poly_coeffs=poly_coeffs^,
        )

    def __init__(
        out self,
        *,
        _internal_y: NDArray[Self.dtype],
        _internal_kernel: String,
        _internal_epsilon: Scalar[Self.dtype],
        _internal_degree: Int,
        _internal_ndim: Int,
        _internal_n_points: Int,
        _internal_n_outputs: Int,
        _internal_multi_output: Bool,
        var _internal_shift: NDArray[Self.dtype],
        var _internal_scale: NDArray[Self.dtype],
        var _internal_powers: List[List[Int]],
        var _internal_weights: NDArray[Self.dtype],
        var _internal_poly_coeffs: NDArray[Self.dtype],
    ):
        """Internal field-initializing constructor."""
        self.y = _internal_y.copy()
        self.kernel = _internal_kernel
        self.epsilon = _internal_epsilon
        self.degree = _internal_degree
        self.ndim = _internal_ndim
        self.n_points = _internal_n_points
        self.n_outputs = _internal_n_outputs
        self.multi_output = _internal_multi_output
        self.shift = _internal_shift^
        self.scale = _internal_scale^
        self.powers = _internal_powers^
        self.weights = _internal_weights^
        self.poly_coeffs = _internal_poly_coeffs^

    def __call__(self, x: NDArray[Self.dtype]) raises -> NDArray[Self.dtype]:
        """Evaluates the RBF interpolator at query points `x`.

        Args:
            x: 2-D query coordinates of shape `(m, ndim)`.

        Returns:
            Interpolated values of shape `(m,)` if `d` was 1-D, or `(m, k)`
            if `d` was 2-D.

        Raises:
            ScijoError: If `x` is not 2-D with `x.shape[1] == ndim` or
                contains non-finite values.
        """
        if x.ndim != 2 or x.shape[1] != self.ndim:
            raise ScijoError.shape(
                "x must be 2-D with shape (m, ndim)",
                "RBFInterpolator.__call__",
            )
        var m = x.shape[0]
        var r_poly = len(self.powers)

        var out_shape = Shape(
            m, self.n_outputs
        ) if self.multi_output else Shape(m)
        var result = zeros[Self.dtype](out_shape)

        var x_hat = List[Scalar[Self.dtype]](capacity=self.ndim)
        for _ in range(self.ndim):
            x_hat.append(0.0)

        for qi in range(m):
            for dim in range(self.ndim):
                var xv = x.item(qi, dim)
                if not isfinite(xv):
                    raise ScijoError.domain(
                        "x must contain only finite values",
                        "RBFInterpolator.__call__",
                    )
                x_hat[dim] = (
                    xv - self.shift.unsafe_load(dim)
                ) / self.scale.unsafe_load(dim)

            for col in range(self.n_outputs):
                var acc: Scalar[Self.dtype] = 0.0
                for i in range(self.n_points):
                    var dist2: Scalar[Self.dtype] = 0.0
                    for dim in range(self.ndim):
                        var diff = x.item(qi, dim) - self.y.item(i, dim)
                        dist2 += diff * diff
                    var r = self.epsilon * sqrt(dist2)
                    acc += _eval_kernel[Self.dtype](
                        self.kernel, r
                    ) * self.weights.unsafe_load(i * self.n_outputs + col)
                for p in range(r_poly):
                    acc += _eval_monomial[Self.dtype](
                        x_hat, self.powers[p], self.ndim
                    ) * self.poly_coeffs.unsafe_load(p * self.n_outputs + col)
                result.store(qi * self.n_outputs + col, val=acc)

        return result^
