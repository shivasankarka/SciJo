# ===----------------------------------------------------------------------=== #
# SciJo: Interpolate module for Mojo
# Distributed under the Apache 2.0 License.
# ===----------------------------------------------------------------------=== #
"""Piecewise Polynomial and Barycentric Interpolation (`scijo.interpolate.ppoly`)
==============================================================================
Provides `PPoly`, `CubicHermiteSpline`, `CubicSpline`, and
`BarycentricInterpolator` with SciPy 1.18.1 API and numerical parity.
"""

# ===----------------------------------------------------------------------=== #
# Stdlib
# ===----------------------------------------------------------------------=== #
from std.math import abs, acos, copysign, cos, floor, isfinite, isnan, sqrt
from std.utils.numerics import nan

# ===----------------------------------------------------------------------=== #
# External
# ===----------------------------------------------------------------------=== #
from numojo.core import Shape
from numojo.core.ndarray import NDArray
from numojo.routines.creation import zeros

# ===----------------------------------------------------------------------=== #
# SciJo
# ===----------------------------------------------------------------------=== #
from scijo.errors import ScijoError
from scijo.linalg.eigen import eigvals
from scijo.linalg.solvers_ext import solve_banded


# ===----------------------------------------------------------------------=== #
# Internal Helpers
# ===----------------------------------------------------------------------=== #


def _validate_extrapolate(extrapolate: String, location: String) raises:
    """Validate an extrapolate mode string."""
    if (
        extrapolate != "true"
        and extrapolate != "false"
        and extrapolate != "periodic"
    ):
        raise ScijoError.invalid_argument(
            "extrapolate must be 'true', 'false', or 'periodic'",
            location,
        )


def _validate_1d_monotonic_x[
    dtype: DType
](x: NDArray[dtype], location: String) raises -> Bool:
    """Validate that `x` is 1-D, finite, length >= 2, and strictly monotonic.

    Returns True if strictly increasing, False if strictly decreasing.
    """
    if x.ndim != 1:
        raise ScijoError.shape("x must be a 1-D array", location)
    if x.size < 2:
        raise ScijoError.shape("x must have at least 2 breakpoints", location)

    for i in range(x.size):
        comptime if dtype.is_floating_point():
            if not isfinite(x.item(i)):
                raise ScijoError.domain(
                    "x must contain only finite values", location
                )

    var ascending = x.item(1) > x.item(0)
    if x.item(1) == x.item(0):
        raise ScijoError.domain("x must be strictly monotonic", location)

    for i in range(1, x.size):
        var prev = x.item(i - 1)
        var curr = x.item(i)
        if ascending and curr <= prev:
            raise ScijoError.domain(
                "x must be strictly increasing or strictly decreasing",
                location,
            )
        if (not ascending) and curr >= prev:
            raise ScijoError.domain(
                "x must be strictly increasing or strictly decreasing",
                location,
            )
    return ascending


def _build_hermite_coeffs[
    dtype: DType
](x: NDArray[dtype], y: NDArray[dtype], dydx: NDArray[dtype]) raises -> NDArray[
    dtype
]:
    """Compute `(4, n - 1)` local power-basis coefficients from Hermite data."""
    var n = x.size
    var m = n - 1
    var c = zeros[dtype](Shape(4, m))
    for i in range(m):
        var h = x.item(i + 1) - x.item(i)
        var slope = (y.item(i + 1) - y.item(i)) / h
        var d0 = dydx.item(i)
        var d1 = dydx.item(i + 1)
        c.store(0 * m + i, val=(d0 + d1 - 2.0 * slope) / (h * h))
        c.store(1 * m + i, val=(3.0 * slope - 2.0 * d0 - d1) / h)
        c.store(2 * m + i, val=d0)
        c.store(3 * m + i, val=y.item(i))
    return c^


def _eval_horner_local[
    dtype: DType
](c: NDArray[dtype], interval: Int, dx: Scalar[dtype]) raises -> Scalar[dtype]:
    """Evaluate local polynomial `sum_j c[j, interval] * dx^(k-1-j)`."""
    var k = c.shape[0]
    var val = Scalar[dtype](0.0)
    for j in range(k):
        val = val * dx + c.item(j, interval)
    return val


def _eval_poly_and_deriv[
    dtype: DType
](coeffs: List[Scalar[dtype]], s: Scalar[dtype]) -> Tuple[
    Scalar[dtype], Scalar[dtype]
]:
    """Evaluate monic/unnormalized polynomial `coeffs[0]*s^d + ... + coeffs[d]` and its derivative.
    """
    var n = len(coeffs)
    var val = coeffs[0]
    var dval = Scalar[dtype](0.0)
    for i in range(1, n):
        dval = dval * s + val
        val = val * s + coeffs[i]
    return (val, dval)


def _solve_2x2[
    dtype: DType
](
    a00: Scalar[dtype],
    a01: Scalar[dtype],
    a10: Scalar[dtype],
    a11: Scalar[dtype],
    b0: Scalar[dtype],
    b1: Scalar[dtype],
    location: String,
) raises -> Tuple[Scalar[dtype], Scalar[dtype]]:
    """Solve a 2x2 linear system."""
    var det = a00 * a11 - a01 * a10
    if det == 0.0:
        raise ScijoError.numerical("Singular 2x2 spline system", location)
    return ((a11 * b0 - a01 * b1) / det, (a00 * b1 - a10 * b0) / det)


# ===----------------------------------------------------------------------=== #
# PPoly
# ===----------------------------------------------------------------------=== #


struct PPoly[dtype: DType = DType.float64](Copyable, Movable):
    """Piecewise polynomial in the local power basis.

    On interval `i` (`0 <= i < x.size - 1`), evaluates:
    `S(t) = sum_{j=0}^{k-1} c[j, i] * (t - x[i])^(k - 1 - j)`.

    Parameters:
        dtype: The floating-point data type. Defaults to `DType.float64`.
    """

    var c: NDArray[Self.dtype]
    """Polynomial coefficients of shape `(k, m)`."""
    var x: NDArray[Self.dtype]
    """Strictly monotonic breakpoints of shape `(m + 1,)`."""
    var extrapolate: String
    """Extrapolation mode: `'true'`, `'false'`, or `'periodic'`."""
    var _ascending: Bool
    """True when `x` is strictly increasing."""

    def __init__(
        out self,
        c: NDArray[Self.dtype],
        x: NDArray[Self.dtype],
        extrapolate: String = "true",
    ) raises:
        """Initialize a piecewise polynomial from coefficients and breakpoints.

        Args:
            c: Coefficient array of shape `(k, m)` where `m == x.size - 1`.
            x: 1-D strictly monotonic finite breakpoint array of length `m + 1`.
            extrapolate: Extrapolation mode (`'true'`, `'false'`, or `'periodic'`).

        Raises:
            ScijoError: If `x` or `c` have invalid shapes, nonfinite/non-monotonic
                breakpoints, or an invalid `extrapolate` mode.
        """
        comptime assert (
            Self.dtype.is_floating_point()
        ), "PPoly requires a floating-point dtype"
        _validate_extrapolate(extrapolate, "PPoly.__init__")
        var ascending = _validate_1d_monotonic_x[Self.dtype](
            x, "PPoly.__init__"
        )

        if c.ndim != 2:
            raise ScijoError.shape("c must be a 2-D array", "PPoly.__init__")
        if c.shape[0] < 1:
            raise ScijoError.shape(
                "c must have at least 1 row (order >= 1)", "PPoly.__init__"
            )
        if c.shape[1] != x.size - 1:
            raise ScijoError.shape(
                "c.shape[1] must equal x.size - 1", "PPoly.__init__"
            )

        self.c = c.copy()
        self.x = x.copy()
        self.extrapolate = extrapolate
        self._ascending = ascending

    def _find_interval(self, t: Scalar[Self.dtype]) raises -> Tuple[Int, Bool]:
        """Return `(interval_index, in_bounds)` for query point `t`."""
        var m = self.x.size - 1
        var x0 = self.x.item(0)
        var xm = self.x.item(m)

        if self._ascending:
            if t < x0:
                return (0, False)
            if t > xm:
                return (m - 1, False)
            if t == xm:
                return (m - 1, True)
            var lo = 0
            var hi = m
            while hi - lo > 1:
                var mid = (lo + hi) // 2
                if self.x.item(mid) <= t:
                    lo = mid
                else:
                    hi = mid
            return (lo, True)
        else:
            if t > x0:
                return (0, False)
            if t < xm:
                return (m - 1, False)
            if t == xm:
                return (m - 1, True)
            var lo = 0
            var hi = m
            while hi - lo > 1:
                var mid = (lo + hi) // 2
                if self.x.item(mid) >= t:
                    lo = mid
                else:
                    hi = mid
            return (lo, True)

    def _wrap_periodic(
        self, t: Scalar[Self.dtype]
    ) raises -> Scalar[Self.dtype]:
        """Wrap `t` into the primary domain `[x[0], x[-1])`."""
        var x0 = self.x.item(0)
        var xm = self.x.item(self.x.size - 1)
        var period = xm - x0
        var u = (t - x0) / period
        return x0 + (u - floor(u)) * period

    def _eval_single(
        self,
        xq: Scalar[Self.dtype],
        nu: Int,
        extrap: String,
    ) raises -> Scalar[Self.dtype]:
        """Evaluate the `nu`-th derivative at a single scalar `xq`."""
        if isnan(xq):
            return nan[Self.dtype]()

        if nu < 0:
            var anti = self.antiderivative(-nu)
            return anti._eval_single(xq, 0, extrap)

        var t = xq
        if extrap == "periodic":
            t = self._wrap_periodic(xq)

        var res = self._find_interval(t)
        var idx = res[0]
        var in_bounds = res[1]

        if extrap == "false" and not in_bounds:
            return nan[Self.dtype]()

        var k = self.c.shape[0]
        if nu >= k:
            return Scalar[Self.dtype](0.0)

        var dx = t - self.x.item(idx)
        var val = Scalar[Self.dtype](0.0)
        for j in range(k - nu):
            var p = k - 1 - j
            var factor = Scalar[Self.dtype](1.0)
            for d in range(nu):
                factor *= Scalar[Self.dtype](p - d)
            val = val * dx + self.c.item(j, idx) * factor
        return val

    def __call__(
        self,
        xq: Scalar[Self.dtype],
        nu: Int = 0,
        extrapolate: Optional[String] = None,
    ) raises -> Scalar[Self.dtype]:
        """Evaluate the piecewise polynomial or its `nu`-th derivative at `xq`.

        Args:
            xq: Scalar query point.
            nu: Derivative order (negative values evaluate antiderivatives).
            extrapolate: Optional override for extrapolation mode.

        Returns:
            Evaluated scalar value.

        Raises:
            ScijoError: If `extrapolate` is invalid.
        """
        var extrap = extrapolate.value() if extrapolate else self.extrapolate
        _validate_extrapolate(extrap, "PPoly.__call__")
        return self._eval_single(xq, nu, extrap)

    def __call__(
        self,
        xq: NDArray[Self.dtype],
        nu: Int = 0,
        extrapolate: Optional[String] = None,
    ) raises -> NDArray[Self.dtype]:
        """Evaluate the piecewise polynomial or its `nu`-th derivative at array `xq`.

        Args:
            xq: Array of query points.
            nu: Derivative order (negative values evaluate antiderivatives).
            extrapolate: Optional override for extrapolation mode.

        Returns:
            Array of evaluated values with the same shape as `xq`.

        Raises:
            ScijoError: If `extrapolate` is invalid.
        """
        var extrap = extrapolate.value() if extrapolate else self.extrapolate
        _validate_extrapolate(extrap, "PPoly.__call__")
        var result = zeros[Self.dtype](xq.shape)
        for i in range(xq.size):
            result.store(i, val=self._eval_single(xq.load(i), nu, extrap))
        return result^

    def derivative(self, nu: Int = 1) raises -> PPoly[Self.dtype]:
        """Construct a new piecewise polynomial representing the `nu`-th derivative.

        Args:
            nu: Order of derivative. Negative values delegate to `antiderivative`.

        Returns:
            A new `PPoly` representing the derivative.

        Raises:
            ScijoError: If construction fails.
        """
        if nu < 0:
            return self.antiderivative(-nu)
        if nu == 0:
            return PPoly[Self.dtype](self.c, self.x, self.extrapolate)

        var k = self.c.shape[0]
        var m = self.c.shape[1]
        if nu >= k:
            var c_zero = zeros[Self.dtype](Shape(1, m))
            return PPoly[Self.dtype](c_zero, self.x, self.extrapolate)

        var k_new = k - nu
        var c_new = zeros[Self.dtype](Shape(k_new, m))
        for j in range(k_new):
            var p = k - 1 - j
            var factor = Scalar[Self.dtype](1.0)
            for d in range(nu):
                factor *= Scalar[Self.dtype](p - d)
            for i in range(m):
                c_new.store(j * m + i, val=self.c.item(j, i) * factor)

        return PPoly[Self.dtype](c_new, self.x, self.extrapolate)

    def antiderivative(self, nu: Int = 1) raises -> PPoly[Self.dtype]:
        """Construct a new piecewise polynomial representing the `nu`-th antiderivative.

        The antiderivative is continuous across breakpoints and vanishes at `x[0]`.

        Args:
            nu: Order of antiderivative. Negative values delegate to `derivative`.

        Returns:
            A new `PPoly` representing the antiderivative.

        Raises:
            ScijoError: If construction fails.
        """
        if nu < 0:
            return self.derivative(-nu)
        var extrap = self.extrapolate
        if extrap == "periodic":
            extrap = "true"
        if nu == 0:
            return PPoly[Self.dtype](self.c, self.x, extrap)

        var cur_c = self.c.copy()
        var m = cur_c.shape[1]
        for _ in range(nu):
            var k = cur_c.shape[0]
            var next_c = zeros[Self.dtype](Shape(k + 1, m))
            for j in range(k):
                var denom = Scalar[Self.dtype](k - j)
                for i in range(m):
                    next_c.store(j * m + i, val=cur_c.item(j, i) / denom)
            next_c.store(k * m + 0, val=Scalar[Self.dtype](0.0))
            for i in range(1, m):
                var dx = self.x.item(i) - self.x.item(i - 1)
                var val = _eval_horner_local[Self.dtype](next_c, i - 1, dx)
                next_c.store(k * m + i, val=val)
            cur_c = next_c^

        return PPoly[Self.dtype](cur_c, self.x, extrap)

    def integrate(
        self,
        a: Scalar[Self.dtype],
        b: Scalar[Self.dtype],
        extrapolate: Optional[String] = None,
    ) raises -> Scalar[Self.dtype]:
        """Compute the definite integral of the piecewise polynomial from `a` to `b`.

        Args:
            a: Lower integration bound.
            b: Upper integration bound.
            extrapolate: Optional override for extrapolation mode.

        Returns:
            Definite integral value from `a` to `b`.

        Raises:
            ScijoError: If `extrapolate` is invalid.
        """
        var extrap = extrapolate.value() if extrapolate else self.extrapolate
        _validate_extrapolate(extrap, "PPoly.integrate")

        if isnan(a) or isnan(b):
            return nan[Self.dtype]()

        var anti = self.antiderivative(1)
        if extrap == "periodic":
            var x0 = self.x.item(0)
            var xm = self.x.item(self.x.size - 1)
            var period = xm - x0
            var full_int = anti._eval_single(xm, 0, "true") - anti._eval_single(
                x0, 0, "true"
            )
            var ua = (a - x0) / period
            var ub = (b - x0) / period
            var na = floor(ua)
            var nb = floor(ub)
            var a_wrap = x0 + (ua - na) * period
            var b_wrap = x0 + (ub - nb) * period
            return (
                (nb - na) * full_int
                + anti._eval_single(b_wrap, 0, "true")
                - anti._eval_single(a_wrap, 0, "true")
            )

        return anti._eval_single(b, 0, extrap) - anti._eval_single(a, 0, extrap)

    def roots(
        self,
        discontinuity: Bool = True,
        extrapolate: Optional[String] = None,
    ) raises -> NDArray[Self.dtype] where Self.dtype.is_floating_point():
        """Find real roots of the piecewise polynomial.

        Args:
            discontinuity: If `True`, include breakpoints where the function
                changes sign across a jump discontinuity.
            extrapolate: Optional override for extrapolation mode (`'true'`
                searches beyond `[x[0], x[-1]]` on the end intervals).

        Returns:
            Sorted, deduplicated 1-D array of real roots.

        Raises:
            ScijoError: If `extrapolate` is invalid or eigenvalue root-finding fails.
        """
        var extrap = extrapolate.value() if extrapolate else self.extrapolate
        _validate_extrapolate(extrap, "PPoly.roots")

        var k = self.c.shape[0]
        var m = self.c.shape[1]
        var found = List[Scalar[Self.dtype]]()

        for i in range(m):
            var xi = self.x.item(i)
            var x_next = self.x.item(i + 1)
            var h = x_next - xi
            var tol_b = Scalar[Self.dtype](1e-14) * max(
                Scalar[Self.dtype](1.0), abs(h)
            )

            # Determine active s = t - xi bounds for this interval
            var check_lo = True
            var check_hi = True
            if extrap == "true":
                if i == 0:
                    check_lo = False
                if i == m - 1:
                    check_hi = False

            var s_lo = Scalar[Self.dtype](0.0) if self._ascending else h
            var s_hi = h if self._ascending else Scalar[Self.dtype](0.0)

            # Strip leading zero coefficients
            var lead = 0
            while lead < k and self.c.item(lead, i) == 0.0:
                lead += 1
            var deg = k - 1 - lead

            var cand_s = List[Scalar[Self.dtype]]()
            if deg == 1:
                var c0 = self.c.item(lead, i)
                var c1 = self.c.item(lead + 1, i)
                cand_s.append(-c1 / c0)
            elif deg == 2:
                var a = self.c.item(lead, i)
                var b = self.c.item(lead + 1, i)
                var c_term = self.c.item(lead + 2, i)
                var disc = b * b - 4.0 * a * c_term
                if disc >= 0.0:
                    var sq = sqrt(disc)
                    if b == 0.0:
                        var r = sq / (2.0 * abs(a))
                        cand_s.append(-r)
                        cand_s.append(r)
                    else:
                        var q = -0.5 * (b + copysign(sq, b))
                        cand_s.append(q / a)
                        if q != 0.0:
                            cand_s.append(c_term / q)
            elif deg == 3:
                var lead_val = self.c.item(lead, i)
                var b = self.c.item(lead + 1, i) / lead_val
                var c_term = self.c.item(lead + 2, i) / lead_val
                var d_term = self.c.item(lead + 3, i) / lead_val
                var coeffs = List[Scalar[Self.dtype]](capacity=4)
                coeffs.append(Scalar[Self.dtype](1.0))
                coeffs.append(b)
                coeffs.append(c_term)
                coeffs.append(d_term)

                # Depressed cubic t^3 + p*t + q = 0 with s = t - b/3
                var b3 = b / 3.0
                var p = c_term - b * b / 3.0
                var q = (2.0 * b * b * b) / 27.0 - (b * c_term) / 3.0 + d_term
                var disc = (q * q) / 4.0 + (p * p * p) / 27.0

                var raw_roots = List[Scalar[Self.dtype]]()
                if disc > 0.0:
                    var sq = sqrt(disc)
                    var u_arg = -q / 2.0 + sq
                    var v_arg = -q / 2.0 - sq
                    var u = copysign(
                        Scalar[Self.dtype](Float64(abs(u_arg)) ** (1.0 / 3.0)),
                        u_arg,
                    )
                    var v = copysign(
                        Scalar[Self.dtype](Float64(abs(v_arg)) ** (1.0 / 3.0)),
                        v_arg,
                    )
                    raw_roots.append(u + v - b3)
                elif disc == 0.0:
                    if p == 0.0 and q == 0.0:
                        raw_roots.append(-b3)
                    else:
                        var u_arg = -q / 2.0
                        var u = copysign(
                            Scalar[Self.dtype](
                                Float64(abs(u_arg)) ** (1.0 / 3.0)
                            ),
                            u_arg,
                        )
                        raw_roots.append(2.0 * u - b3)
                        raw_roots.append(-u - b3)
                else:
                    # Three distinct real roots (Viète trigonometric form)
                    var r_mag = sqrt(-p / 3.0)
                    var cos_arg = (-q / 2.0) / (r_mag * r_mag * r_mag)
                    if cos_arg > 1.0:
                        cos_arg = 1.0
                    elif cos_arg < -1.0:
                        cos_arg = -1.0
                    var phi = acos(cos_arg)
                    var two_pi_3 = Scalar[Self.dtype](2.0943951023931953)
                    raw_roots.append(2.0 * r_mag * cos(phi / 3.0) - b3)
                    raw_roots.append(
                        2.0 * r_mag * cos(phi / 3.0 + two_pi_3) - b3
                    )
                    raw_roots.append(
                        2.0 * r_mag * cos(phi / 3.0 + 2.0 * two_pi_3) - b3
                    )

                for r_idx in range(len(raw_roots)):
                    var sr = raw_roots[r_idx]
                    for _ in range(5):
                        var pv = _eval_poly_and_deriv[Self.dtype](coeffs, sr)
                        if pv[1] != 0.0:
                            sr = sr - pv[0] / pv[1]
                    cand_s.append(sr)
            elif deg >= 4:
                var coeffs = List[Scalar[Self.dtype]](capacity=deg + 1)
                var lead_val = self.c.item(lead, i)
                var max_c = Scalar[Self.dtype](1.0)
                for j in range(lead, k):
                    var cv = self.c.item(j, i) / lead_val
                    coeffs.append(cv)
                    if abs(cv) > max_c:
                        max_c = abs(cv)

                # Build (deg, deg) companion matrix
                var comp = zeros[Self.dtype](Shape(deg, deg))
                for col in range(deg):
                    comp.store(0 * deg + col, val=-coeffs[col + 1])
                for row in range(1, deg):
                    comp.store(
                        row * deg + (row - 1), val=Scalar[Self.dtype](1.0)
                    )

                var eigs = eigvals[Self.dtype](comp)
                for r_idx in range(deg):
                    var ev = eigs.item(r_idx)
                    if abs(ev.im) < 1e-10:
                        var sr = ev.re
                        # Newton polish
                        for _ in range(5):
                            var pv = _eval_poly_and_deriv[Self.dtype](
                                coeffs, sr
                            )
                            if pv[1] != 0.0:
                                sr = sr - pv[0] / pv[1]
                        var check = _eval_poly_and_deriv[Self.dtype](coeffs, sr)
                        if abs(check[0]) <= Scalar[Self.dtype](
                            1e-7
                        ) * max_c * max(Scalar[Self.dtype](1.0), abs(sr)):
                            cand_s.append(sr)

            for r_idx in range(len(cand_s)):
                var s = cand_s[r_idx]
                if check_lo and s < s_lo - tol_b:
                    continue
                if check_hi and s > s_hi + tol_b:
                    continue
                if check_lo and abs(s - s_lo) <= tol_b:
                    s = s_lo
                elif check_hi and abs(s - s_hi) <= tol_b:
                    s = s_hi
                found.append(xi + s)

        if discontinuity:
            for i in range(1, m):
                var dx_prev = self.x.item(i) - self.x.item(i - 1)
                var val_left = _eval_horner_local[Self.dtype](
                    self.c, i - 1, dx_prev
                )
                var val_right = self.c.item(k - 1, i)
                if (val_left > 0.0 and val_right < 0.0) or (
                    val_left < 0.0 and val_right > 0.0
                ):
                    found.append(self.x.item(i))

        # Sort ascending (insertion sort, typically small)
        for i in range(1, len(found)):
            var key = found[i]
            var j = i - 1
            while j >= 0 and found[j] > key:
                found[j + 1] = found[j]
                j -= 1
            found[j + 1] = key

        # Deduplicate
        var dedup = List[Scalar[Self.dtype]]()
        var dedup_tol = Scalar[Self.dtype](1e-13)
        for i in range(len(found)):
            if (
                len(dedup) == 0
                or abs(found[i] - dedup[len(dedup) - 1]) > dedup_tol
            ):
                dedup.append(found[i])

        var res_arr = zeros[Self.dtype](Shape(len(dedup)))
        for i in range(len(dedup)):
            res_arr.store(i, val=dedup[i])
        return res_arr^


# ===----------------------------------------------------------------------=== #
# CubicHermiteSpline
# ===----------------------------------------------------------------------=== #


struct CubicHermiteSpline[dtype: DType = DType.float64](Copyable, Movable):
    """Piecewise cubic Hermite interpolator matching values and first derivatives.

    Parameters:
        dtype: The floating-point data type. Defaults to `DType.float64`.
    """

    var pp: PPoly[Self.dtype]
    """Underlying `PPoly` representation."""
    var c: NDArray[Self.dtype]
    """Polynomial coefficients of shape `(4, x.size - 1)`."""
    var x: NDArray[Self.dtype]
    """Breakpoints of shape `(x.size,)`."""

    def __init__(
        out self,
        x: NDArray[Self.dtype],
        y: NDArray[Self.dtype],
        dydx: NDArray[Self.dtype],
        extrapolate: String = "true",
    ) raises:
        """Construct a piecewise cubic Hermite spline.

        Args:
            x: 1-D strictly monotonic finite array of breakpoints.
            y: 1-D array of function values at `x`.
            dydx: 1-D array of first derivatives at `x`.
            extrapolate: Extrapolation mode (`'true'`, `'false'`, or `'periodic'`).

        Raises:
            ScijoError: If array shapes/lengths mismatch, `x` is invalid, or
                `extrapolate` is invalid.
        """
        comptime assert (
            Self.dtype.is_floating_point()
        ), "CubicHermiteSpline requires a floating-point dtype"
        _ = _validate_1d_monotonic_x[Self.dtype](
            x, "CubicHermiteSpline.__init__"
        )
        if y.ndim != 1 or dydx.ndim != 1:
            raise ScijoError.shape(
                "y and dydx must be 1-D arrays", "CubicHermiteSpline.__init__"
            )
        if y.size != x.size or dydx.size != x.size:
            raise ScijoError.shape(
                "x, y, and dydx must have the same length",
                "CubicHermiteSpline.__init__",
            )

        var coeffs = _build_hermite_coeffs[Self.dtype](x, y, dydx)
        self.pp = PPoly[Self.dtype](coeffs, x, extrapolate)
        self.c = self.pp.c.copy()
        self.x = self.pp.x.copy()

    def as_ppoly(self) raises -> PPoly[Self.dtype]:
        """Return a `PPoly` copy of this spline.

        Returns:
            A `PPoly` with the same coefficients, breakpoints, and extrapolation.

        Raises:
            ScijoError: If copy construction fails.
        """
        return PPoly[Self.dtype](self.pp.c, self.pp.x, self.pp.extrapolate)

    def __call__(
        self,
        xq: Scalar[Self.dtype],
        nu: Int = 0,
        extrapolate: Optional[String] = None,
    ) raises -> Scalar[Self.dtype]:
        """Evaluate the spline or its `nu`-th derivative at scalar `xq`.

        Args:
            xq: Scalar query point.
            nu: Derivative order.
            extrapolate: Optional extrapolation mode override.

        Returns:
            Evaluated scalar value.

        Raises:
            ScijoError: If `extrapolate` is invalid.
        """
        return self.pp(xq, nu, extrapolate)

    def __call__(
        self,
        xq: NDArray[Self.dtype],
        nu: Int = 0,
        extrapolate: Optional[String] = None,
    ) raises -> NDArray[Self.dtype]:
        """Evaluate the spline or its `nu`-th derivative at array `xq`.

        Args:
            xq: Array of query points.
            nu: Derivative order.
            extrapolate: Optional extrapolation mode override.

        Returns:
            Array of evaluated values with the same shape as `xq`.

        Raises:
            ScijoError: If `extrapolate` is invalid.
        """
        return self.pp(xq, nu, extrapolate)

    def derivative(self, nu: Int = 1) raises -> PPoly[Self.dtype]:
        """Return the `nu`-th derivative as a `PPoly`.

        Args:
            nu: Derivative order.

        Returns:
            `PPoly` representing the derivative.

        Raises:
            ScijoError: If construction fails.
        """
        return self.pp.derivative(nu)

    def antiderivative(self, nu: Int = 1) raises -> PPoly[Self.dtype]:
        """Return the `nu`-th antiderivative as a `PPoly`.

        Args:
            nu: Antiderivative order.

        Returns:
            `PPoly` representing the antiderivative.

        Raises:
            ScijoError: If construction fails.
        """
        return self.pp.antiderivative(nu)

    def integrate(
        self,
        a: Scalar[Self.dtype],
        b: Scalar[Self.dtype],
        extrapolate: Optional[String] = None,
    ) raises -> Scalar[Self.dtype]:
        """Compute the definite integral from `a` to `b`.

        Args:
            a: Lower integration bound.
            b: Upper integration bound.
            extrapolate: Optional extrapolation mode override.

        Returns:
            Definite integral from `a` to `b`.

        Raises:
            ScijoError: If `extrapolate` is invalid.
        """
        return self.pp.integrate(a, b, extrapolate)

    def roots(
        self,
        discontinuity: Bool = True,
        extrapolate: Optional[String] = None,
    ) raises -> NDArray[Self.dtype] where Self.dtype.is_floating_point():
        """Find real roots of the spline.

        Args:
            discontinuity: Whether to check sign changes at discontinuities.
            extrapolate: Optional extrapolation mode override.

        Returns:
            Sorted, deduplicated 1-D array of real roots.

        Raises:
            ScijoError: If root-finding fails or `extrapolate` is invalid.
        """
        return self.pp.roots(discontinuity, extrapolate)


# ===----------------------------------------------------------------------=== #
# CubicSpline
# ===----------------------------------------------------------------------=== #


def _solve_cubic_slopes_explicit[
    dtype: DType
](
    x: NDArray[dtype],
    y: NDArray[dtype],
    bc_left: Tuple[Int, Scalar[dtype]],
    bc_right: Tuple[Int, Scalar[dtype]],
    location: String,
) raises -> NDArray[dtype]:
    """Solve for nodal slopes `s_i = S'(x_i)` with explicit `(order, val)` BCs.
    """
    var l_ord = bc_left[0]
    var l_val = bc_left[1]
    var r_ord = bc_right[0]
    var r_val = bc_right[1]
    if (l_ord != 1 and l_ord != 2) or (r_ord != 1 and r_ord != 2):
        raise ScijoError.invalid_argument(
            "Explicit boundary condition derivative order must be 1 or 2",
            location,
        )

    var n = x.size
    var ab = zeros[dtype](Shape(3, n))
    var rhs = zeros[dtype](Shape(n))

    var h0 = x.item(1) - x.item(0)
    var d0 = (y.item(1) - y.item(0)) / h0
    if l_ord == 1:
        ab.store(1 * n + 0, val=Scalar[dtype](1.0))
        rhs.store(0, val=l_val)
    else:
        ab.store(1 * n + 0, val=Scalar[dtype](2.0))
        ab.store(0 * n + 1, val=Scalar[dtype](1.0))
        rhs.store(0, val=3.0 * d0 - 0.5 * h0 * l_val)

    for i in range(1, n - 1):
        var h_prev = x.item(i) - x.item(i - 1)
        var h_curr = x.item(i + 1) - x.item(i)
        var d_prev = (y.item(i) - y.item(i - 1)) / h_prev
        var d_curr = (y.item(i + 1) - y.item(i)) / h_curr
        ab.store(2 * n + (i - 1), val=h_curr)
        ab.store(1 * n + i, val=2.0 * (h_prev + h_curr))
        ab.store(0 * n + (i + 1), val=h_prev)
        rhs.store(i, val=3.0 * (h_curr * d_prev + h_prev * d_curr))

    var hn = x.item(n - 1) - x.item(n - 2)
    var dn = (y.item(n - 1) - y.item(n - 2)) / hn
    if r_ord == 1:
        ab.store(1 * n + (n - 1), val=Scalar[dtype](1.0))
        rhs.store(n - 1, val=r_val)
    else:
        ab.store(2 * n + (n - 2), val=Scalar[dtype](1.0))
        ab.store(1 * n + (n - 1), val=Scalar[dtype](2.0))
        rhs.store(n - 1, val=3.0 * dn + 0.5 * hn * r_val)

    return solve_banded[dtype]((1, 1), ab, rhs)


struct CubicSpline[dtype: DType = DType.float64](Copyable, Movable):
    """Cubic spline data interpolator.

    Interpolates data with a piecewise cubic polynomial that is twice
    continuously differentiable, supporting `'not-a-knot'`, `'natural'`,
    `'clamped'`, `'periodic'`, and explicit derivative boundary conditions.

    Parameters:
        dtype: The floating-point data type. Defaults to `DType.float64`.
    """

    var pp: PPoly[Self.dtype]
    """Underlying `PPoly` representation."""
    var c: NDArray[Self.dtype]
    """Polynomial coefficients of shape `(4, x.size - 1)`."""
    var x: NDArray[Self.dtype]
    """Breakpoints of shape `(x.size,)`."""

    def __init__(
        out self,
        x: NDArray[Self.dtype],
        y: NDArray[Self.dtype],
        bc_type: String = "not-a-knot",
        extrapolate: Optional[String] = None,
    ) raises:
        """Construct a cubic spline with a named boundary condition.

        Args:
            x: 1-D strictly monotonic finite array of breakpoints (`size >= 2`).
            y: 1-D array of function values of the same length as `x`.
            bc_type: Boundary condition type: `'not-a-knot'` (default),
                `'natural'`, `'clamped'`, or `'periodic'`.
            extrapolate: Optional extrapolation mode (`'true'`, `'false'`, or
                `'periodic'`). Defaults to `'periodic'` when `bc_type == 'periodic'`
                and `'true'` otherwise.

        Raises:
            ScijoError: If inputs are invalid, `bc_type` is unrecognized, or
                `'periodic'` is used with `n < 3` or `y[0] != y[-1]`.
        """
        comptime assert (
            Self.dtype.is_floating_point()
        ), "CubicSpline requires a floating-point dtype"
        _ = _validate_1d_monotonic_x[Self.dtype](x, "CubicSpline.__init__")
        if y.ndim != 1 or y.size != x.size:
            raise ScijoError.shape(
                "y must be a 1-D array with the same length as x",
                "CubicSpline.__init__",
            )

        var extrap: String
        if extrapolate:
            extrap = extrapolate.value()
            _validate_extrapolate(extrap, "CubicSpline.__init__")
        else:
            extrap = "periodic" if bc_type == "periodic" else "true"

        var n = x.size
        var slopes = zeros[Self.dtype](Shape(n))

        if bc_type == "natural":
            slopes = _solve_cubic_slopes_explicit[Self.dtype](
                x,
                y,
                (2, Scalar[Self.dtype](0.0)),
                (2, Scalar[Self.dtype](0.0)),
                "CubicSpline.__init__",
            )
        elif bc_type == "clamped":
            slopes = _solve_cubic_slopes_explicit[Self.dtype](
                x,
                y,
                (1, Scalar[Self.dtype](0.0)),
                (1, Scalar[Self.dtype](0.0)),
                "CubicSpline.__init__",
            )
        elif bc_type == "not-a-knot":
            if n == 2:
                var slope0 = (y.item(1) - y.item(0)) / (x.item(1) - x.item(0))
                slopes.store(0, val=slope0)
                slopes.store(1, val=slope0)
            elif n == 3:
                # Unique quadratic passing through all 3 points (c0 == 0)
                var h0 = x.item(1) - x.item(0)
                var h1 = x.item(2) - x.item(1)
                var d0 = (y.item(1) - y.item(0)) / h0
                var d1 = (y.item(2) - y.item(1)) / h1
                var a = (d1 - d0) / (h0 + h1)
                slopes.store(0, val=d0 - a * h0)
                slopes.store(1, val=d0 + a * h0)
                slopes.store(2, val=d1 + a * h1)
            else:
                var ab = zeros[Self.dtype](Shape(3, n))
                var rhs = zeros[Self.dtype](Shape(n))

                var h0 = x.item(1) - x.item(0)
                var h1 = x.item(2) - x.item(1)
                var d0 = (y.item(1) - y.item(0)) / h0
                var d1 = (y.item(2) - y.item(1)) / h1
                ab.store(1 * n + 0, val=h1 * (h0 + h1))
                ab.store(0 * n + 1, val=(h0 + h1) * (h0 + h1))
                rhs.store(
                    0,
                    val=(3.0 * h0 + 2.0 * h1) * h1 * d0 + h0 * h0 * d1,
                )

                for i in range(1, n - 1):
                    var hp = x.item(i) - x.item(i - 1)
                    var hc = x.item(i + 1) - x.item(i)
                    var dp = (y.item(i) - y.item(i - 1)) / hp
                    var dc = (y.item(i + 1) - y.item(i)) / hc
                    ab.store(2 * n + (i - 1), val=hc)
                    ab.store(1 * n + i, val=2.0 * (hp + hc))
                    ab.store(0 * n + (i + 1), val=hp)
                    rhs.store(i, val=3.0 * (hc * dp + hp * dc))

                var hm2 = x.item(n - 2) - x.item(n - 3)
                var hm1 = x.item(n - 1) - x.item(n - 2)
                var dm2 = (y.item(n - 2) - y.item(n - 3)) / hm2
                var dm1 = (y.item(n - 1) - y.item(n - 2)) / hm1
                ab.store(2 * n + (n - 2), val=(hm2 + hm1) * (hm2 + hm1))
                ab.store(1 * n + (n - 1), val=hm2 * (hm2 + hm1))
                rhs.store(
                    n - 1,
                    val=hm1 * hm1 * dm2 + (2.0 * hm2 + 3.0 * hm1) * hm2 * dm1,
                )
                slopes = solve_banded[Self.dtype]((1, 1), ab, rhs)
        elif bc_type == "periodic":
            if n < 3:
                raise ScijoError.shape(
                    "Periodic CubicSpline requires at least 3 points",
                    "CubicSpline.__init__",
                )
            if y.item(0) != y.item(n - 1):
                raise ScijoError.domain(
                    "Periodic CubicSpline requires y[0] == y[-1]",
                    "CubicSpline.__init__",
                )

            var m = n - 1
            var h0 = x.item(1) - x.item(0)
            var hm1 = x.item(n - 1) - x.item(n - 2)
            var d0 = (y.item(1) - y.item(0)) / h0
            var dm1 = (y.item(n - 1) - y.item(n - 2)) / hm1

            if m == 2:
                var h1 = hm1
                var d1 = dm1
                var a00 = 2.0 * (h1 + h0)
                var a01 = h1 + h0
                var a10 = h1 + h0
                var a11 = 2.0 * (h0 + h1)
                var b0 = 3.0 * (h1 * d0 + h0 * d1)
                var b1 = 3.0 * (h1 * d0 + h0 * d1)
                var sol2 = _solve_2x2[Self.dtype](
                    a00, a01, a10, a11, b0, b1, "CubicSpline.__init__"
                )
                slopes.store(0, val=sol2[0])
                slopes.store(1, val=sol2[1])
                slopes.store(2, val=sol2[0])
            else:
                # Cyclic tridiagonal system of size m = n - 1 solved via Sherman-Morrison
                var ab = zeros[Self.dtype](Shape(3, m))
                var rhs_u = zeros[Self.dtype](Shape(m, 2))

                var diag0 = 2.0 * (hm1 + h0)
                var gamma = -diag0
                var corner_top = h0
                var corner_bot = x.item(m - 1) - x.item(m - 2)

                ab.store(1 * m + 0, val=diag0 - gamma)
                ab.store(0 * m + 1, val=hm1)
                rhs_u.store(0 * 2 + 0, val=3.0 * (hm1 * d0 + h0 * dm1))
                rhs_u.store(0 * 2 + 1, val=gamma)

                for i in range(1, m - 1):
                    var hp = x.item(i) - x.item(i - 1)
                    var hc = x.item(i + 1) - x.item(i)
                    var dp = (y.item(i) - y.item(i - 1)) / hp
                    var dc = (y.item(i + 1) - y.item(i)) / hc
                    ab.store(2 * m + (i - 1), val=hc)
                    ab.store(1 * m + i, val=2.0 * (hp + hc))
                    ab.store(0 * m + (i + 1), val=hp)
                    rhs_u.store(i * 2 + 0, val=3.0 * (hc * dp + hp * dc))

                var hp_last = corner_bot
                var hc_last = hm1
                var dp_last = (y.item(m - 1) - y.item(m - 2)) / hp_last
                var dc_last = dm1
                ab.store(2 * m + (m - 2), val=hc_last)
                ab.store(
                    1 * m + (m - 1),
                    val=2.0 * (hp_last + hc_last)
                    - (corner_top * corner_bot) / gamma,
                )
                rhs_u.store(
                    (m - 1) * 2 + 0,
                    val=3.0 * (hc_last * dp_last + hp_last * dc_last),
                )
                rhs_u.store((m - 1) * 2 + 1, val=corner_bot)

                var yz = solve_banded[Self.dtype]((1, 1), ab, rhs_u)
                var v_dot_y = yz.item(0, 0) + (corner_top / gamma) * yz.item(
                    m - 1, 0
                )
                var v_dot_z = yz.item(0, 1) + (corner_top / gamma) * yz.item(
                    m - 1, 1
                )
                var scale = v_dot_y / (1.0 + v_dot_z)
                for i in range(m):
                    slopes.store(i, val=yz.item(i, 0) - scale * yz.item(i, 1))
                slopes.store(m, val=slopes.item(0))
        else:
            raise ScijoError.invalid_argument(
                (
                    "bc_type must be 'not-a-knot', 'natural', 'clamped', or"
                    " 'periodic'"
                ),
                "CubicSpline.__init__",
            )

        var coeffs = _build_hermite_coeffs[Self.dtype](x, y, slopes)
        self.pp = PPoly[Self.dtype](coeffs, x, extrap)
        self.c = self.pp.c.copy()
        self.x = self.pp.x.copy()

    def __init__(
        out self,
        x: NDArray[Self.dtype],
        y: NDArray[Self.dtype],
        bc_left: Tuple[Int, Scalar[Self.dtype]],
        bc_right: Tuple[Int, Scalar[Self.dtype]],
        extrapolate: Optional[String] = None,
    ) raises:
        """Construct a cubic spline with explicit endpoint derivative boundary conditions.

        Args:
            x: 1-D strictly monotonic finite array of breakpoints (`size >= 2`).
            y: 1-D array of function values of the same length as `x`.
            bc_left: Left boundary condition `(order, value)` with `order` in `{1, 2}`.
            bc_right: Right boundary condition `(order, value)` with `order` in `{1, 2}`.
            extrapolate: Optional extrapolation mode (`'true'`, `'false'`, or `'periodic'`).

        Raises:
            ScijoError: If inputs are invalid or derivative order is not 1 or 2.
        """
        comptime assert (
            Self.dtype.is_floating_point()
        ), "CubicSpline requires a floating-point dtype"
        _ = _validate_1d_monotonic_x[Self.dtype](x, "CubicSpline.__init__")
        if y.ndim != 1 or y.size != x.size:
            raise ScijoError.shape(
                "y must be a 1-D array with the same length as x",
                "CubicSpline.__init__",
            )

        var extrap = extrapolate.value() if extrapolate else "true"
        _validate_extrapolate(extrap, "CubicSpline.__init__")

        var slopes = _solve_cubic_slopes_explicit[Self.dtype](
            x, y, bc_left, bc_right, "CubicSpline.__init__"
        )
        var coeffs = _build_hermite_coeffs[Self.dtype](x, y, slopes)
        self.pp = PPoly[Self.dtype](coeffs, x, extrap)
        self.c = self.pp.c.copy()
        self.x = self.pp.x.copy()

    def as_ppoly(self) raises -> PPoly[Self.dtype]:
        """Return a `PPoly` copy of this spline.

        Returns:
            A `PPoly` with the same coefficients, breakpoints, and extrapolation.

        Raises:
            ScijoError: If copy construction fails.
        """
        return PPoly[Self.dtype](self.pp.c, self.pp.x, self.pp.extrapolate)

    def __call__(
        self,
        xq: Scalar[Self.dtype],
        nu: Int = 0,
        extrapolate: Optional[String] = None,
    ) raises -> Scalar[Self.dtype]:
        """Evaluate the spline or its `nu`-th derivative at scalar `xq`.

        Args:
            xq: Scalar query point.
            nu: Derivative order.
            extrapolate: Optional extrapolation mode override.

        Returns:
            Evaluated scalar value.

        Raises:
            ScijoError: If `extrapolate` is invalid.
        """
        return self.pp(xq, nu, extrapolate)

    def __call__(
        self,
        xq: NDArray[Self.dtype],
        nu: Int = 0,
        extrapolate: Optional[String] = None,
    ) raises -> NDArray[Self.dtype]:
        """Evaluate the spline or its `nu`-th derivative at array `xq`.

        Args:
            xq: Array of query points.
            nu: Derivative order.
            extrapolate: Optional extrapolation mode override.

        Returns:
            Array of evaluated values with the same shape as `xq`.

        Raises:
            ScijoError: If `extrapolate` is invalid.
        """
        return self.pp(xq, nu, extrapolate)

    def derivative(self, nu: Int = 1) raises -> PPoly[Self.dtype]:
        """Return the `nu`-th derivative as a `PPoly`.

        Args:
            nu: Derivative order.

        Returns:
            `PPoly` representing the derivative.

        Raises:
            ScijoError: If construction fails.
        """
        return self.pp.derivative(nu)

    def antiderivative(self, nu: Int = 1) raises -> PPoly[Self.dtype]:
        """Return the `nu`-th antiderivative as a `PPoly`.

        Args:
            nu: Antiderivative order.

        Returns:
            `PPoly` representing the antiderivative.

        Raises:
            ScijoError: If construction fails.
        """
        return self.pp.antiderivative(nu)

    def integrate(
        self,
        a: Scalar[Self.dtype],
        b: Scalar[Self.dtype],
        extrapolate: Optional[String] = None,
    ) raises -> Scalar[Self.dtype]:
        """Compute the definite integral from `a` to `b`.

        Args:
            a: Lower integration bound.
            b: Upper integration bound.
            extrapolate: Optional extrapolation mode override.

        Returns:
            Definite integral from `a` to `b`.

        Raises:
            ScijoError: If `extrapolate` is invalid.
        """
        return self.pp.integrate(a, b, extrapolate)

    def roots(
        self,
        discontinuity: Bool = True,
        extrapolate: Optional[String] = None,
    ) raises -> NDArray[Self.dtype] where Self.dtype.is_floating_point():
        """Find real roots of the spline.

        Args:
            discontinuity: Whether to check sign changes at discontinuities.
            extrapolate: Optional extrapolation mode override.

        Returns:
            Sorted, deduplicated 1-D array of real roots.

        Raises:
            ScijoError: If root-finding fails or `extrapolate` is invalid.
        """
        return self.pp.roots(discontinuity, extrapolate)


# ===----------------------------------------------------------------------=== #
# BarycentricInterpolator
# ===----------------------------------------------------------------------=== #


def _compute_barycentric_weights[
    dtype: DType
](xi: NDArray[dtype], location: String) raises -> NDArray[dtype]:
    """Compute capacity-scaled barycentric Lagrange weights."""
    var n = xi.size
    var wi = zeros[dtype](Shape(n))
    if n == 1:
        wi.store(0, val=Scalar[dtype](1.0))
        return wi^

    var x_min = xi.item(0)
    var x_max = xi.item(0)
    for i in range(1, n):
        var v = xi.item(i)
        if v < x_min:
            x_min = v
        if v > x_max:
            x_max = v

    var c = (x_max - x_min) / 4.0
    if c == 0.0:
        c = Scalar[dtype](1.0)

    for j in range(n):
        var prod = Scalar[dtype](1.0)
        var xj = xi.item(j)
        for k in range(n):
            if k != j:
                var diff = (xj - xi.item(k)) / c
                if diff == 0.0:
                    raise ScijoError.domain(
                        "xi must not contain duplicate nodes", location
                    )
                prod *= diff
        wi.store(j, val=Scalar[dtype](1.0) / prod)

    return wi^


struct BarycentricInterpolator[dtype: DType = DType.float64](Copyable, Movable):
    """Numerically stable barycentric Lagrange polynomial interpolator.

    Uses capacity scaling `(max(xi) - min(xi)) / 4` (Berrut & Trefethen 2004,
    *SIAM Review* 46(3):501-517) to avoid overflow and underflow for large
    node counts.

    Parameters:
        dtype: The floating-point data type. Defaults to `DType.float64`.
    """

    var xi: NDArray[Self.dtype]
    """Interpolation nodes of shape `(n,)`."""
    var yi: NDArray[Self.dtype]
    """Function values at `xi` of shape `(n,)`."""
    var wi: NDArray[Self.dtype]
    """Barycentric weights of shape `(n,)`."""

    def __init__(
        out self,
        xi: NDArray[Self.dtype],
        yi: NDArray[Self.dtype],
    ) raises:
        """Initialize a barycentric Lagrange interpolator.

        Args:
            xi: 1-D finite array of distinct interpolation nodes (`size >= 1`).
            yi: 1-D array of function values of the same length as `xi`.

        Raises:
            ScijoError: If shapes mismatch, `xi` is empty, nonfinite, or has duplicates.
        """
        comptime assert (
            Self.dtype.is_floating_point()
        ), "BarycentricInterpolator requires a floating-point dtype"
        if xi.ndim != 1 or yi.ndim != 1:
            raise ScijoError.shape(
                "xi and yi must be 1-D arrays",
                "BarycentricInterpolator.__init__",
            )
        if xi.size < 1 or xi.size != yi.size:
            raise ScijoError.shape(
                "xi and yi must have the same non-zero length",
                "BarycentricInterpolator.__init__",
            )
        for i in range(xi.size):
            if not isfinite(xi.item(i)):
                raise ScijoError.domain(
                    "xi must contain only finite values",
                    "BarycentricInterpolator.__init__",
                )

        self.xi = xi.copy()
        self.yi = yi.copy()
        self.wi = _compute_barycentric_weights[Self.dtype](
            self.xi, "BarycentricInterpolator.__init__"
        )

    def _eval_scalar(self, x: Scalar[Self.dtype]) raises -> Scalar[Self.dtype]:
        """Evaluate the interpolant at scalar `x`."""
        if isnan(x):
            return nan[Self.dtype]()
        var n = self.xi.size
        var num = Scalar[Self.dtype](0.0)
        var den = Scalar[Self.dtype](0.0)
        for j in range(n):
            var xj = self.xi.item(j)
            if x == xj:
                return self.yi.item(j)
            var term = self.wi.item(j) / (x - xj)
            num += term * self.yi.item(j)
            den += term
        return num / den

    def _deriv_scalar(
        self, x: Scalar[Self.dtype], der: Int
    ) raises -> Scalar[Self.dtype]:
        """Evaluate the `der`-th derivative at scalar `x` via Leibniz recurrence.
        """
        if der < 0:
            raise ScijoError.invalid_argument(
                "der must be >= 0", "BarycentricInterpolator.derivative"
            )
        if der == 0:
            return self._eval_scalar(x)
        if isnan(x):
            return nan[Self.dtype]()
        var n = self.xi.size
        if n == 1:
            return Scalar[Self.dtype](0.0)

        # Check for exact node match
        var node_idx = -1
        for j in range(n):
            if x == self.xi.item(j):
                node_idx = j
                break

        var p_derivs = List[Scalar[Self.dtype]](capacity=der + 1)
        var D_derivs = List[Scalar[Self.dtype]](capacity=der + 1)
        var N_derivs = List[Scalar[Self.dtype]](capacity=der + 1)

        if node_idx >= 0:
            var xm = self.xi.item(node_idx)
            var wm = self.wi.item(node_idx)
            var ym = self.yi.item(node_idx)
            p_derivs.append(ym)
            D_derivs.append(wm)
            N_derivs.append(wm * ym)

            var fact = Scalar[Self.dtype](1.0)
            for s in range(1, der + 1):
                fact *= Scalar[Self.dtype](s)
                var sign = Scalar[Self.dtype](1.0) if (s % 2 == 1) else Scalar[
                    Self.dtype
                ](-1.0)
                var d_sum = Scalar[Self.dtype](0.0)
                var n_sum = Scalar[Self.dtype](0.0)
                for j in range(n):
                    if j != node_idx:
                        var diff = xm - self.xi.item(j)
                        var pow_d = Scalar[Self.dtype](1.0)
                        for _ in range(s):
                            pow_d *= diff
                        var w_term = self.wi.item(j) / pow_d
                        d_sum += w_term
                        n_sum += w_term * self.yi.item(j)
                D_derivs.append(sign * fact * d_sum)
                N_derivs.append(sign * fact * n_sum)
        else:
            var d0 = Scalar[Self.dtype](0.0)
            var n0 = Scalar[Self.dtype](0.0)
            for j in range(n):
                var t = self.wi.item(j) / (x - self.xi.item(j))
                d0 += t
                n0 += t * self.yi.item(j)
            p_derivs.append(n0 / d0)
            D_derivs.append(d0)
            N_derivs.append(n0)

            var fact = Scalar[Self.dtype](1.0)
            for s in range(1, der + 1):
                fact *= Scalar[Self.dtype](s)
                var sign = Scalar[Self.dtype](1.0) if (s % 2 == 0) else Scalar[
                    Self.dtype
                ](-1.0)
                var d_sum = Scalar[Self.dtype](0.0)
                var n_sum = Scalar[Self.dtype](0.0)
                for j in range(n):
                    var diff = x - self.xi.item(j)
                    var pow_d = Scalar[Self.dtype](1.0)
                    for _ in range(s + 1):
                        pow_d *= diff
                    var w_term = self.wi.item(j) / pow_d
                    d_sum += w_term
                    n_sum += w_term * self.yi.item(j)
                D_derivs.append(sign * fact * d_sum)
                N_derivs.append(sign * fact * n_sum)

        # Leibniz rule: sum_{r=0}^k binom(k, r) * p^{(r)} * D^{(k-r)} = N^{(k)}
        for k in range(1, der + 1):
            var rhs = N_derivs[k]
            var binom = Scalar[Self.dtype](1.0)
            for r in range(k):
                rhs -= binom * p_derivs[r] * D_derivs[k - r]
                binom = (
                    binom
                    * Scalar[Self.dtype](k - r)
                    / Scalar[Self.dtype](r + 1)
                )
            p_derivs.append(rhs / D_derivs[0])

        return p_derivs[der]

    def __call__(self, x: Scalar[Self.dtype]) raises -> Scalar[Self.dtype]:
        """Evaluate the barycentric interpolant at scalar `x`.

        Args:
            x: Scalar query point.

        Returns:
            Interpolated scalar value.

        Raises:
            ScijoError: If evaluation fails.
        """
        return self._eval_scalar(x)

    def __call__(self, x: NDArray[Self.dtype]) raises -> NDArray[Self.dtype]:
        """Evaluate the barycentric interpolant at array `x`.

        Args:
            x: Array of query points.

        Returns:
            Array of interpolated values with the same shape as `x`.

        Raises:
            ScijoError: If evaluation fails.
        """
        var result = zeros[Self.dtype](x.shape)
        for i in range(x.size):
            result.store(i, val=self._eval_scalar(x.load(i)))
        return result^

    def derivative(
        self, x: Scalar[Self.dtype], der: Int = 1
    ) raises -> Scalar[Self.dtype]:
        """Evaluate the `der`-th derivative of the interpolant at scalar `x`.

        Args:
            x: Scalar query point.
            der: Nonnegative derivative order (defaults to 1).

        Returns:
            Derivative value at `x`.

        Raises:
            ScijoError: If `der < 0`.
        """
        return self._deriv_scalar(x, der)

    def derivative(
        self, x: NDArray[Self.dtype], der: Int = 1
    ) raises -> NDArray[Self.dtype]:
        """Evaluate the `der`-th derivative of the interpolant at array `x`.

        Args:
            x: Array of query points.
            der: Nonnegative derivative order (defaults to 1).

        Returns:
            Array of derivative values with the same shape as `x`.

        Raises:
            ScijoError: If `der < 0`.
        """
        if der < 0:
            raise ScijoError.invalid_argument(
                "der must be >= 0", "BarycentricInterpolator.derivative"
            )
        var result = zeros[Self.dtype](x.shape)
        for i in range(x.size):
            result.store(i, val=self._deriv_scalar(x.load(i), der))
        return result^

    def set_yi(mut self, yi: NDArray[Self.dtype]) raises:
        """Update the function values `yi` without recomputing barycentric weights.

        Args:
            yi: 1-D array of new function values matching `xi.size`.

        Raises:
            ScijoError: If `yi` is not 1-D or its length differs from `xi.size`.
        """
        if yi.ndim != 1 or yi.size != self.xi.size:
            raise ScijoError.shape(
                "yi must be 1-D with the same length as xi",
                "BarycentricInterpolator.set_yi",
            )
        self.yi = yi.copy()

    def add_xi(
        mut self, xi_new: NDArray[Self.dtype], yi_new: NDArray[Self.dtype]
    ) raises:
        """Append new nodes `(xi_new, yi_new)` and update barycentric weights.

        Args:
            xi_new: 1-D finite array of new distinct interpolation nodes.
            yi_new: 1-D array of function values at `xi_new`.

        Raises:
            ScijoError: If shapes mismatch, `xi_new` is nonfinite, or duplicate
                nodes are introduced.
        """
        if xi_new.ndim != 1 or yi_new.ndim != 1:
            raise ScijoError.shape(
                "xi_new and yi_new must be 1-D arrays",
                "BarycentricInterpolator.add_xi",
            )
        if xi_new.size != yi_new.size:
            raise ScijoError.shape(
                "xi_new and yi_new must have the same length",
                "BarycentricInterpolator.add_xi",
            )
        if xi_new.size == 0:
            return
        for i in range(xi_new.size):
            if not isfinite(xi_new.item(i)):
                raise ScijoError.domain(
                    "xi_new must contain only finite values",
                    "BarycentricInterpolator.add_xi",
                )

        var n_old = self.xi.size
        var n_new = n_old + xi_new.size
        var xi_comb = zeros[Self.dtype](Shape(n_new))
        var yi_comb = zeros[Self.dtype](Shape(n_new))
        for i in range(n_old):
            xi_comb.store(i, val=self.xi.item(i))
            yi_comb.store(i, val=self.yi.item(i))
        for i in range(xi_new.size):
            xi_comb.store(n_old + i, val=xi_new.item(i))
            yi_comb.store(n_old + i, val=yi_new.item(i))

        var wi_comb = _compute_barycentric_weights[Self.dtype](
            xi_comb, "BarycentricInterpolator.add_xi"
        )
        self.xi = xi_comb^
        self.yi = yi_comb^
        self.wi = wi_comb^
