# ===----------------------------------------------------------------------=== #
# SciJo: B-Spline Interpolation for Mojo
# Distributed under the Apache 2.0 License.
# ===----------------------------------------------------------------------=== #
"""B-Spline Interpolation (`scijo.interpolate.bspline`)
======================================================
Univariate B-splines (`BSpline`, `make_interp_spline`, `make_lsq_spline`) and
2-D tensor-product B-spline interpolation (`RectBivariateSpline`), matching
SciPy 1.18.1 conventions.
"""

# ===----------------------------------------------------------------------=== #
# Stdlib
# ===----------------------------------------------------------------------=== #
from std.math import floor, isfinite, isnan
from std.utils.numerics import nan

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
from scijo.linalg.solvers_ext import lu_factor, lu_solve, solve_banded
from scijo.linalg.solving import lstsq, solve


# ===----------------------------------------------------------------------=== #
# Internal Helpers
# ===----------------------------------------------------------------------=== #


def _validate_extrapolate(extrapolate: String, context: String) raises:
    """Validates the extrapolate mode string.

    Args:
        extrapolate: Extrapolation mode (`"true"`, `"false"`, or `"periodic"`).
        context: Caller name for error reporting.

    Raises:
        ScijoError: If `extrapolate` is not one of `"true"`, `"false"`, or
            `"periodic"`.
    """
    if (
        extrapolate != "true"
        and extrapolate != "false"
        and extrapolate != "periodic"
    ):
        raise ScijoError.invalid_argument(
            "extrapolate must be 'true', 'false', or 'periodic'", context
        )


def _validate_knots[
    dtype: DType
](t: NDArray[dtype], k: Int, context: String) raises:
    """Validates a 1-D non-decreasing finite knot vector.

    Parameters:
        dtype: The floating-point data type.

    Args:
        t: Knot vector.
        k: Spline degree.
        context: Caller name for error reporting.

    Raises:
        ScijoError: If `k < 0`, `t` is not 1-D, `t` has fewer than `2*k + 2`
            elements, or `t` contains non-finite or decreasing values.
    """
    if k < 0:
        raise ScijoError.invalid_argument(
            "spline degree k must be >= 0", context
        )
    if t.ndim != 1:
        raise ScijoError.shape("knot vector t must be 1-D", context)
    if t.size < 2 * k + 2:
        raise ScijoError.shape(
            "knot vector t must have at least 2 * k + 2 elements", context
        )
    for i in range(t.size):
        var val = t.item(i)
        if not isfinite(val):
            raise ScijoError.domain("knot vector t must be finite", context)
        if i > 0 and val < t.item(i - 1):
            raise ScijoError.domain(
                "knot vector t must be non-decreasing", context
            )


def _validate_strictly_increasing[
    dtype: DType
](x: NDArray[dtype], name: String, context: String) raises:
    """Validates a 1-D strictly increasing finite coordinate array.

    Parameters:
        dtype: The floating-point data type.

    Args:
        x: Coordinate array.
        name: Variable name for error messages.
        context: Caller name for error reporting.

    Raises:
        ScijoError: If `x` is not 1-D, contains non-finite values, or is not
            strictly increasing.
    """
    if x.ndim != 1:
        raise ScijoError.shape(name + " must be 1-D", context)
    for i in range(x.size):
        var val = x.item(i)
        if not isfinite(val):
            raise ScijoError.domain(name + " must be finite", context)
        if i > 0 and val <= x.item(i - 1):
            raise ScijoError.domain(
                name + " must be strictly increasing", context
            )


def _find_interval[
    dtype: DType
](t: NDArray[dtype], k: Int, n: Int, x: Scalar[dtype]) -> Int:
    """Finds knot span index `mu` in `[k, n - 1]` for de Boor evaluation.

    Parameters:
        dtype: The floating-point data type.

    Args:
        t: Knot vector of length `n + k + 1`.
        k: Spline degree.
        n: Number of basis functions (`t.size - k - 1`).
        x: Evaluation point.

    Returns:
        Interval index `mu` in `[k, n - 1]`.
    """
    if x < t.unsafe_load(k):
        var mu = k
        while mu < n - 1 and t.unsafe_load(mu) == t.unsafe_load(mu + 1):
            mu += 1
        return mu
    if x >= t.unsafe_load(n):
        var mu = n - 1
        if k > 0:
            while mu > k and t.unsafe_load(mu) == t.unsafe_load(mu + 1):
                mu -= 1
        return mu

    var lo = k
    var hi = n
    while hi - lo > 1:
        var mid = (lo + hi) // 2
        if t.unsafe_load(mid) <= x:
            lo = mid
        else:
            hi = mid
    return lo


def _de_boor[
    dtype: DType
](
    t: NDArray[dtype],
    c: NDArray[dtype],
    k: Int,
    mu: Int,
    x: Scalar[dtype],
) -> Scalar[dtype]:
    """Evaluates a B-spline at `x` using de Boor's algorithm.

    Parameters:
        dtype: The floating-point data type.

    Args:
        t: Knot vector.
        c: Coefficient vector.
        k: Spline degree.
        mu: Knot span index in `[k, n - 1]`.
        x: Evaluation point.

    Returns:
        The spline value at `x`.
    """
    var d = List[Scalar[dtype]](capacity=k + 1)
    for j in range(k + 1):
        d.append(c.unsafe_load(mu - k + j))

    for r in range(1, k + 1):
        for j in range(k, r - 1, -1):
            var t_left = t.unsafe_load(mu - k + j)
            var t_right = t.unsafe_load(mu + 1 + j - r)
            var denom = t_right - t_left
            var alpha: Scalar[dtype] = 0.0
            if denom != 0:
                alpha = (x - t_left) / denom
            d[j] = (Scalar[dtype](1.0) - alpha) * d[j - 1] + alpha * d[j]

    return d[k]


def _eval_basis[
    dtype: DType
](t: NDArray[dtype], k: Int, mu: Int, x: Scalar[dtype],) -> List[Scalar[dtype]]:
    """Evaluates the `k + 1` nonzero B-spline basis functions at `x`.

    Computes `B_{mu - k, k}(x), ..., B_{mu, k}(x)` via Cox-de Boor recurrence.

    Parameters:
        dtype: The floating-point data type.

    Args:
        t: Knot vector.
        k: Spline degree.
        mu: Knot span index in `[k, n - 1]`.
        x: Evaluation point.

    Returns:
        List of `k + 1` basis values.
    """
    var b = List[Scalar[dtype]](capacity=k + 1)
    b.append(1.0)
    for j in range(1, k + 1):
        var saved: Scalar[dtype] = 0.0
        for r in range(j):
            var delta_r = t.unsafe_load(mu + r + 1) - x
            var delta_l = x - t.unsafe_load(mu + r + 1 - j)
            var denom = delta_r + delta_l
            var term: Scalar[dtype] = 0.0
            if denom != 0:
                term = b[r] / denom
            b[r] = saved + delta_r * term
            saved = delta_l * term
        b.append(saved)
    return b^


def _eval_basis_derivs[
    dtype: DType
](
    t: NDArray[dtype],
    k: Int,
    mu: Int,
    x: Scalar[dtype],
    d: Int,
) -> List[
    Scalar[dtype]
]:
    """Evaluates the `d`-th derivatives of the `k + 1` nonzero B-spline basis
    functions `B_{mu - k, k}^{(d)}(x), ..., B_{mu, k}^{(d)}(x)`.

    Parameters:
        dtype: The floating-point data type.

    Args:
        t: Knot vector.
        k: Spline degree.
        mu: Knot span index in `[k, n - 1]`.
        x: Evaluation point.
        d: Derivative order (`0 <= d <= k`).

    Returns:
        List of `k + 1` basis derivative values.
    """
    if d == 0:
        return _eval_basis[dtype](t, k, mu, x)

    # Evaluate degree k - d basis functions at x: B_{mu - (k - d) + r, k - d}(x)
    # Note: the knot span mu for x is still valid because mu is determined by t[mu] <= x < t[mu+1].
    var k0 = k - d
    var b0 = _eval_basis[dtype](t, k0, mu, x)

    # Apply the B-spline derivative recurrence d times to lift from degree k0 to k.
    # At step deg (from k0+1 to k), B_{i, deg}^{(deg - k0)}(x) =
    #   deg * (B_{i, deg-1}^{(deg-1-k0)} / (t[i+deg] - t[i])
    #        - B_{i+1, deg-1}^{(deg-1-k0)} / (t[i+deg+1] - t[i+1]))
    var cur = List[Scalar[dtype]](capacity=k + 1)
    for r in range(k0 + 1):
        cur.append(b0[r])

    for deg in range(k0 + 1, k + 1):
        var nxt = List[Scalar[dtype]](capacity=deg + 1)
        var factor = Scalar[dtype](deg)
        for r in range(deg + 1):
            var i = mu - deg + r
            var val: Scalar[dtype] = 0.0
            if r > 0:
                var denom1 = t.unsafe_load(i + deg) - t.unsafe_load(i)
                if denom1 != 0:
                    val += factor * cur[r - 1] / denom1
            if r < deg:
                var denom2 = t.unsafe_load(i + deg + 1) - t.unsafe_load(i + 1)
                if denom2 != 0:
                    val -= factor * cur[r] / denom2
            nxt.append(val)
        cur = nxt^

    return cur^


def _not_a_knot_knots[
    dtype: DType
](x: NDArray[dtype], k: Int) raises -> NDArray[dtype]:
    """Constructs the default SciPy not-a-knot vector for interpolation.

    Parameters:
        dtype: The floating-point data type.

    Args:
        x: Strictly increasing data abscissae of length `n`.
        k: Spline degree (`k >= 0`).

    Returns:
        Knot vector of length `n + k + 1`.
    """
    var n = x.size
    var t = zeros[dtype](Shape(n + k + 1))
    if k == 0:
        for i in range(n):
            t.store(i, val=x.item(i))
        t.store(n, val=x.item(n - 1))
        return t^

    var x0 = x.item(0)
    var xn = x.item(n - 1)
    for i in range(k + 1):
        t.store(i, val=x0)
        t.store(n + i, val=xn)

    if k % 2 == 1:
        var m = (k - 1) // 2
        for i in range(m + 1, n - m - 1):
            t.store(k + 1 + i - (m + 1), val=x.item(i))
    else:
        var half = k // 2
        for i in range(half, n - half - 1):
            var mid = (x.item(i) + x.item(i + 1)) * Scalar[dtype](0.5)
            t.store(k + 1 + i - half, val=mid)

    return t^


# ===----------------------------------------------------------------------=== #
# BSpline
# ===----------------------------------------------------------------------=== #


struct BSpline[dtype: DType = DType.float64](Copyable, Movable):
    """Univariate spline in the B-spline basis.

    Represents a spline of degree `k` on a non-decreasing knot vector `t` of
    length `n + k + 1` with `n` coefficients `c`:
    `S(x) = sum_{j=0}^{n-1} c[j] * B_{j, k}(x)`.

    Parameters:
        dtype: The floating-point data type. Defaults to `DType.float64`.
    """

    var t: NDArray[Self.dtype]
    """Non-decreasing knot vector of length `n + k + 1`."""
    var c: NDArray[Self.dtype]
    """Spline coefficients of length `>= n`."""
    var k: Int
    """Spline degree (`k >= 0`)."""
    var extrapolate: String
    """Extrapolation mode: `'true'`, `'false'`, or `'periodic'`."""

    def __init__(
        out self,
        t: NDArray[Self.dtype],
        c: NDArray[Self.dtype],
        k: Int,
        extrapolate: String = "true",
    ) raises:
        """Constructs a `BSpline` from knots, coefficients, and degree.

        Args:
            t: 1-D non-decreasing finite knot vector of length `n + k + 1`.
            c: 1-D coefficient vector of length at least `n = t.size - k - 1`.
            k: Non-negative spline degree.
            extrapolate: Extrapolation mode (`"true"`, `"false"`, or
                `"periodic"`).

        Raises:
            ScijoError: If inputs fail shape, domain, or argument validation.
        """
        comptime assert (
            Self.dtype.is_floating_point()
        ), "SciJo [BSpline]: dtype must be floating-point"
        _validate_extrapolate(extrapolate, "BSpline.__init__")
        _validate_knots[Self.dtype](t, k, "BSpline.__init__")
        if c.ndim != 1:
            raise ScijoError.shape(
                "coefficient array c must be 1-D", "BSpline.__init__"
            )
        var n = t.size - k - 1
        if c.size < n:
            raise ScijoError.shape(
                (
                    "coefficient array c must have at least t.size - k - 1"
                    " elements"
                ),
                "BSpline.__init__",
            )
        self.t = t.copy()
        self.c = c.copy()
        self.k = k
        self.extrapolate = extrapolate

    def _wrap_periodic(
        self, x: Scalar[Self.dtype]
    ) raises -> Scalar[Self.dtype]:
        """Wraps `x` into the periodic domain `[t[k], t[n])`."""
        var n = self.t.size - self.k - 1
        var a = self.t.unsafe_load(self.k)
        var b = self.t.unsafe_load(n)
        var period = b - a
        if period <= 0:
            raise ScijoError.domain(
                "periodic domain [t[k], t[n]] must have positive width",
                "BSpline",
            )
        var rem = (x - a) % period
        if rem < 0:
            rem += period
        var wrapped = a + rem
        if wrapped >= b:
            wrapped = a
        return wrapped

    def __call__(
        self,
        xq: Scalar[Self.dtype],
        nu: Int = 0,
        extrapolate: Optional[String] = None,
    ) raises -> Scalar[Self.dtype]:
        """Evaluates the B-spline or its `nu`-th derivative at a scalar point.

        Args:
            xq: Query coordinate.
            nu: Derivative order (`nu < 0` evaluates the `(-nu)`-th
                antiderivative).
            extrapolate: Optional override for extrapolation mode (`"true"`,
                `"false"`, or `"periodic"`).

        Returns:
            Evaluated spline (or derivative/antiderivative) value at `xq`.

        Raises:
            ScijoError: If `extrapolate` is invalid or periodic domain width
                is non-positive.
        """
        var extrap = extrapolate.value() if extrapolate else self.extrapolate
        _validate_extrapolate(extrap, "BSpline.__call__")

        if isnan(xq):
            return nan[Self.dtype]()

        if nu < 0:
            return self.antiderivative(-nu)(xq, 0, Optional[String](extrap))

        if nu > self.k:
            var n = self.t.size - self.k - 1
            if extrap == "false":
                if xq < self.t.unsafe_load(self.k) or xq > self.t.unsafe_load(
                    n
                ):
                    return nan[Self.dtype]()
            return Scalar[Self.dtype](0.0)

        if nu > 0:
            return self.derivative(nu)(xq, 0, Optional[String](extrap))

        var n = self.t.size - self.k - 1
        var a = self.t.unsafe_load(self.k)
        var b = self.t.unsafe_load(n)
        var x = xq
        if extrap == "false":
            if x < a or x > b:
                return nan[Self.dtype]()
        elif extrap == "periodic":
            x = self._wrap_periodic(x)

        var mu = _find_interval[Self.dtype](self.t, self.k, n, x)
        return _de_boor[Self.dtype](self.t, self.c, self.k, mu, x)

    def __call__(
        self,
        xq: NDArray[Self.dtype],
        nu: Int = 0,
        extrapolate: Optional[String] = None,
    ) raises -> NDArray[Self.dtype]:
        """Evaluates the B-spline or its `nu`-th derivative at array points.

        Args:
            xq: Array of query coordinates.
            nu: Derivative order (`nu < 0` evaluates the `(-nu)`-th
                antiderivative).
            extrapolate: Optional override for extrapolation mode (`"true"`,
                `"false"`, or `"periodic"`).

        Returns:
            Array of evaluated values with the same shape as `xq`.

        Raises:
            ScijoError: If `extrapolate` is invalid or periodic domain width
                is non-positive.
        """
        var extrap = extrapolate.value() if extrapolate else self.extrapolate
        _validate_extrapolate(extrap, "BSpline.__call__")

        if nu < 0:
            return self.antiderivative(-nu)(xq, 0, Optional[String](extrap))
        if nu > 0 and nu <= self.k:
            return self.derivative(nu)(xq, 0, Optional[String](extrap))

        var result = zeros[Self.dtype](xq.shape)
        var n = self.t.size - self.k - 1
        var a = self.t.unsafe_load(self.k)
        var b = self.t.unsafe_load(n)

        if nu > self.k:
            for i in range(xq.size):
                var xi = xq.unsafe_load(i)
                if isnan(xi) or (extrap == "false" and (xi < a or xi > b)):
                    result.store(i, val=nan[Self.dtype]())
            return result^

        for i in range(xq.size):
            var xi = xq.unsafe_load(i)
            if isnan(xi):
                result.store(i, val=nan[Self.dtype]())
                continue
            var x = xi
            if extrap == "false":
                if x < a or x > b:
                    result.store(i, val=nan[Self.dtype]())
                    continue
            elif extrap == "periodic":
                x = self._wrap_periodic(x)
            var mu = _find_interval[Self.dtype](self.t, self.k, n, x)
            result.store(
                i, val=_de_boor[Self.dtype](self.t, self.c, self.k, mu, x)
            )
        return result^

    def derivative(self, nu: Int = 1) raises -> BSpline[Self.dtype]:
        """Constructs a new `BSpline` representing the `nu`-th derivative.

        Args:
            nu: Derivative order (`nu <= k`). If negative, returns the
                `(-nu)`-th antiderivative.

        Returns:
            A `BSpline` of degree `k - nu`.

        Raises:
            ScijoError: If `nu > k`.
        """
        if nu < 0:
            return self.antiderivative(-nu)
        if nu == 0:
            return BSpline[Self.dtype](self.t, self.c, self.k, self.extrapolate)
        if nu > self.k:
            raise ScijoError.invalid_argument(
                "Order of derivative must be <= spline degree k",
                "BSpline.derivative",
            )

        var cur_t = self.t.copy()
        var cur_c = self.c.copy()
        var cur_k = self.k

        for _ in range(nu):
            var n = cur_t.size - cur_k - 1
            var new_k = cur_k - 1
            var new_t = zeros[Self.dtype](Shape(cur_t.size - 2))
            for i in range(cur_t.size - 2):
                new_t.store(i, val=cur_t.unsafe_load(i + 1))

            var new_c = zeros[Self.dtype](Shape(n - 1))
            var k_scalar = Scalar[Self.dtype](cur_k)
            for i in range(n - 1):
                var dt = cur_t.unsafe_load(i + cur_k + 1) - cur_t.unsafe_load(
                    i + 1
                )
                if dt != 0:
                    var val = (
                        k_scalar
                        * (cur_c.unsafe_load(i + 1) - cur_c.unsafe_load(i))
                        / dt
                    )
                    new_c.store(i, val=val)

            cur_t = new_t^
            cur_c = new_c^
            cur_k = new_k

        return BSpline[Self.dtype](cur_t, cur_c, cur_k, self.extrapolate)

    def antiderivative(self, nu: Int = 1) raises -> BSpline[Self.dtype]:
        """Constructs a new `BSpline` representing the `nu`-th antiderivative.

        Args:
            nu: Antiderivative order. If negative, returns the `(-nu)`-th
                derivative.

        Returns:
            A `BSpline` of degree `k + nu`.

        Raises:
            ScijoError: If `-nu > k` when `nu < 0`.
        """
        if nu < 0:
            return self.derivative(-nu)
        if nu == 0:
            return BSpline[Self.dtype](self.t, self.c, self.k, self.extrapolate)

        var cur_t = self.t.copy()
        var cur_c = self.c.copy()
        var cur_k = self.k

        for _ in range(nu):
            var n = cur_t.size - cur_k - 1
            var new_k = cur_k + 1
            var new_t = zeros[Self.dtype](Shape(cur_t.size + 2))
            new_t.store(0, val=cur_t.unsafe_load(0))
            for i in range(cur_t.size):
                new_t.store(i + 1, val=cur_t.unsafe_load(i))
            new_t.store(cur_t.size + 1, val=cur_t.unsafe_load(cur_t.size - 1))

            var new_c = zeros[Self.dtype](Shape(n + 1))
            var inv_kp1 = Scalar[Self.dtype](1.0) / Scalar[Self.dtype](
                cur_k + 1
            )
            var acc: Scalar[Self.dtype] = 0.0
            new_c.store(0, val=acc)
            for i in range(1, n + 1):
                var dt = cur_t.unsafe_load(i + cur_k) - cur_t.unsafe_load(i - 1)
                acc += cur_c.unsafe_load(i - 1) * dt * inv_kp1
                new_c.store(i, val=acc)

            cur_t = new_t^
            cur_c = new_c^
            cur_k = new_k

        return BSpline[Self.dtype](cur_t, cur_c, cur_k, self.extrapolate)

    def integrate(
        self,
        a: Scalar[Self.dtype],
        b: Scalar[Self.dtype],
        extrapolate: Optional[String] = None,
    ) raises -> Scalar[Self.dtype]:
        """Computes the definite integral of the B-spline over `[a, b]`.

        Args:
            a: Lower limit of integration.
            b: Upper limit of integration.
            extrapolate: Optional override for extrapolation mode (`"true"`,
                `"false"`, or `"periodic"`).

        Returns:
            Definite integral from `a` to `b`.

        Raises:
            ScijoError: If `extrapolate` is invalid or periodic domain width
                is non-positive.
        """
        var extrap = extrapolate.value() if extrapolate else self.extrapolate
        _validate_extrapolate(extrap, "BSpline.integrate")

        if isnan(a) or isnan(b):
            return nan[Self.dtype]()

        var n = self.t.size - self.k - 1
        var t_min = self.t.unsafe_load(self.k)
        var t_max = self.t.unsafe_load(n)
        var anti = self.antiderivative(1)

        if extrap == "false":
            var aa = a
            var bb = b
            if aa < t_min:
                aa = t_min
            elif aa > t_max:
                aa = t_max
            if bb < t_min:
                bb = t_min
            elif bb > t_max:
                bb = t_max
            return anti(bb, 0, Optional[String]("true")) - anti(
                aa, 0, Optional[String]("true")
            )

        if extrap == "periodic":
            var period = t_max - t_min
            if period <= 0:
                raise ScijoError.domain(
                    "periodic domain [t[k], t[n]] must have positive width",
                    "BSpline.integrate",
                )
            var full = anti(t_max, 0, Optional[String]("true")) - anti(
                t_min, 0, Optional[String]("true")
            )
            var na = floor((a - t_min) / period)
            var nb = floor((b - t_min) / period)
            var ra = a - na * period
            var rb = b - nb * period
            return (nb - na) * full + (
                anti(rb, 0, Optional[String]("true"))
                - anti(ra, 0, Optional[String]("true"))
            )

        return anti(b, 0, Optional[String]("true")) - anti(
            a, 0, Optional[String]("true")
        )

    @staticmethod
    def basis_element(
        t: NDArray[Self.dtype], extrapolate: String = "true"
    ) raises -> BSpline[Self.dtype]:
        """Constructs a single B-spline basis element on local knots `t`.

        Args:
            t: 1-D non-decreasing knot vector of length `k + 2` (`t.size >= 2`).
            extrapolate: Extrapolation mode (`"true"`, `"false"`, or
                `"periodic"`).

        Returns:
            A `BSpline` of degree `k = t.size - 2` representing the single
            basis function `B(x; t)`.

        Raises:
            ScijoError: If `t` is invalid or `extrapolate` is invalid.
        """
        _validate_extrapolate(extrapolate, "BSpline.basis_element")
        if t.ndim != 1 or t.size < 2:
            raise ScijoError.shape(
                "t must be a 1-D array with at least 2 knots",
                "BSpline.basis_element",
            )
        for i in range(t.size):
            var val = t.item(i)
            if not isfinite(val):
                raise ScijoError.domain(
                    "knot vector t must be finite", "BSpline.basis_element"
                )
            if i > 0 and val < t.item(i - 1):
                raise ScijoError.domain(
                    "knot vector t must be non-decreasing",
                    "BSpline.basis_element",
                )

        var k = t.size - 2
        var t_full = zeros[Self.dtype](Shape(t.size + 2 * k))
        var t0 = t.unsafe_load(0)
        var tn = t.unsafe_load(t.size - 1)
        for i in range(k):
            t_full.store(i, val=t0)
            t_full.store(k + t.size + i, val=tn)
        for i in range(t.size):
            t_full.store(k + i, val=t.unsafe_load(i))

        var n = t_full.size - k - 1
        var c = zeros[Self.dtype](Shape(n))
        c.store(k, val=Scalar[Self.dtype](1.0))
        return BSpline[Self.dtype](t_full, c, k, extrapolate)

    @staticmethod
    def design_matrix(
        x: NDArray[Self.dtype],
        t: NDArray[Self.dtype],
        k: Int,
        extrapolate: Bool = False,
    ) raises -> NDArray[Self.dtype]:
        """Constructs the B-spline collocation / design matrix.

        Entry `(i, j)` equals `B_{j, k}(x[i])`.

        Args:
            x: 1-D query points of length `m`.
            t: 1-D non-decreasing knot vector of length `n + k + 1`.
            k: Non-negative spline degree.
            extrapolate: Whether to extrapolate points outside `[t[k], t[n]]`.
                If `False`, out-of-bounds points raise `ScijoError.domain`.

        Returns:
            2-D `NDArray` of shape `(m, n)` where `n = t.size - k - 1`.

        Raises:
            ScijoError: If inputs are invalid or `x` is out of bounds when
                `extrapolate` is `False`.
        """
        _validate_knots[Self.dtype](t, k, "BSpline.design_matrix")
        if x.ndim != 1:
            raise ScijoError.shape(
                "x must be a 1-D array", "BSpline.design_matrix"
            )

        var n = t.size - k - 1
        var m = x.size
        var t_min = t.unsafe_load(k)
        var t_max = t.unsafe_load(n)
        var mat = zeros[Self.dtype](Shape(m, n))

        for i in range(m):
            var xi = x.unsafe_load(i)
            if not isfinite(xi):
                raise ScijoError.domain(
                    "x must contain only finite values",
                    "BSpline.design_matrix",
                )
            if not extrapolate and (xi < t_min or xi > t_max):
                raise ScijoError.domain(
                    (
                        "x contains values outside [t[k], t[n]] with"
                        " extrapolate=False"
                    ),
                    "BSpline.design_matrix",
                )
            var mu = _find_interval[Self.dtype](t, k, n, xi)
            var b = _eval_basis[Self.dtype](t, k, mu, xi)
            for r in range(k + 1):
                mat.store(i * n + (mu - k + r), val=b[r])

        return mat^


# ===----------------------------------------------------------------------=== #
# make_interp_spline & make_lsq_spline
# ===----------------------------------------------------------------------=== #


def make_interp_spline[
    dtype: DType = DType.float64
](
    x: NDArray[dtype],
    y: NDArray[dtype],
    k: Int = 3,
    t: Optional[NDArray[dtype]] = None,
    bc_type: String = "not-a-knot",
) raises -> BSpline[dtype]:
    """Computes an interpolating B-spline for data `(x, y)`.

    Parameters:
        dtype: The floating-point data type. Defaults to `DType.float64`.

    Args:
        x: 1-D strictly increasing abscissae of length `n`.
        y: 1-D ordinate values of length `n`.
        k: Spline degree (`k >= 0`). Defaults to `3`.
        t: Optional 1-D knot vector. If `None`, constructs SciPy-compatible
            knots for the given `k` and `bc_type`.
        bc_type: Boundary condition type (`"not-a-knot"`, `"natural"`,
            `"clamped"`, or `"periodic"`). `"natural"`, `"clamped"`, and
            `"periodic"` are supported for `k == 3`.

    Returns:
        An interpolating `BSpline[dtype]`.

    Raises:
        ScijoError: If inputs are invalid, `x.size < k + 1`, or `bc_type` is
            unsupported for `k`.
    """
    comptime assert (
        dtype.is_floating_point()
    ), "SciJo [make_interp_spline]: dtype must be floating-point"
    _validate_strictly_increasing[dtype](x, "x", "make_interp_spline")
    if y.ndim != 1 or y.size != x.size:
        raise ScijoError.shape(
            "y must be 1-D with the same length as x", "make_interp_spline"
        )
    if k < 0:
        raise ScijoError.invalid_argument(
            "spline degree k must be >= 0", "make_interp_spline"
        )
    var n = x.size
    if n < k + 1:
        raise ScijoError.shape(
            "need at least k + 1 data points", "make_interp_spline"
        )

    if (
        bc_type != "not-a-knot"
        and bc_type != "natural"
        and bc_type != "clamped"
        and bc_type != "periodic"
    ):
        raise ScijoError.invalid_argument(
            "bc_type must be 'not-a-knot', 'natural', 'clamped', or 'periodic'",
            "make_interp_spline",
        )

    if bc_type != "not-a-knot" and k != 3:
        raise ScijoError.invalid_argument(
            "bc_type other than 'not-a-knot' is only supported for k == 3",
            "make_interp_spline",
        )

    # Custom knot vector provided
    if t:
        var knots = t.value().copy()
        _validate_knots[dtype](knots, k, "make_interp_spline")
        var n_coeff = knots.size - k - 1
        if n_coeff != n:
            raise ScijoError.shape(
                "custom knot vector t must satisfy t.size - k - 1 == x.size",
                "make_interp_spline",
            )
        var A = BSpline[dtype].design_matrix(x, knots, k, extrapolate=False)
        var c = solve[dtype](A, y)
        return BSpline[dtype](knots, c, k, "true")

    # k == 0 or k == 1: coefficients are simply y
    if k == 0 or k == 1:
        var knots = _not_a_knot_knots[dtype](x, k)
        return BSpline[dtype](knots, y, k, "true")

    # k == 3 with natural / clamped BCs
    if k == 3 and (bc_type == "natural" or bc_type == "clamped"):
        var knots = zeros[dtype](Shape(n + 6))
        var x0 = x.unsafe_load(0)
        var xn = x.unsafe_load(n - 1)
        for i in range(4):
            knots.store(i, val=x0)
            knots.store(n + 2 + i, val=xn)
        for i in range(1, n - 1):
            knots.store(3 + i, val=x.unsafe_load(i))

        var n_sys = n + 2
        var l = 3
        var u = 3
        var ab = zeros[dtype](Shape(l + u + 1, n_sys))
        var rhs = zeros[dtype](Shape(n_sys))

        var d_order = 2 if bc_type == "natural" else 1
        # Row 0: left BC at x[0]
        var mu0 = _find_interval[dtype](knots, 3, n_sys, x0)
        var b0 = _eval_basis_derivs[dtype](knots, 3, mu0, x0, d_order)
        for r in range(4):
            var col = mu0 - 3 + r
            ab.store((u + 0 - col) * n_sys + col, val=b0[r])
        rhs.store(0, val=Scalar[dtype](0.0))

        # Rows 1..n: interpolation S(x[i]) = y[i]
        for i in range(n):
            var xi = x.unsafe_load(i)
            var mu = _find_interval[dtype](knots, 3, n_sys, xi)
            var b = _eval_basis[dtype](knots, 3, mu, xi)
            var row = i + 1
            for r in range(4):
                var col = mu - 3 + r
                ab.store((u + row - col) * n_sys + col, val=b[r])
            rhs.store(row, val=y.unsafe_load(i))

        # Row n + 1: right BC at x[n - 1]
        var mun = _find_interval[dtype](knots, 3, n_sys, xn)
        var bn = _eval_basis_derivs[dtype](knots, 3, mun, xn, d_order)
        var last_row = n + 1
        for r in range(4):
            var col = mun - 3 + r
            ab.store((u + last_row - col) * n_sys + col, val=bn[r])
        rhs.store(last_row, val=Scalar[dtype](0.0))

        var c = solve_banded[dtype]((l, u), ab, rhs)
        return BSpline[dtype](knots, c, 3, "true")

    # k == 3 with periodic BC
    if k == 3 and bc_type == "periodic":
        if y.unsafe_load(0) != y.unsafe_load(n - 1):
            raise ScijoError.domain(
                "y[0] must equal y[-1] for periodic boundary conditions",
                "make_interp_spline",
            )
        var knots = zeros[dtype](Shape(n + 6))
        var x0 = x.unsafe_load(0)
        var xn = x.unsafe_load(n - 1)
        var period = xn - x0
        for i in range(n):
            knots.store(3 + i, val=x.unsafe_load(i))
        # Left 3 knots wrapped periodically
        for i in range(3):
            var idx = (n - 1) - (3 - i)
            while idx < 0:
                idx += n - 1
            var shift = (3 - i - 1) // (n - 1) + 1
            knots.store(
                i, val=x.unsafe_load(idx) - Scalar[dtype](shift) * period
            )
        # Right 3 knots wrapped periodically
        for i in range(3):
            var idx = (i + 1) % (n - 1)
            var shift = (i + 1) // (n - 1) + 1
            if i + 1 < n - 1:
                shift = 1
            knots.store(
                3 + n + i,
                val=x.unsafe_load(idx) + Scalar[dtype](shift) * period,
            )

        var m = n - 1
        var n_coeff = n + 2
        var A = zeros[dtype](Shape(m, m))
        var rhs = zeros[dtype](Shape(m))
        for i in range(m):
            var xi = x.unsafe_load(i)
            var mu = _find_interval[dtype](knots, 3, n_coeff, xi)
            var b = _eval_basis[dtype](knots, 3, mu, xi)
            for r in range(4):
                var col = (mu - 3 + r) % m
                var cur = A.item(i, col)
                A.store(i * m + col, val=cur + b[r])
            rhs.store(i, val=y.unsafe_load(i))

        var c_red = solve[dtype](A, rhs)
        var c = zeros[dtype](Shape(n_coeff))
        for i in range(n_coeff):
            c.store(i, val=c_red.unsafe_load(i % m))
        return BSpline[dtype](knots, c, 3, "periodic")

    # General not-a-knot for k >= 2
    var knots = _not_a_knot_knots[dtype](x, k)
    var ab = zeros[dtype](Shape(2 * k + 1, n))
    for i in range(n):
        var xi = x.unsafe_load(i)
        var mu = _find_interval[dtype](knots, k, n, xi)
        var b = _eval_basis[dtype](knots, k, mu, xi)
        for r in range(k + 1):
            var col = mu - k + r
            ab.store((k + i - col) * n + col, val=b[r])

    var c = solve_banded[dtype]((k, k), ab, y)
    return BSpline[dtype](knots, c, k, "true")


def make_lsq_spline[
    dtype: DType = DType.float64
](
    x: NDArray[dtype],
    y: NDArray[dtype],
    t: NDArray[dtype],
    k: Int = 3,
    w: Optional[NDArray[dtype]] = None,
) raises -> BSpline[dtype]:
    """Computes a weighted least-squares B-spline approximation.

    Parameters:
        dtype: The floating-point data type. Defaults to `DType.float64`.

    Args:
        x: 1-D strictly increasing abscissae of length `m`.
        y: 1-D ordinate values of length `m`.
        t: 1-D non-decreasing knot vector of length `n + k + 1`.
        k: Non-negative spline degree. Defaults to `3`.
        w: Optional 1-D positive weights of length `m`.

    Returns:
        A `BSpline[dtype]` minimizing `sum_i (w[i] * (y[i] - S(x[i])))^2`.

    Raises:
        ScijoError: If inputs fail shape or domain validation, or `m < n`.
    """
    comptime assert (
        dtype.is_floating_point()
    ), "SciJo [make_lsq_spline]: dtype must be floating-point"
    _validate_strictly_increasing[dtype](x, "x", "make_lsq_spline")
    _validate_knots[dtype](t, k, "make_lsq_spline")
    if y.ndim != 1 or y.size != x.size:
        raise ScijoError.shape(
            "y must be 1-D with the same length as x", "make_lsq_spline"
        )

    var m = x.size
    var n = t.size - k - 1
    if m < n:
        raise ScijoError.shape(
            "number of data points must be >= t.size - k - 1",
            "make_lsq_spline",
        )

    var A = BSpline[dtype].design_matrix(x, t, k, extrapolate=False)
    var b = y.copy()

    if w:
        var wv = w.value().copy()
        if wv.ndim != 1 or wv.size != m:
            raise ScijoError.shape(
                "weights w must be 1-D with the same length as x",
                "make_lsq_spline",
            )
        for i in range(m):
            var wi = wv.unsafe_load(i)
            if not isfinite(wi) or wi <= 0:
                raise ScijoError.domain(
                    "weights w must be finite and positive", "make_lsq_spline"
                )
            b.store(i, val=b.unsafe_load(i) * wi)
            for j in range(n):
                A.store(i * n + j, val=A.unsafe_load(i * n + j) * wi)

    var c = lstsq[dtype](A, b)
    return BSpline[dtype](t, c, k, "true")


# ===----------------------------------------------------------------------=== #
# RectBivariateSpline
# ===----------------------------------------------------------------------=== #


struct RectBivariateSpline[dtype: DType = DType.float64](Copyable, Movable):
    """Bivariate B-spline interpolation over a rectangular grid.

    Constructs a tensor-product B-spline of degrees `(kx, ky)` interpolating
    `z[i, j]` on the strictly increasing grid `(x[i], y[j])`. Out-of-bounds
    queries are clamped to `[x[0], x[-1]] x [y[0], y[-1]]`, matching SciPy's
    `RectBivariateSpline` convention.

    Parameters:
        dtype: The floating-point data type. Defaults to `DType.float64`.
    """

    var x: NDArray[Self.dtype]
    """1-D strictly increasing x-grid coordinates."""
    var y: NDArray[Self.dtype]
    """1-D strictly increasing y-grid coordinates."""
    var tx: NDArray[Self.dtype]
    """Knot vector along the x-axis."""
    var ty: NDArray[Self.dtype]
    """Knot vector along the y-axis."""
    var c: NDArray[Self.dtype]
    """2-D B-spline coefficient matrix of shape `(nx, ny)`."""
    var kx: Int
    """Spline degree along the x-axis."""
    var ky: Int
    """Spline degree along the y-axis."""

    def __init__(
        out self,
        x: NDArray[Self.dtype],
        y: NDArray[Self.dtype],
        z: NDArray[Self.dtype],
        kx: Int = 3,
        ky: Int = 3,
    ) raises:
        """Constructs a `RectBivariateSpline` on a rectangular grid.

        Args:
            x: 1-D strictly increasing x-coordinates of length `nx`.
            y: 1-D strictly increasing y-coordinates of length `ny`.
            z: 2-D values of shape `(nx, ny)`.
            kx: Spline degree in x (`1 <= kx <= 5`). Defaults to `3`.
            ky: Spline degree in y (`1 <= ky <= 5`). Defaults to `3`.

        Raises:
            ScijoError: If degrees are out of range, arrays have invalid
                shapes, or `x`/`y` are not strictly increasing and finite.
        """
        comptime assert (
            Self.dtype.is_floating_point()
        ), "SciJo [RectBivariateSpline]: dtype must be floating-point"
        _validate_strictly_increasing[Self.dtype](
            x, "x", "RectBivariateSpline.__init__"
        )
        _validate_strictly_increasing[Self.dtype](
            y, "y", "RectBivariateSpline.__init__"
        )
        if kx < 1 or kx > 5 or ky < 1 or ky > 5:
            raise ScijoError.invalid_argument(
                "kx and ky must satisfy 1 <= k <= 5",
                "RectBivariateSpline.__init__",
            )
        var nx = x.size
        var ny = y.size
        if nx <= kx or ny <= ky:
            raise ScijoError.shape(
                "x.size must be > kx and y.size must be > ky",
                "RectBivariateSpline.__init__",
            )
        if z.ndim != 2 or z.shape[0] != nx or z.shape[1] != ny:
            raise ScijoError.shape(
                "z must be 2-D with shape (x.size, y.size)",
                "RectBivariateSpline.__init__",
            )

        var tx = _not_a_knot_knots[Self.dtype](x, kx)
        var ty = _not_a_knot_knots[Self.dtype](y, ky)

        var Ax = BSpline[Self.dtype].design_matrix(x, tx, kx, extrapolate=False)
        var Ay = BSpline[Self.dtype].design_matrix(y, ty, ky, extrapolate=False)

        var lux = lu_factor[Self.dtype](Ax)
        var temp = lu_solve[Self.dtype](lux, z)

        var luy = lu_factor[Self.dtype](Ay)
        # Transpose temp (nx, ny) -> (ny, nx), solve Ay @ C^T = temp^T, transpose back
        var temp_t = zeros[Self.dtype](Shape(ny, nx))
        for i in range(nx):
            for j in range(ny):
                temp_t.store(j * nx + i, val=temp.unsafe_load(i * ny + j))

        var c_t = lu_solve[Self.dtype](luy, temp_t)
        var c = zeros[Self.dtype](Shape(nx, ny))
        for i in range(nx):
            for j in range(ny):
                c.store(i * ny + j, val=c_t.unsafe_load(j * nx + i))

        self.x = x.copy()
        self.y = y.copy()
        self.tx = tx^
        self.ty = ty^
        self.c = c^
        self.kx = kx
        self.ky = ky

    def _clamp_x(self, val: Scalar[Self.dtype]) -> Scalar[Self.dtype]:
        var xmin = self.x.unsafe_load(0)
        var xmax = self.x.unsafe_load(self.x.size - 1)
        if val < xmin:
            return xmin
        if val > xmax:
            return xmax
        return val

    def _clamp_y(self, val: Scalar[Self.dtype]) -> Scalar[Self.dtype]:
        var ymin = self.y.unsafe_load(0)
        var ymax = self.y.unsafe_load(self.y.size - 1)
        if val < ymin:
            return ymin
        if val > ymax:
            return ymax
        return val

    def ev(
        self,
        xi: Scalar[Self.dtype],
        yi: Scalar[Self.dtype],
        dx: Int = 0,
        dy: Int = 0,
    ) raises -> Scalar[Self.dtype]:
        """Evaluates the spline (or partial derivative) at a single point.

        Out-of-bounds coordinates are clamped to the grid domain.

        Args:
            xi: Query x-coordinate.
            yi: Query y-coordinate.
            dx: Derivative order in x (`dx >= 0`). Defaults to `0`.
            dy: Derivative order in y (`dy >= 0`). Defaults to `0`.

        Returns:
            Evaluated spline value at `(xi, yi)`.

        Raises:
            ScijoError: If `dx < 0` or `dy < 0`.
        """
        if dx < 0 or dy < 0:
            raise ScijoError.invalid_argument(
                "dx and dy must be >= 0", "RectBivariateSpline.ev"
            )
        if isnan(xi) or isnan(yi):
            return nan[Self.dtype]()
        if dx > self.kx or dy > self.ky:
            return Scalar[Self.dtype](0.0)

        var xc = self._clamp_x(xi)
        var yc = self._clamp_y(yi)
        var nx = self.x.size
        var ny = self.y.size
        var mux = _find_interval[Self.dtype](self.tx, self.kx, nx, xc)
        var muy = _find_interval[Self.dtype](self.ty, self.ky, ny, yc)
        var bx = _eval_basis_derivs[Self.dtype](self.tx, self.kx, mux, xc, dx)
        var by = _eval_basis_derivs[Self.dtype](self.ty, self.ky, muy, yc, dy)

        var acc: Scalar[Self.dtype] = 0.0
        for rx in range(self.kx + 1):
            var ix = mux - self.kx + rx
            var bxr = bx[rx]
            for ry in range(self.ky + 1):
                var iy = muy - self.ky + ry
                acc += self.c.unsafe_load(ix * ny + iy) * bxr * by[ry]
        return acc

    def ev(
        self,
        xi: NDArray[Self.dtype],
        yi: NDArray[Self.dtype],
        dx: Int = 0,
        dy: Int = 0,
    ) raises -> NDArray[Self.dtype]:
        """Evaluates the spline (or partial derivative) at paired points.

        Args:
            xi: 1-D array of x-coordinates.
            yi: 1-D array of y-coordinates of the same length as `xi`.
            dx: Derivative order in x (`dx >= 0`). Defaults to `0`.
            dy: Derivative order in y (`dy >= 0`). Defaults to `0`.

        Returns:
            1-D array of evaluated values.

        Raises:
            ScijoError: If `xi` and `yi` are not 1-D of equal length, or
                `dx < 0` or `dy < 0`.
        """
        if dx < 0 or dy < 0:
            raise ScijoError.invalid_argument(
                "dx and dy must be >= 0", "RectBivariateSpline.ev"
            )
        if xi.ndim != 1 or yi.ndim != 1 or xi.size != yi.size:
            raise ScijoError.shape(
                "xi and yi must be 1-D arrays of equal length",
                "RectBivariateSpline.ev",
            )
        var result = zeros[Self.dtype](Shape(xi.size))
        for i in range(xi.size):
            result.store(
                i,
                val=self.ev(xi.unsafe_load(i), yi.unsafe_load(i), dx, dy),
            )
        return result^

    def __call__(
        self,
        x: NDArray[Self.dtype],
        y: NDArray[Self.dtype],
        dx: Int = 0,
        dy: Int = 0,
        grid: Bool = True,
    ) raises -> NDArray[Self.dtype]:
        """Evaluates the spline on a 2-D grid or at paired 1-D points.

        Args:
            x: 1-D array of x-coordinates.
            y: 1-D array of y-coordinates.
            dx: Derivative order in x (`dx >= 0`). Defaults to `0`.
            dy: Derivative order in y (`dy >= 0`). Defaults to `0`.
            grid: If `True`, evaluates on the Cartesian product `x x y` and
                returns shape `(x.size, y.size)`. If `False`, evaluates at paired
                points `(x[i], y[i])`.

        Returns:
            2-D array of shape `(x.size, y.size)` if `grid=True`, or 1-D array
            of shape `(x.size,)` if `grid=False`.

        Raises:
            ScijoError: If `x` or `y` is not 1-D, `dx < 0` or `dy < 0`, or
                `grid=False` with `x.size != y.size`.
        """
        if dx < 0 or dy < 0:
            raise ScijoError.invalid_argument(
                "dx and dy must be >= 0", "RectBivariateSpline.__call__"
            )
        if x.ndim != 1 or y.ndim != 1:
            raise ScijoError.shape(
                "x and y must be 1-D arrays", "RectBivariateSpline.__call__"
            )
        if not grid:
            return self.ev(x, y, dx, dy)

        var mx = x.size
        var my = y.size
        var result = zeros[Self.dtype](Shape(mx, my))
        if dx > self.kx or dy > self.ky:
            return result^

        var nx = self.x.size
        var ny = self.y.size
        for i in range(mx):
            var xi = x.unsafe_load(i)
            if isnan(xi):
                for j in range(my):
                    result.store(i * my + j, val=nan[Self.dtype]())
                continue
            var xc = self._clamp_x(xi)
            var mux = _find_interval[Self.dtype](self.tx, self.kx, nx, xc)
            var bx = _eval_basis_derivs[Self.dtype](
                self.tx, self.kx, mux, xc, dx
            )
            for j in range(my):
                var yj = y.unsafe_load(j)
                if isnan(yj):
                    result.store(i * my + j, val=nan[Self.dtype]())
                    continue
                var yc = self._clamp_y(yj)
                var muy = _find_interval[Self.dtype](self.ty, self.ky, ny, yc)
                var by = _eval_basis_derivs[Self.dtype](
                    self.ty, self.ky, muy, yc, dy
                )
                var acc: Scalar[Self.dtype] = 0.0
                for rx in range(self.kx + 1):
                    var ix = mux - self.kx + rx
                    var bxr = bx[rx]
                    for ry in range(self.ky + 1):
                        var iy = muy - self.ky + ry
                        acc += self.c.unsafe_load(ix * ny + iy) * bxr * by[ry]
                result.store(i * my + j, val=acc)
        return result^

    def integral(
        self,
        xa: Scalar[Self.dtype],
        xb: Scalar[Self.dtype],
        ya: Scalar[Self.dtype],
        yb: Scalar[Self.dtype],
    ) raises -> Scalar[Self.dtype]:
        """Computes the definite double integral over `[xa, xb] x [ya, yb]`.

        Integration limits are clamped to the grid domain.

        Args:
            xa: Lower x-limit.
            xb: Upper x-limit.
            ya: Lower y-limit.
            yb: Upper y-limit.

        Returns:
            Definite integral over `[xa, xb] x [ya, yb]`.

        Raises:
            ScijoError: If basis integration fails.
        """
        if isnan(xa) or isnan(xb) or isnan(ya) or isnan(yb):
            return nan[Self.dtype]()

        var xac = self._clamp_x(xa)
        var xbc = self._clamp_x(xb)
        var yac = self._clamp_y(ya)
        var ybc = self._clamp_y(yb)

        var nx = self.x.size
        var ny = self.y.size
        var ix = zeros[Self.dtype](Shape(nx))
        var iy = zeros[Self.dtype](Shape(ny))

        for i in range(nx):
            var unit = zeros[Self.dtype](Shape(nx))
            unit.store(i, val=Scalar[Self.dtype](1.0))
            var bs = BSpline[Self.dtype](self.tx, unit, self.kx, "true")
            ix.store(i, val=bs.integrate(xac, xbc))

        for j in range(ny):
            var unit = zeros[Self.dtype](Shape(ny))
            unit.store(j, val=Scalar[Self.dtype](1.0))
            var bs = BSpline[Self.dtype](self.ty, unit, self.ky, "true")
            iy.store(j, val=bs.integrate(yac, ybc))

        var acc: Scalar[Self.dtype] = 0.0
        for i in range(nx):
            var ixi = ix.unsafe_load(i)
            for j in range(ny):
                acc += ixi * self.c.unsafe_load(i * ny + j) * iy.unsafe_load(j)
        return acc
