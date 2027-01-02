# ===----------------------------------------------------------------------=== #
# SciJo: Interpolate module for Mojo
# Distributed under the Apache 2.0 License.
# ===----------------------------------------------------------------------=== #
"""Interpolate Module (`scijo.interpolate`)
===========================================
Provides tools for 1-D, 2-D, and N-D interpolation, including piecewise
polynomials, cubic/Hermite splines, B-splines, tensor-product bivariate
splines, scattered radial basis function (RBF) interpolation, barycentric
Lagrange polynomials, and regular-grid interpolation.

Available Types & Functions
---------------------------
- `interp1d`                — Create a callable linear interpolator or interpolate directly.
- `interp`                  — Functional interpolation interface (linear, cubic, akima, pchip).
- `interpn`                 — Functional N-D interpolation on a regular grid.
- `LinearInterpolator`      — A reusable callable linear interpolation object.
- `PPoly`                   — Piecewise polynomial with evaluation, calculus, and root finding.
- `CubicSpline`             — Cubic spline interpolator (`not-a-knot`, `natural`, `clamped`, `periodic`, and explicit derivative BCs).
- `CubicHermiteSpline`      — Piecewise cubic Hermite interpolator from `(x, y, dydx)`.
- `Akima1DInterpolator`     — A callable Akima piecewise cubic interpolator.
- `PchipInterpolator`       — A callable, shape-preserving piecewise cubic Hermite interpolator.
- `pchip_interpolate`       — Functional PCHIP interface; interpolates directly without a reusable object.
- `BarycentricInterpolator` — Numerically stable barycentric Lagrange polynomial interpolator.
- `BSpline`                 — Univariate B-spline with de Boor evaluation, derivatives, and integration.
- `make_interp_spline`      — Construct an interpolating B-spline of arbitrary degree `k`.
- `make_lsq_spline`         — Construct a weighted least-squares B-spline.
- `RectBivariateSpline`     — 2-D tensor-product B-spline on a rectangular grid.
- `RBFInterpolator`         — Scattered N-D radial basis function interpolator.
- `RegularGridInterpolator` — A callable N-D interpolator for data on a regular grid.

Examples
--------
    ```mojo
    from scijo.interpolate import (
        CubicSpline,
        BSpline,
        make_interp_spline,
        RBFInterpolator,
    )

    var x = nm.linspace[f64](0.0, 1.0, 5)
    var y = x * x
    var cs = CubicSpline(x, y)
    var yq = cs(Scalar[f64](0.25))
    var dy = cs(Scalar[f64](0.25), nu=1)
    var area = cs.integrate(Scalar[f64](0.0), Scalar[f64](1.0))
    ```
"""

# ===----------------------------------------------------------------------=== #
# SciJo
# ===----------------------------------------------------------------------=== #
from .bspline import (
    BSpline,
    make_interp_spline,
    make_lsq_spline,
    RectBivariateSpline,
)
from .interpolate import (
    Akima1DInterpolator,
    interp,
    interp1d,
    interpn,
    LinearInterpolator,
    pchip_interpolate,
    PchipInterpolator,
    RegularGridInterpolator,
)
from .ppoly import (
    BarycentricInterpolator,
    CubicHermiteSpline,
    CubicSpline,
    PPoly,
)
from .rbf import RBFInterpolator
