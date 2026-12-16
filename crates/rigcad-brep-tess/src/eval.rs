//! The plan evaluator a [`crate::TessPlan`]'s surfaces are evaluated with, for applications that
//! evaluate those forms themselves (a GPU twin, a record evaluator built on the same forms): the
//! B-spline basis and span search, the bounds, the partial derivatives, and a point's
//! parameters on a surface. The kernel computes all of it (`rigcad_brep::eval::plan`); this is the
//! display side's path to it, so CPU, GPU and application evaluators share one implementation.
//! A modelling application takes the same entry points from `rigcad_brep_ops::bspline`.

/// The kernel's 3D vector, which the evaluator takes and returns.
pub use rigcad_brep::Vec3;

/// The highest polynomial degree the evaluator accepts in either direction.
pub use rigcad_brep::eval::plan::MAX_SPLINE_DEGREE;

/// The most knots one direction of an evaluator form may have.
pub use rigcad_brep::eval::plan::MAX_EVAL_KNOTS;

/// The most control points one evaluator form may have.
pub use rigcad_brep::eval::plan::MAX_EVAL_POINTS;

/// The knot span used at `t` (NURBS Book A2.1).
pub use rigcad_brep::eval::plan::span_of;

/// The non-zero basis functions of degree `p` on a span and their first derivatives.
pub use rigcad_brep::eval::plan::basis_ders;

/// B-spline basis functions from their local knots, and all those alive at a parameter.
pub mod basis {
    /// Which one-sided limit a basis evaluation takes at a knot.
    pub use rigcad_brep::eval::plan::basis::Side;

    /// One basis function from its local knots and its derivatives up to order `n`.
    pub use rigcad_brep::eval::plan::basis::local_basis;

    /// [`local_basis`] into a fixed array, with no allocation.
    pub use rigcad_brep::eval::plan::basis::local_basis_array;

    /// The basis functions alive at `t` with their derivatives up to `order`.
    pub use rigcad_brep::eval::plan::basis::basis_derivatives;

    /// The binomial coefficient `C(n, k)` as a float.
    pub use rigcad_brep::eval::plan::basis::binomial;
}

/// Exact partial derivatives of a [`crate::EvalSurface`] up to the fourth order.
pub mod partials {
    /// The highest total order of [`Partials`].
    pub use rigcad_brep::eval::plan::partials::MAX_PARTIAL_ORDER;

    /// A surface's partials at a point: `d[i][j]` is `∂^(i+j) S / ∂u^i ∂v^j`.
    pub use rigcad_brep::eval::plan::partials::Partials;

    /// The pairs `(i, j)` with `i + j ≤ MAX_PARTIAL_ORDER`.
    pub use rigcad_brep::eval::plan::partials::orders;

    /// A table of partials from `f(i, j)`; `None` when one is missing or not finite.
    pub use rigcad_brep::eval::plan::partials::tabulate;

    /// The `k`-th derivatives of cos and sin at `t`.
    pub use rigcad_brep::eval::plan::partials::trig_derivative;
}

/// A surface's parameter box and periods, and a point's parameters on it.
pub mod uv {
    /// The parameter box of a surface and its periods.
    pub use rigcad_brep::eval::plan::uv::Domain;

    /// The parameter box and periods of a surface.
    pub use rigcad_brep::eval::plan::uv::domain;

    /// Whether a rational tensor B-spline closes on itself along each direction.
    pub use rigcad_brep::eval::plan::uv::closed;

    /// Whether a curve closes on itself.
    pub use rigcad_brep::eval::plan::uv::closed_curve;

    /// The grid of surface points a projection searches from, evaluated once on first use.
    pub use rigcad_brep::eval::plan::uv::Starts;

    /// The parameters of a point on a surface within `accept`.
    pub use rigcad_brep::eval::plan::uv::project;

    /// [`project`] with the search grid kept in a [`Starts`].
    pub use rigcad_brep::eval::plan::uv::project_with;

    /// A parameter moved by whole periods to within half a period of another.
    pub use rigcad_brep::eval::plan::uv::unwrap;

    /// Along each direction, whether a point with the given parameter speeds is a pole.
    pub use rigcad_brep::eval::plan::uv::collapsed;
}

#[cfg(test)]
mod tests {
    include!(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/unit/eval.rs"));
}
