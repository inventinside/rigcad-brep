//! A free curve made drawable: the points of a record curve over an interval, at a mesh
//! tolerance, by the same rules the mesher samples a body's edges with (each chord within the
//! tolerance of the curve, within the facet angle, never spanning more than a quarter turn).
//! For a curve that bounds no face: a wire, a sketch line, a curve being modelled.

use rigcad_brep::Vec3;
use rigcad_brep::eval::CurveEval;
use rigcad_brep_record::brep::Curve;

use crate::mesher::edges::bisect;
use crate::mesher::size::Rules;
use crate::vec::VecExt as _;
use crate::{MeshTolerance, Result, TessError};

/// The points of `curve` over `interval` of its parameter, from its point at the start to its
/// point at the end, every chord within `tolerance` of the curve (its chord, and its facet angle
/// when it has one). A curve whose ends meet (within the chord tolerance) starts from four
/// segments, as a closed edge does.
///
/// # Errors
///
/// [`TessError::Invalid`] for an interval that is not finite and increasing; [`TessError::Failed`]
/// for a curve the evaluator does not take or that does not evaluate somewhere on the interval.
pub fn curve_points(
    curve: &Curve,
    interval: [f64; 2],
    tolerance: MeshTolerance,
) -> Result<Vec<[f64; 3]>> {
    let [t0, t1] = interval;
    if !(t0.is_finite() && t1.is_finite() && t1 > t0) {
        return Err(TessError::Invalid(format!(
            "curve points: interval [{t0}, {t1}]"
        )));
    }
    let fail = |why: String| TessError::Failed(format!("curve points: {why}"));
    let value = rigcad_brep_convert::curve(curve).map_err(|e| fail(e.to_string()))?;
    let eval = CurveEval::new(&value).map_err(|e| fail(crate::eval_message(e)))?;
    let at = |t: f64| -> Result<Vec3> {
        eval.point(t)
            .filter(|p| p.is_finite())
            .ok_or_else(|| fail(format!("the curve does not evaluate at t = {t}")))
    };
    let (tol, turn) = tolerance.rules(0.0);
    let rules = Rules {
        tol,
        max_len: f64::INFINITY,
        turn,
    };
    let ends = [at(t0)?, at(t1)?];
    let [front, back] = ends;
    let initial = if front.dist(back) <= tol { 4 } else { 1 };
    let nodes = bisect(&at, interval, ends, initial, &rules, f64::INFINITY)?;
    Ok(nodes.points.iter().map(|p| [p.x, p.y, p.z]).collect())
}

#[cfg(test)]
mod tests {
    include!(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/unit/curve.rs"));
}
