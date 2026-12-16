//! Parameters of points on a surface, on the evaluator's own surface form (so the parameters
//! the plan stores are the ones the evaluators use), and the tolerance-driven divisions of a
//! face's parameter box.

use crate::vec::VecExt as _;
use rigcad_brep::eval::plan::EvalSurface;
pub(crate) use rigcad_brep::eval::plan::uv::{Domain, domain, unwrap};

use super::edges::{QUARTER_TURN, turn};
use super::size::Rules;
use rigcad_brep::math::det;

/// Division of `range` along direction `d` so that between neighbouring lines the surface sags
/// at most the tolerance from its chord, the chord is at most `h` long and the normal turns
/// within the rules' facet angle, checked along iso-lines across `across`; at most `max_lines`
/// lines, ends included.
pub(crate) fn divide(s: &EvalSurface, d: usize, range: (f64, f64), across: (f64, f64), rules: &Rules, h: f64, max_lines: usize) -> Vec<f64> {
    let (a0, a1) = range;
    if !(a1 > a0) {
        return vec![a0, a1];
    }
    // The whole range first: the limits split it, and no interval spans more than a quarter
    // turn of its iso-lines, so a closed iso-line is never taken for a flat one. Both ends
    // exactly: the end lines are the face's own parameter box, which the boundary nodes sit on.
    split(&[a0, a1], &limits(s, d, across, rules, h), max_lines)
}

/// `lines` (increasing, ends included) with every interval that fails the same limits as
/// [`divide`] split until it passes: lines taken from a face's edge nodes meet the edges node for
/// node, but nothing else checks how far the surface turns between them inside the face.
pub(crate) fn refine(s: &EvalSurface, d: usize, lines: &[f64], across: (f64, f64), rules: &Rules, h: f64, max_lines: usize) -> Vec<f64> {
    let flat = limits(s, d, across, rules, h);
    split(lines, &flat, max_lines)
}

/// Depth-first bisection of the intervals between `starts` until `flat` holds for each.
fn split(starts: &[f64], flat: &dyn Fn(f64, f64) -> bool, max_lines: usize) -> Vec<f64> {
    let Some(&first) = starts.first() else { return Vec::new() };
    let mut out = vec![first];
    let mut stack: Vec<(f64, f64, u32)> = starts.windows(2).rev().filter_map(|w| if let [a, b] = *w { Some((a, b, 0)) } else { None }).collect();
    while let Some((a, b, depth)) = stack.pop() {
        if depth >= 20 || out.len() + stack.len() >= max_lines.max(2) || flat(a, b) {
            out.push(b);
        } else {
            let m = 0.5 * (a + b);
            stack.push((m, b, depth + 1));
            stack.push((a, m, depth + 1));
        }
    }
    out
}

/// Whether the surface between the parameter points `a` and `b` is within the tolerance (at
/// their middle), the side length `h` and the facet angle: no point is needed between them.
pub(crate) fn fine_between(s: &EvalSurface, rules: &Rules, h: f64, a: [f64; 2], b: [f64; 2]) -> bool {
    let at = |q: [f64; 2]| s.derivs(q[0], q[1]);
    let (Some((pa, sua, sva)), Some((pb, sub, svb))) = (at(a), at(b)) else { return true };
    if pa.dist(pb) > h * (1.0 + 1e-9) {
        return false;
    }
    let mid = [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])];
    let sag = at(mid).map_or(0.0, |(m, _, _)| m.dist((pa + pb) * 0.5));
    if sag > rules.tol {
        return false;
    }
    let Some(t) = rules.turn else { return true };
    // At a pole the normal is undefined: take it from just inside the segment.
    let normal = |q: [f64; 2], toward: [f64; 2], su: rigcad_brep::Vec3, sv: rigcad_brep::Vec3| {
        su.cross(sv).normalized().or_else(|| {
            at([q[0] + 1e-4 * (toward[0] - q[0]), q[1] + 1e-4 * (toward[1] - q[1])])
                .and_then(|(_, su, sv)| su.cross(sv).normalized())
        })
    };
    match (normal(a, b, sua, sva), normal(b, a, sub, svb)) {
        (Some(na), Some(nb)) => !t.exceeds(det::acos(na.dot(nb).clamp(-1.0, 1.0)), sag),
        _ => true,
    }
}

/// An iso-line's extent below which it is a point, as a fraction of the chord tolerance (which
/// is never finer than a millionth of the body, so this is far above rounding).
const POINT: f64 = 1e-6;

/// Whether the surface between the iso-lines at `a` and `b` (direction `d`, sampled along
/// iso-lines across `across`) is within the tolerance, the side length `h` and the facet angle,
/// and spans at most a quarter turn of each iso-line (as an edge segment does, see
/// [`QUARTER_TURN`]): a turn read from the points, since a spline's parameter is no angle.
fn limits<'a>(s: &'a EvalSurface, d: usize, across: (f64, f64), rules: &'a Rules, h: f64) -> impl Fn(f64, f64) -> bool + 'a {
    let tol = rules.tol;
    let uv = move |x: f64, y: f64| if d == 0 { (x, y) } else { (y, x) };
    let derivs = move |x: f64, y: f64| {
        let (u, v) = uv(x, y);
        s.derivs(u, v)
    };
    let at = move |x: f64, y: f64| derivs(x, y).map(|(p, _, _)| p);
    let normal = move |x: f64, y: f64| derivs(x, y).and_then(|(_, su, sv)| su.cross(sv).normalized());
    const ACROSS: usize = 5;
    let ys: Vec<f64> = (0..ACROSS).map(|k| across.0 + (across.1 - across.0) * k as f64 / (ACROSS - 1) as f64).collect();
    move |a: f64, b: f64| {
        ys.iter().all(|&y| {
            let (Some((pa, sua, sva)), Some((pb, sub, svb))) = (derivs(a, y), derivs(b, y)) else { return true };
            if pa.dist(pb) > h * (1.0 + 1e-9) {
                return false;
            }
            let pq1 = at(a + (b - a) * 0.25, y);
            let pm = at(a + (b - a) * 0.5, y);
            let pq3 = at(a + (b - a) * 0.75, y);
            let sag = [pq1, pm, pq3].into_iter().flatten().map(|q| q.dist_to_segment(pa, pb)).fold(0.0, f64::max);
            if sag > tol {
                return false;
            }
            // The two half chords of an arc turning θ differ by θ/2; a closed iso-line's by π.
            // An iso-line within a millionth of the tolerance of one point (a pole) turns no
            // amount: its directions are rounding.
            if let Some(pm) = pm
                && pa.dist(pm).max(pm.dist(pb)) > POINT * tol
                && 2.0 * turn(pm - pa, pb - pm) > QUARTER_TURN
            {
                return false;
            }
            let Some(t) = rules.turn else { return true };
            // At a pole the normal is undefined: take it from just inside the segment.
            let na = sua.cross(sva).normalized().or_else(|| normal(a + 1e-4 * (b - a), y));
            let nb = sub.cross(svb).normalized().or_else(|| normal(b - 1e-4 * (b - a), y));
            match (na, nb) {
                (Some(na), Some(nb)) => !t.exceeds(det::acos(na.dot(nb).clamp(-1.0, 1.0)), sag),
                _ => true,
            }
        })
    }
}

#[cfg(test)]
mod tests {
    include!(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/unit/mesher/uv.rs"));
}
