//! Interior isoparm lines of a sheet for display: on each face, lines of constant u and of
//! constant v evenly spaced inside its parameter box, drawn on the face's display triangles. The
//! plan the mesh is evaluated from ([`crate::plan`], [`crate::TessPlan::evaluate`]) gives each
//! face's triangles in its (u, v) and their corners' points; a line is cut by the triangles it
//! crosses in (u, v), and each piece mapped linearly onto its triangle. So the lines lie on the
//! shaded triangles, never behind them where the surface curves away from the chords (a concave
//! neck), and stop where the face's triangles do. Display points, not geometry: drawn, never
//! measured or modelled with.

use rigcad_brep_record::Vec3;
use rigcad_brep_record::brep::Brep;

use crate::mesher::comp;
use crate::mesher::surface::eval_surface;
use crate::mesher::uv;
use crate::{MeshTolerance, Result, TessError, plan};

/// Most isoparms one direction of a face may ask for.
pub const MAX_ISOPARMS: usize = 1024;

/// Most copies, a period apart, of a line on a closed direction that can cross one face.
const MAX_COPIES: usize = 8;

/// The interior isoparms of every face of `sheet`, on its display mesh: on each face,
/// `u_count` lines of constant u at `u0 + i (u1 - u0) / (u_count + 1)`, `i` from 1 to
/// `u_count`, over its parameter box `[u0, u1] × [v0, v1]` (the record's `domain`), then
/// `v_count` lines of constant v likewise. `tolerance` and `size` are the plan's
/// ([`crate::plan`]): the lines are drawn on the triangles of the mesh planned with them. Each
/// line is cut by the face's triangles in (u, v) and each piece mapped linearly onto its
/// triangle, so every point lies on a triangle of the evaluated mesh, and the lines follow the
/// surface as closely as the mesh does; one polyline per run of triangles it crosses, joined
/// where consecutive triangles share a side or node (a line broken by a hole or a trim gives
/// one each side), and carried along a side into a pole the line runs into (a sphere's
/// meridian reaches both poles). A face the plan leaves out, or whose nodes
/// the evaluator refuses, gets no lines.
///
/// The polylines are display points, not geometry: points on the display mesh for drawing,
/// never a curve to model with or measure (an isoparm as geometry is the kernel's iso curve of
/// the surface).
///
/// # Errors
///
/// [`TessError::Invalid`] for more than [`MAX_ISOPARMS`] lines a direction; those of
/// [`crate::plan`].
pub fn isoparms(
    sheet: &Brep,
    u_count: usize,
    v_count: usize,
    tolerance: MeshTolerance,
    size: f64,
) -> Result<Vec<Vec<[f64; 3]>>> {
    if u_count > MAX_ISOPARMS || v_count > MAX_ISOPARMS {
        return Err(TessError::Invalid(format!(
            "isoparms: {u_count} by {v_count} lines, at most {MAX_ISOPARMS} a direction"
        )));
    }
    let mut out = Vec::new();
    if u_count == 0 && v_count == 0 {
        return Ok(out);
    }
    let (planned, _) = plan(sheet, &tolerance, size)?;
    // a node within the plan's chord tolerance of a collapsed side is a pole of the display, as
    // the planner bounds its own pole reach by it
    let (reach, _) = tolerance.rules(size);
    for fp in &planned.faces {
        let Some(face) = sheet.faces.get(fp.face as usize) else {
            continue;
        };
        // the triangles the mesh keeps (on the face's own nodes), and their corners' points
        let triangles: Vec<[u32; 3]> = fp
            .triangles
            .iter()
            .filter(|t| t.iter().all(|&i| (i as usize) < fp.uv.len()))
            .copied()
            .collect();
        if triangles.is_empty() {
            continue;
        }
        let nodes = planned.nodes(fp);
        if nodes.failure.is_some() {
            continue;
        }
        // the record's parameters to the surface's the plan's (u, v) are in
        let Ok((surface, map)) = eval_surface(face.parameters(), face.domain) else {
            continue;
        };
        let period = uv::domain(&surface).period;
        // the surface's poles, by the planner's classifier
        let poles = crate::mesher::poles::Face::new(surface, 0.0);
        let [[u0, u1], [v0, v1]] = face.domain;
        for (count, constant_u) in [(u_count, true), (v_count, false)] {
            for i in 1..=count {
                let f = i as f64 / (count + 1) as f64;
                // The line's ends on the parameter box, in the surface's parameters.
                let (a, b) = if constant_u {
                    let u = u0 + f * (u1 - u0);
                    (map.to_eval([u, v0]), map.to_eval([u, v1]))
                } else {
                    let v = v0 + f * (v1 - v0);
                    (map.to_eval([u0, v]), map.to_eval([u1, v]))
                };
                // The surface's parameter the line keeps (the maps only copy, negate or
                // reparametrise one coordinate at a time, so one is kept exactly).
                let d = match (a[0] == b[0], a[1] == b[1]) {
                    (true, false) => 0,
                    (false, true) => 1,
                    _ => continue,
                };
                let per = period.get(d).copied().flatten();
                // a node where the surface is collapsed along d: the line's every value of d
                // is that point there
                let pole = |i: u32| {
                    fp.uv
                        .get(i as usize)
                        .is_some_and(|q| poles.pole(*q, d, reach))
                };
                let mesh = Triangles {
                    uvs: &fp.uv,
                    at: &nodes.positions,
                    corners: &triangles,
                };
                for c in copies(&fp.uv, d, comp(&a, d), per) {
                    out.extend(mesh.line(d, c, &pole));
                }
            }
        }
    }
    Ok(out)
}

/// The values of the surface's parameter `d`, `c` and its copies a whole `period` along, that
/// lie within the face's extent in `d` (`c` alone on an open direction).
fn copies(uvs: &[[f64; 2]], d: usize, c: f64, period: Option<f64>) -> Vec<f64> {
    let Some(per) = period.filter(|p| p.is_finite() && *p > 0.0) else {
        return vec![c];
    };
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for q in uvs {
        lo = lo.min(comp(q, d));
        hi = hi.max(comp(q, d));
    }
    if lo > hi {
        return Vec::new();
    }
    let first = c + per * ((lo - c) / per).ceil();
    (0..MAX_COPIES)
        .map(|k| first + per * k as f64)
        .take_while(|x| *x < hi)
        .collect()
}

/// Where a line crosses a triangle's side: at one of its nodes, or inside the side between two.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum Crossing {
    /// At node `i`.
    Node(u32),
    /// Inside the side between nodes `i < j`.
    Side(u32, u32),
}

impl Crossing {
    /// The nodes the crossing is on.
    fn nodes(self) -> [Option<u32>; 2] {
        match self {
            Crossing::Node(i) => [Some(i), None],
            Crossing::Side(i, j) => [Some(i), Some(j)],
        }
    }
}

/// One triangle's piece of a line: its ends' parameter along the line, where they cross the
/// triangle's sides, and their points.
struct Piece {
    x: [f64; 2],
    at: [Crossing; 2],
    points: [Vec3; 2],
}

/// A face's display triangles in (u, v): its nodes' parameters and points, and the triangles.
struct Triangles<'a> {
    uvs: &'a [[f64; 2]],
    at: &'a [Vec3],
    /// Each triangle's three nodes.
    corners: &'a [[u32; 3]],
}

impl Triangles<'_> {
    /// The line where parameter `d` is `c` on the triangles: each triangle it crosses gives
    /// the piece between the two sides it crosses, its ends the sides' points at the crossing
    /// (straight on its flat triangle). A side is crossed by the half-open rule (one end at or
    /// below `c`, the other above), so a line through a node or along a side between two
    /// triangles is taken once. Pieces join where one ends on the very side or node of the mesh
    /// the next starts on (two triangles sharing it), never by distance. A polyline that ends on
    /// a side at a node where the surface collapses along `d` (`pole`: a pole the line runs into,
    /// every value of `d` the same point there) is carried along that side to the node, so a
    /// line into a pole reaches it.
    fn line(&self, d: usize, c: f64, pole: &dyn Fn(u32) -> bool) -> Vec<Vec<[f64; 3]>> {
        let o = usize::from(d == 0);
        let corner = |i: u32| Some((*self.uvs.get(i as usize)?, *self.at.get(i as usize)?));
        let mut pieces: Vec<Piece> = Vec::new();
        for &[i0, i1, i2] in self.corners {
            let (Some(a), Some(b), Some(e)) = (corner(i0), corner(i1), corner(i2)) else {
                continue;
            };
            let mut hits: Vec<(f64, Crossing, Vec3)> = Vec::with_capacity(2);
            for ((ip, p), (iq, q)) in [((i0, a), (i1, b)), ((i1, b), (i2, e)), ((i2, e), (i0, a))] {
                let (pd, qd) = (comp(&p.0, d), comp(&q.0, d));
                if (pd <= c) != (qd <= c) {
                    let s = (c - pd) / (qd - pd);
                    let x = comp(&p.0, o) + s * (comp(&q.0, o) - comp(&p.0, o));
                    // exactly at a node (s is exactly 0 or 1 there): that node, its own point
                    let (at, point) = if s == 0.0 {
                        (Crossing::Node(ip), p.1)
                    } else if s == 1.0 {
                        (Crossing::Node(iq), q.1)
                    } else {
                        (
                            Crossing::Side(ip.min(iq), ip.max(iq)),
                            p.1 + (q.1 - p.1) * s,
                        )
                    };
                    hits.push((x, at, point));
                }
            }
            if let [(x0, a0, p0), (x1, a1, p1)] = hits.as_slice() {
                if x0 < x1 {
                    pieces.push(Piece {
                        x: [*x0, *x1],
                        at: [*a0, *a1],
                        points: [*p0, *p1],
                    });
                } else if x1 < x0 {
                    pieces.push(Piece {
                        x: [*x1, *x0],
                        at: [*a1, *a0],
                        points: [*p1, *p0],
                    });
                }
            }
        }
        pieces.sort_by(|a, b| a.x[0].total_cmp(&b.x[0]));
        // each piece by where it starts; a piece no other ends where it starts heads a polyline
        let mut starting: std::collections::HashMap<Crossing, Vec<usize>> =
            std::collections::HashMap::new();
        for (k, piece) in pieces.iter().enumerate() {
            starting.entry(piece.at[0]).or_default().push(k);
        }
        let ends: std::collections::HashSet<Crossing> = pieces.iter().map(|p| p.at[1]).collect();
        let mut used = vec![false; pieces.len()];
        let xyz = |p: Vec3| [p.x, p.y, p.z];
        let mut lines = Vec::new();
        for head in 0..pieces.len() {
            let Some(first) = pieces.get(head) else {
                continue;
            };
            if used.get(head).copied().unwrap_or(true) || ends.contains(&first.at[0]) {
                continue;
            }
            let mut line = Vec::new();
            if let Some(p) = self.to_pole(first.at[0], first.x[0], o, false, pole) {
                line.push(xyz(p));
            }
            line.push(xyz(first.points[0]));
            let mut k = head;
            while let Some(piece) = pieces.get(k) {
                if let Some(u) = used.get_mut(k) {
                    *u = true;
                }
                line.push(xyz(piece.points[1]));
                let next = starting
                    .get(&piece.at[1])
                    .and_then(|ks| ks.iter().find(|&&j| !used.get(j).copied().unwrap_or(true)));
                if let Some(&j) = next {
                    k = j;
                } else {
                    if let Some(p) = self.to_pole(piece.at[1], piece.x[1], o, true, pole) {
                        line.push(xyz(p));
                    }
                    break;
                }
            }
            line.dedup();
            if line.len() >= 2 {
                lines.push(line);
            }
        }
        lines
    }

    /// The point of a node of `at` where the surface collapses along the line (`pole`) and that
    /// lies on along the line from `x` (beyond it at the line's `end`, before it at its start),
    /// if there is one: the pole the line runs into along that side.
    fn to_pole(
        &self,
        at: Crossing,
        x: f64,
        o: usize,
        end: bool,
        pole: &dyn Fn(u32) -> bool,
    ) -> Option<Vec3> {
        at.nodes().into_iter().flatten().find_map(|i| {
            let q = self.uvs.get(i as usize)?;
            let ahead = if end {
                comp(q, o) >= x
            } else {
                comp(q, o) <= x
            };
            if ahead && pole(i) {
                self.at.get(i as usize).copied()
            } else {
                None
            }
        })
    }
}

#[cfg(test)]
mod tests {
    include!(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/unit/iso.rs"));
}
