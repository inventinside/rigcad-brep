//! # rigcad-brep-tess
//!
//! Geometry made drawable (docs/layers.md §1): the one mesher of solidcore and the applications
//! built on it. Each face of a B-rep record ([`rigcad_brep_record::brep::Brep`]) is triangulated in
//! its own (u, v), every edge sampled once so neighbouring faces share their boundary points
//! exactly, and handed over as a [`TessPlan`]: the parameters and triangles of every face with
//! the surfaces to evaluate them on, in the kernel evaluator's form ([`rigcad_brep::eval`]). The
//! CPU evaluates a plan into a [`Mesh`] ([`TessPlan::evaluate`]); a GPU evaluates the same plan
//! in a compute shader.
//!
//! - [`plan`]: the face planner and its display entry point, at a [`MeshTolerance`];
//! - [`mesh()`]: the mesh path, not for display: every face by constrained Delaunay with lattice
//!   seeds and Ruppert shaping to a [`MeshSpec`], for mesh bodies, mesh export and analysis
//!   meshers, slow by design; [`TessPlan::welded`] joins its faces at their shared vertices;
//! - [`TessPlan`], [`FacePlan`]: the plan, and [`TessPlan::transformed`] for a placed copy;
//! - [`Mesh`]: an indexed triangle mesh with its edge polylines and their display flags;
//! - [`curve_points`]: a free curve's points at a [`MeshTolerance`], by the edge rules;
//! - [`preview`]: a bounded coarse mesh of a decoded body;
//! - [`eval`]: the plan evaluator's basis, partials and parameters, for clients that evaluate a
//!   plan's forms themselves.
//! - [`weld_symbol`]: a welding symbol's contour mark and V groove depth, the kernel's
//!   (`solidcraft_feature_weld::weld_symbol`) on the record's plane types.
//!
//! A display mesh decides nothing a model depends on: it is drawn, never measured.
//!
//! Library code never panics, unwraps or indexes on input-derived data: a face the planner
//! cannot mesh is named in its [`PlanStats`], and the rest of the body is meshed.

mod curve;
pub mod eval;
#[cfg(test)]
#[path = "../tests/unit/fixtures.rs"]
mod fixtures;
mod hash;
mod iso;
mod mesh;
// SolidCraft's mesher, moved here (RFC 0003, item 1.1) and kept in SolidCraft's formatting so it
// reads the same as its history.
#[rustfmt::skip]
mod mesher;
mod par;
mod plan;
mod pole;
pub mod preview;
mod ring;
mod spec;
mod stats;
mod tolerance;
mod vec;

pub use curve::curve_points;
pub use iso::MAX_ISOPARMS;
pub use iso::isoparms;
pub use mesh::Mesh;
pub use mesh::MeshBufferLimits;
pub use mesher::MAX_ANGLE_BOUNDARY;
pub use mesher::guided::DisplayGuide;
pub use mesher::guided::DisplayGuidePoint;
pub use mesher::guided::GuidedMesh;
pub use mesher::guided::mesh_with_guides;
pub use mesher::plan;
pub use par::guarded;
pub use plan::FacePlan;
pub use plan::TessPlan;
pub use pole::AveragedPole;
pub use pole::PoleNode;
pub use pole::PoleRule;
pub use spec::MAX_MESH_MIN_ANGLE;
pub use spec::MESH_MIN_ANGLE;
pub use spec::MeshSpec;
pub use spec::WeldedMesh;
pub use spec::mesh;
pub use stats::Cap;
pub use stats::CappedEdge;
pub use stats::EdgeCap;
pub use stats::OverTolerance;
pub use stats::PlanStats;
pub use stats::RefusedEdge;
pub use stats::RefusedFace;
pub use stats::ShapeLimit;
pub use stats::Unshaped;
pub use tolerance::DISPLAY_ANGLE;
pub use tolerance::MeshTolerance;

/// The plan evaluator's curve and surface forms a [`TessPlan`] holds (its `surfaces`), so a
/// client that builds or reads a plan names them through this crate, not the kernel's.
pub use rigcad_brep::eval::plan::EvalCurve;
pub use rigcad_brep::eval::plan::EvalSurface;
pub use rigcad_brep::eval::plan::SurfaceJet;
pub use rigcad_brep::eval::plan::nurbs_derivs;
/// The vector conversions between the record and the evaluator that plan surfaces are built with.
pub use rigcad_brep_convert::record_vec3;
pub use rigcad_brep_convert::vec3;

/// Why a body could not be planned. The messages are the ones the mesher has always reported.
#[derive(Clone, Debug, PartialEq, thiserror::Error)]
pub enum TessError {
    /// The record is malformed where the mesher reads it.
    #[error("invalid input: {0}")]
    Invalid(String),
    /// The mesher could not plan it (a face, an edge, a kind not supported yet).
    #[error("the operation failed: {0}")]
    Failed(String),
    /// A panic inside the mesher, caught there.
    #[error("kernel internal error: {0}")]
    Internal(String),
    /// A mesh with more vertices than a `u32` index names ([`TessPlan::welded`]): `vertices`
    /// is the count it had reached when the next one could not be numbered, past `u32::MAX`.
    #[error(
        "the mesh has more than {} vertices, more than a 32-bit index can name (reached {vertices})",
        u32::MAX
    )]
    TooManyVertices {
        /// The vertices numbered or asked for so far (more than `u32::MAX`).
        vertices: usize,
    },
}

/// The mesher's result.
pub type Result<T> = std::result::Result<T, TessError>;

/// A planar fill for display: its vertices and its counter-clockwise triangles.
pub type PlanarFill = (Vec<[f64; 2]>, Vec<[u32; 3]>);

/// Triangulate closed planar boundary loops for display, preserving their holes.
/// The first loop is the outer boundary; remaining loops are holes. The returned
/// vertices are in the same coordinates as the input.
/// # Errors
/// A boundary with fewer than three finite points, more points than the limit, or loops the
/// triangulator cannot fill.
pub fn triangulate_planar(loops: &[Vec<[f64; 2]>]) -> Result<PlanarFill> {
    par::guard("planar triangulation", || {
        if loops.is_empty() {
            return Err(TessError::Invalid(
                "a planar region needs an outer boundary".into(),
            ));
        }
        let mut points = Vec::new();
        let mut ranges = Vec::new();
        for boundary in loops {
            let boundary = if boundary.first() == boundary.last() && boundary.len() > 1 {
                boundary
                    .get(..boundary.len() - 1)
                    .ok_or_else(|| TessError::Invalid("invalid planar boundary".into()))?
            } else {
                boundary.as_slice()
            };
            if boundary.len() < 3 || boundary.iter().flatten().any(|value| !value.is_finite()) {
                return Err(TessError::Invalid(
                    "a planar boundary needs at least three finite points".into(),
                ));
            }
            let start = points.len();
            if boundary.len() > 500_000 - start {
                return Err(TessError::Invalid(
                    "planar boundary exceeds the point limit".into(),
                ));
            }
            points.extend_from_slice(boundary);
            ranges.push(start..points.len());
        }
        let fill = mesher::cdt::Fill {
            seeds: &[],
            refine: None,
            shape: false,
            lenient: false,
            flat: None,
        };
        let (extra, triangles) = mesher::cdt::triangulate_clipped(&points, &ranges, fill)
            .ok_or_else(|| {
                TessError::Invalid("planar boundaries could not be triangulated".into())
            })?;
        points.extend(extra);
        Ok((points, triangles))
    })
}

/// Triangulate the union of planar regions for display, preserving their holes. Each region is
/// its boundary loops (the largest is taken as its outline, the rest as its holes); regions that
/// overlap or abut come back as one surface, with no seam where they meet. The returned vertices
/// are in the same coordinates as the input.
/// # Errors
/// A region without an outline, a boundary with fewer than three finite points, more points than
/// the limit, or loops the triangulator cannot fill.
pub fn triangulate_union(regions: &[Vec<Vec<[f64; 2]>>]) -> Result<PlanarFill> {
    par::guard("planar union", || {
        if regions.is_empty() {
            return Err(TessError::Invalid(
                "a planar union needs at least one region".into(),
            ));
        }
        let mut points: Vec<[f64; 2]> = Vec::new();
        let mut loops: Vec<std::ops::Range<usize>> = Vec::new();
        let mut region_of: Vec<usize> = Vec::new();
        for (index, region) in regions.iter().enumerate() {
            let mut named = 0usize;
            for boundary in region {
                let boundary = if boundary.first() == boundary.last() && boundary.len() > 1 {
                    boundary
                        .get(..boundary.len() - 1)
                        .ok_or_else(|| TessError::Invalid("invalid planar boundary".into()))?
                } else {
                    boundary.as_slice()
                };
                if boundary.len() < 3 || boundary.iter().flatten().any(|value| !value.is_finite()) {
                    return Err(TessError::Invalid(
                        "a planar boundary needs at least three finite points".into(),
                    ));
                }
                let start = points.len();
                if boundary.len() > 500_000 - start {
                    return Err(TessError::Invalid(
                        "planar boundary exceeds the point limit".into(),
                    ));
                }
                points.extend_from_slice(boundary);
                loops.push(start..points.len());
                region_of.push(index);
                named += 1;
            }
            if named == 0 {
                return Err(TessError::Invalid(
                    "a planar region needs an outline".into(),
                ));
            }
        }
        let (extra, triangles) = mesher::cdt::triangulate_union(&points, &loops, &region_of)
            .ok_or_else(|| {
                TessError::Invalid("planar boundaries could not be triangulated".into())
            })?;
        points.extend(extra);
        Ok((points, triangles))
    })
}

/// Why the kernel's evaluator refused a curve or surface, in the words the mesher reports.
pub(crate) fn eval_message(e: rigcad_brep::eval::EvalError) -> String {
    match e {
        rigcad_brep::eval::EvalError::Unsupported(what) => format!("not supported yet: {what}"),
        rigcad_brep::eval::EvalError::Invalid(what)
        | rigcad_brep::eval::EvalError::TooLarge(what)
        | rigcad_brep::eval::EvalError::Unevaluable(what)
        | rigcad_brep::eval::EvalError::Degenerate(what)
        | rigcad_brep::eval::EvalError::OffRange(what) => what,
    }
}

#[cfg(test)]
mod reexport_tests {
    include!(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/unit/lib_reexport_tests.rs"));
}
