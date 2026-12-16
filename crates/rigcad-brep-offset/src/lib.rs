//! # rigcad-brep-offset
//!
//! Offsetting, shelling and thickening of solids, and the local operation that drives them
//! (docs/offset-and-shell.md). A layer of the kernel: it builds on `rigcad-brep-kernel`, and
//! nothing below it names it.
//!
//! The modules keep their paths: the kernel's modules are re-exported under their own names,
//! so `crate::<module>::…` resolves as it did, and `offset` and `topology` join the kernel's
//! parts of them with this crate's.
#![forbid(unsafe_code)]

pub mod offset;
pub mod topology;

pub(crate) use rigcad_brep_blend::blend;
pub(crate) use rigcad_brep_kernel::{
    boolean, curve, error, geom, heal, intersect, kernel, mass, math, nurbs, primitive, profile,
    query, surface, Result, SolidError,
};
pub(crate) use rigcad_brep_sweep::sweep;
