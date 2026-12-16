//! # solidcore
//!
//! The kernel's one public crate (`docs/layers.md`): it holds no code, only the re-exports of the
//! crates the kernel is built from, so every `rigcad_brep::<module>::…` path names the same item
//! wherever the module lives. The kernel's documentation is [`rigcad_brep_kernel`]'s.
#![forbid(unsafe_code)]

pub use rigcad_brep_blend::blend;
pub use rigcad_brep_kernel::*;
pub use rigcad_brep_offset::{offset, topology};
pub use rigcad_brep_sweep::{prism, sweep};
