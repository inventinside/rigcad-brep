//! Native face parameters mapped into the common kernel evaluator.
use crate::{Result, TessError};
use rigcad_brep::eval::plan::EvalSurface;
use rigcad_brep_record::brep;

pub(crate) use rigcad_brep::eval::surface_plan::Params;

pub(crate) fn eval_surface(
    surface: &brep::Surface,
    domain: [[f64; 2]; 2],
) -> Result<(EvalSurface, Params)> {
    let surface = rigcad_brep_convert::surface(surface)
        .map_err(|error| TessError::Invalid(format!("tessellation: {error}")))?;
    rigcad_brep::eval::surface_plan::eval_surface(&surface, domain)
        .map_err(|error| TessError::Failed(format!("tessellation: {}", crate::eval_message(error))))
}

#[cfg(test)]
mod tests {
    include!(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/unit/mesher/surface.rs"));
}
