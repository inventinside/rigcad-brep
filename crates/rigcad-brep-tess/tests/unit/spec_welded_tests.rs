    use super::*;

    /// The vertex past `u32::MAX` is an error naming the count, not a second vertex numbered
    /// `u32::MAX` (as the index was capped before). Only where `usize` holds a count past
    /// `u32::MAX` (64-bit targets): on 32-bit ones no such count exists.
    #[cfg(target_pointer_width = "64")]
    #[test]
    fn a_vertex_past_u32_max_is_an_error_not_a_capped_index() {
        assert_eq!(vertex_index(0), Ok(0));
        assert_eq!(vertex_index(u32::MAX as usize), Ok(u32::MAX));
        let past = u32::MAX as usize + 1;
        assert_eq!(
            vertex_index(past),
            Err(TessError::TooManyVertices { vertices: past + 1 })
        );
        let message = vertex_index(past).unwrap_err().to_string();
        assert!(message.contains(&u32::MAX.to_string()), "{message}");
    }

    #[test]
    fn parallel_welded_matches_serial_bit_for_bit() {
        use crate::{EvalSurface, FacePlan};
        use rigcad_brep::Vec3 as K;

        let w = std::f64::consts::FRAC_1_SQRT_2;
        let nurbs = EvalSurface::nurbs(
            [2, 1],
            [vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], vec![0.0, 0.0, 1.0, 1.0]],
            [3, 2],
            vec![
                [1.0, 0.0, 0.0, 1.0],
                [w, w, 0.0, w],
                [0.0, 1.0, 0.0, 1.0],
                [1.0, 0.0, 2.0, 1.0],
                [w, w, 2.0 * w, w],
                [0.0, 1.0, 2.0, 1.0],
            ],
        );
        let degenerate = EvalSurface::Plane {
            origin: K::ZERO,
            du: K::ZERO,
            dv: K::ZERO,
        };
        let shared_a = Vec3::new(1.0, 0.0, 0.0);
        let shared_b = Vec3::new(0.0, 1.0, 0.0);
        let grid_uv: Vec<[f64; 2]> = (0..64u32)
            .map(|k| [f64::from(k % 8) / 7.0, f64::from(k / 8) / 7.0])
            .collect();
        let mut tris = Vec::new();
        for r in 0..7u32 {
            for c in 0..7u32 {
                let i = r * 8 + c;
                tris.push([i, i + 1, i + 8]);
                tris.push([i + 1, i + 9, i + 8]);
            }
        }
        let mut faces = Vec::new();
        for fi in 0..8u32 {
            faces.push(FacePlan {
                face: fi,
                surface: Some(u32::from(fi == 4)),
                uv: grid_uv.clone(),
                fixed: vec![shared_a, shared_b],
                normals: vec![],
                flip: false,
                triangles: tris.clone(),
                poles: vec![],
            });
        }
        let plan = TessPlan {
            surfaces: vec![nurbs, degenerate],
            faces,
            edges: vec![vec![shared_a, shared_b]],
            edge_faces: vec![vec![0, 1]],
        };
        assert!(plan.parallel_eval());
        let (serial_mesh, serial_refused) = plan.welded_with_parallel(false).unwrap();
        let (par_mesh, par_refused) = plan.welded_with_parallel(true).unwrap();
        let (auto_mesh, auto_refused) = plan.welded().unwrap();
        assert_eq!(serial_refused.len(), 1);
        assert_eq!(serial_refused[0].face, 4);
        assert_eq!(serial_refused, par_refused);
        assert_eq!(serial_refused, auto_refused);
        let bits = |vs: &[Vec3]| -> Vec<[u64; 3]> {
            vs.iter()
                .map(|v| [v.x.to_bits(), v.y.to_bits(), v.z.to_bits()])
                .collect()
        };
        for other in [&par_mesh, &auto_mesh] {
            assert_eq!(bits(&serial_mesh.positions), bits(&other.positions));
            assert_eq!(serial_mesh.triangles, other.triangles);
            assert_eq!(serial_mesh.tri_face, other.tri_face);
            assert_eq!(serial_mesh.edges, other.edges);
        }
    }
