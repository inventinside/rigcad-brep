    use super::*;
    use crate::vec::VecExt as _;
    use rigcad_brep::eval::plan::EvalCurve;
    use rigcad_brep::math::det;

    fn close(a: Vec3, b: Vec3, tol: f64) -> bool {
        a.dist(b) <= tol
    }

    fn line(a: Vec3, b: Vec3) -> EvalCurve {
        EvalCurve {
            degree: 1,
            knots: vec![0.0, 0.0, 1.0, 1.0],
            ctrl: vec![[a.x, a.y, a.z, 1.0], [b.x, b.y, b.z, 1.0]],
        }
    }

    /// A moved plan evaluates to the plan's points moved, on a rational spline surface (the
    /// translation scales with each weight) and a revolved one (composed with its own map).
    #[test]
    fn a_transformed_plan_evaluates_to_the_moved_points() {
        let (c, s) = (det::cos(0.6f64), det::sin(0.6f64));
        // Turned about z by 0.6 rad, then moved: by columns.
        let m = [
            [c, s, 0.0, 0.0],
            [-s, c, 0.0, 0.0],
            [0.0, 0.0, 1.0, 0.0],
            [5.0, -2.0, 7.0, 1.0],
        ];
        let apply =
            |p: Vec3| Vec3::new(c * p.x - s * p.y + 5.0, s * p.x + c * p.y - 2.0, p.z + 7.0);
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
        let revolved = EvalSurface::Revolved {
            profile: line(Vec3::new(2.0, 0.0, 0.0), Vec3::new(3.0, 0.0, 1.0)),
            origin: K::ZERO,
            axis: K::Z,
            transform: [
                [1.0, 0.0, 0.0, 1.0],
                [0.0, 0.0, -1.0, 2.0],
                [0.0, 1.0, 0.0, 3.0],
            ],
            swap: false,
        };
        let face = |i: u32| FacePlan {
            face: i,
            surface: Some(i),
            uv: vec![[0.1, 0.2], [0.7, 0.4], [0.3, 0.9]],
            fixed: vec![Vec3::new(1.0, 2.0, 3.0)],
            triangles: vec![[0, 1, 2]],
            ..Default::default()
        };
        let plan = TessPlan {
            surfaces: vec![nurbs, revolved],
            faces: vec![face(0), face(1)],
            edges: vec![vec![Vec3::new(1.0, 1.0, 1.0)]],
            edge_faces: vec![vec![0, 1]],
        };
        let (a, b) = (plan.evaluate().0, plan.transformed(&m).evaluate().0);
        assert_eq!(a.triangles, b.triangles);
        for (p, q) in a.positions.iter().zip(&b.positions) {
            assert!(close(apply(*p), *q, 1e-12), "{p:?} -> {q:?}");
        }
        for (n, k) in a.normals.iter().zip(&b.normals) {
            assert!(close(apply(*n) - apply(Vec3::ZERO), *k, 1e-12));
        }
        assert!(close(apply(a.edges[0][0]), b.edges[0][0], 1e-12));
    }

    #[test]
    fn evaluate_uses_fixed_points_and_drops_bad_indices() {
        let plan = TessPlan {
            surfaces: vec![EvalSurface::Plane {
                origin: K::ZERO,
                du: K::X,
                dv: K::Y,
            }],
            faces: vec![FacePlan {
                face: 3,
                surface: Some(0),
                uv: vec![[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]],
                fixed: vec![Vec3::new(0.0, 0.0, 1e-9)],
                normals: vec![],
                flip: true,
                triangles: vec![[0, 1, 2], [0, 1, 7]],
                poles: vec![],
            }],
            edges: vec![],
            edge_faces: vec![],
        };
        let m = plan.evaluate().0;
        assert_eq!(m.positions.len(), 3);
        assert_eq!(
            m.positions.first().copied(),
            Some(Vec3::new(0.0, 0.0, 1e-9))
        );
        assert_eq!(m.triangles, vec![[0, 1, 2]]);
        assert_eq!(m.tri_face, vec![3]);
        assert!(m.normals.iter().all(|n| close(*n, -Vec3::Z, 1e-12)));
        // Faces with triangles, counted without evaluating, are the faces the mesh has: not a
        // face whose only triangle is off its nodes, nor one with none, nor one out of range.
        let mut plan = plan;
        let only = |face: u32, triangles: Vec<[u32; 3]>| FacePlan {
            face,
            uv: vec![[0.0, 0.0]; 3],
            triangles,
            ..Default::default()
        };
        plan.faces.extend([
            only(0, vec![[0, 1, 9]]),
            only(1, vec![]),
            only(2, vec![[2, 1, 0]]),
            only(7, vec![[0, 1, 2]]),
        ]);
        let has = plan.faces_with_triangles(5);
        let mut evaluated = vec![false; 5];
        for f in plan.evaluate().0.tri_face {
            if let Some(h) = evaluated.get_mut(f as usize) {
                *h = true;
            }
        }
        assert_eq!(has, evaluated);
        assert_eq!(has, vec![false, false, true, true, false]);
    }

    #[test]
    fn parallel_evaluate_matches_serial_bit_for_bit() {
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
        let revolved = EvalSurface::Revolved {
            profile: line(Vec3::new(2.0, 0.0, 0.0), Vec3::new(3.0, 0.0, 1.0)),
            origin: K::ZERO,
            axis: K::Z,
            transform: [
                [1.0, 0.0, 0.0, 0.0],
                [0.0, 1.0, 0.0, 0.0],
                [0.0, 0.0, 1.0, 0.0],
            ],
            swap: false,
        };
        let plane = EvalSurface::Plane {
            origin: K::ZERO,
            du: K::X,
            dv: K::Y,
        };
        let degenerate = EvalSurface::Plane {
            origin: K::ZERO,
            du: K::ZERO,
            dv: K::ZERO,
        };
        let grid_uv: Vec<[f64; 2]> = (0..64u32)
            .map(|k| {
                let u = f64::from(k % 8) / 7.0;
                let v = f64::from(k / 8) / 7.0;
                [u, v]
            })
            .collect();
        let mut grid_tris = Vec::new();
        for r in 0..7u32 {
            for c in 0..7u32 {
                let i = r * 8 + c;
                grid_tris.push([i, i + 1, i + 8]);
                grid_tris.push([i + 1, i + 9, i + 8]);
            }
        }
        // Include an out-of-range triangle index to verify filtering matches too.
        grid_tris.push([0, 1, 999]);
        let mut faces = Vec::new();
        for fi in 0..10u32 {
            let surface = match fi {
                3 | 7 => Some(3),
                0 | 2 | 4 | 6 => Some(0),
                1 | 5 | 8 => Some(1),
                _ => Some(2),
            };
            faces.push(FacePlan {
                face: fi,
                surface,
                uv: grid_uv.clone(),
                fixed: vec![Vec3::new(f64::from(fi), 0.25, -0.5)],
                normals: vec![],
                flip: fi % 2 == 1,
                triangles: grid_tris.clone(),
                poles: vec![],
            });
        }
        let plan = TessPlan {
            surfaces: vec![nurbs, revolved, plane, degenerate],
            faces,
            edges: vec![vec![Vec3::new(0.0, 0.25, -0.5), Vec3::new(1.0, 0.25, -0.5)]],
            edge_faces: vec![vec![0, 1]],
        };
        assert!(plan.parallel_eval());
        let (serial_mesh, serial_refused) = plan.evaluate_with_parallel(false);
        let (par_mesh, par_refused) = plan.evaluate_with_parallel(true);
        let (auto_mesh, auto_refused) = plan.evaluate();
        assert_eq!(serial_refused.len(), 2);
        assert_eq!(serial_refused[0].face, 3);
        assert_eq!(serial_refused[1].face, 7);
        assert_eq!(serial_refused, par_refused);
        assert_eq!(serial_refused, auto_refused);
        let bits = |vs: &[Vec3]| -> Vec<[u64; 3]> {
            vs.iter()
                .map(|v| [v.x.to_bits(), v.y.to_bits(), v.z.to_bits()])
                .collect()
        };
        for other in [&par_mesh, &auto_mesh] {
            assert_eq!(bits(&serial_mesh.positions), bits(&other.positions));
            assert_eq!(bits(&serial_mesh.normals), bits(&other.normals));
            assert_eq!(serial_mesh.triangles, other.triangles);
            assert_eq!(serial_mesh.tri_face, other.tri_face);
            assert_eq!(serial_mesh.edges, other.edges);
            assert_eq!(serial_mesh.edge_faces, other.edge_faces);
        }
    }
