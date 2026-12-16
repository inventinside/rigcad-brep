    use super::*;
    use rigcad_brep::eval::plan::EvalCurve;

    const THIRTY: Option<Turn> = Some(Turn { angle: std::f64::consts::PI / 6.0, floor: 0.0 });

    #[test]
    fn a_cylinder_is_sized_by_its_radius() {
        let s = EvalSurface::Revolved {
            profile: EvalCurve { degree: 1, knots: vec![0.0, 0.0, 1.0, 1.0], ctrl: vec![[3.0, 0.0, 0.0, 1.0], [3.0, 0.0, 40.0, 1.0]] },
            origin: Vec3::ZERO,
            axis: Vec3::Z,
            transform: [[1.0, 0.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0]],
            swap: false,
        };
        // A 20 mm body: sides from 1 mm (the floor, a quarter of the longest) to 4 mm.
        let rules = Rules::new(0.01, 20.0, THIRTY);
        let (h, speed) = face_size(&s, &super::super::uv::domain(&s), &rules);
        // r = 3: 30° of turn is 1.57 mm; the 0.01 mm sag chord is √(8·3·0.01) = 0.49 mm, times the
        // aspect, unless that is under the floor.
        assert!((h - (ASPECT * (8.0 * 3.0 * 0.01f64).sqrt()).max(20.0 * MAX_LEN_FRACTION * MIN_LEN_FRACTION)).abs() < 0.01, "{h}");
        assert!((speed[0] - 40.0).abs() < 1e-6 && (speed[1] - 3.0).abs() < 1e-6, "{speed:?}");
        // Coarser: the turn limit governs.
        let (h, _) = face_size(&s, &super::super::uv::domain(&s), &Rules::new(0.5, 100.0, THIRTY));
        assert!((h - (ASPECT * 3.0 * std::f64::consts::PI / 6.0).max(100.0 * MAX_LEN_FRACTION * MIN_LEN_FRACTION)).abs() < 0.01, "{h}");
        // Without a facet angle the sag alone: √(8·3·0.5) = 3.46 mm, four times along.
        let (h, _) = face_size(&s, &super::super::uv::domain(&s), &Rules::new(0.5, 100.0, None));
        assert!((h - ASPECT * (8.0 * 3.0 * 0.5f64).sqrt()).abs() < 0.01, "{h}");
        // A turn that sags below its floor does not divide.
        let floored = Some(Turn { angle: std::f64::consts::PI / 6.0, floor: 1.0 });
        let (h, _) = face_size(&s, &super::super::uv::domain(&s), &Rules::new(0.5, 100.0, floored));
        assert!((h - ASPECT * (8.0 * 3.0 * 0.5f64).sqrt()).abs() < 0.01, "{h}");
    }

    #[test]
    fn a_flat_spline_is_planar_and_a_bent_one_is_not() {
        let patch = |z: f64| {
            EvalSurface::nurbs(
                [1, 1],
                [vec![0.0, 0.0, 1.0, 1.0], vec![0.0, 0.0, 1.0, 1.0]],
                [2, 2],
                vec![[0.0, 0.0, 0.0, 1.0], [4.0, 0.0, 0.0, 1.0], [0.0, 3.0, 0.0, 1.0], [4.0, 3.0, z, 1.0]],
            )
        };
        assert!(planar(&patch(0.0)));
        assert!(!planar(&patch(0.5)));
        let rules = Rules::new(0.01, 100.0, THIRTY);
        let (h, speed) = face_size(&patch(0.0), &super::super::uv::domain(&patch(0.0)), &rules);
        assert_eq!(h, f64::INFINITY);
        assert!((speed[0] - 4.0).abs() < 1e-9 && (speed[1] - 3.0).abs() < 1e-9, "{speed:?}");
        // The twisted patch (a hyperbolic paraboloid) has curvature: a smaller side.
        assert!(face_size(&patch(0.5), &super::super::uv::domain(&patch(0.5)), &rules).0 < rules.max_len);
    }

    #[test]
    fn a_tiny_radius_does_not_shrink_the_side_below_the_floor() {
        let s = EvalSurface::Revolved {
            profile: EvalCurve { degree: 1, knots: vec![0.0, 0.0, 1.0, 1.0], ctrl: vec![[0.05, 0.0, 0.0, 1.0], [0.05, 0.0, 80.0, 1.0]] },
            origin: Vec3::ZERO,
            axis: Vec3::Z,
            transform: [[1.0, 0.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0]],
            swap: false,
        };
        let rules = Rules::new(0.1, 100.0, THIRTY);
        let (h, _) = face_size(&s, &super::super::uv::domain(&s), &rules);
        assert!((h - rules.max_len * MIN_LEN_FRACTION).abs() < 1e-9, "{h}");
    }

    #[test]
    fn a_plane_has_no_size_cap() {
        let s = EvalSurface::Plane { origin: Vec3::ZERO, du: Vec3::X, dv: Vec3::Y };
        let rules = Rules::new(0.01, 100.0, THIRTY);
        assert_eq!(face_size(&s, &super::super::uv::domain(&s), &rules).0, f64::INFINITY);
    }
