    use rigcad_brep_record::Vec3;

    #[test]
    fn planar_region_triangulation_keeps_holes() {
        let loops = vec![
            vec![[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]],
            vec![[3.0, 3.0], [3.0, 7.0], [7.0, 7.0], [7.0, 3.0]],
        ];
        let (points, triangles) = crate::triangulate_planar(&loops).unwrap();
        let area: f64 = triangles
            .iter()
            .map(|triangle| {
                let [a, b, c] = triangle.map(|index| points[index as usize]);
                ((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])) * 0.5
            })
            .sum();
        assert!((area - 84.0).abs() < 1e-9, "{area}");
    }

    #[test]
    fn planar_region_triangulation_clips_crossing_and_overlapping_holes() {
        let loops = vec![
            vec![[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]],
            vec![[8.0, 2.0], [12.0, 2.0], [12.0, 6.0], [8.0, 6.0]],
            vec![[9.0, 4.0], [11.0, 4.0], [11.0, 8.0], [9.0, 8.0]],
        ];
        let (points, triangles) = crate::triangulate_planar(&loops).unwrap();
        let area: f64 = triangles
            .iter()
            .map(|triangle| {
                let [a, b, c] = triangle.map(|index| points[index as usize]);
                ((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])) * 0.5
            })
            .sum();
        assert!((area - 90.0).abs() < 1e-9, "{area}");
    }

    /// A plan's surfaces, read through this crate's names alone.
    fn surfaces(plan: &crate::TessPlan) -> &[crate::EvalSurface] {
        &plan.surfaces
    }

    #[test]
    fn a_plans_surfaces_are_built_and_read_through_this_crate() {
        let plane = crate::EvalSurface::Plane {
            origin: crate::vec3(Vec3::new(1.0, 2.0, 3.0)),
            du: crate::vec3(Vec3::new(1.0, 0.0, 0.0)),
            dv: crate::vec3(Vec3::new(0.0, 1.0, 0.0)),
        };
        let crate::EvalSurface::Plane { origin, .. } = &plane else {
            panic!("{plane:?}")
        };
        assert_eq!(crate::record_vec3(*origin), Vec3::new(1.0, 2.0, 3.0));
        let plan = crate::TessPlan {
            surfaces: vec![plane.clone()],
            ..Default::default()
        };
        assert_eq!(surfaces(&plan), [plane]);
    }
