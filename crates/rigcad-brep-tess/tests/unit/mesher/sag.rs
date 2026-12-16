    use super::*;
    use rigcad_brep::eval::plan::EvalSurface;

    /// Refining and flipping a coarse patch of a cylinder (every sag over the tolerance, so the
    /// nodes are looked at by many triangles, sides and rounds) asks the pole question once per
    /// node and direction, not once per look. Ported from #13559.
    #[test]
    fn the_pole_question_is_asked_once_per_node() {
        use rigcad_brep::eval::plan::EvalCurve;
        let s = EvalSurface::Revolved {
            profile: EvalCurve { degree: 1, knots: vec![0.0, 0.0, 1.0, 1.0], ctrl: vec![[3.0, 0.0, 0.0, 1.0], [3.0, 0.0, 4.0, 1.0]] },
            origin: Vec3::ZERO,
            axis: Vec3::Z,
            transform: [[1.0, 0.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0]],
            swap: false,
        };
        let n = 6u32;
        let mut uv: Vec<[f64; 2]> = Vec::new();
        for i in 0..=n {
            for j in 0..=n {
                uv.push([f64::from(i) / f64::from(n), 3.0 * f64::from(j) / f64::from(n)]);
            }
        }
        let mut tris: Vec<[u32; 3]> = Vec::new();
        for i in 0..n {
            for j in 0..n {
                let a = i * (n + 1) + j;
                let (b, c, d) = (a + 1, a + n + 1, a + n + 2);
                tris.push([a, c, d]);
                tris.push([a, d, b]);
            }
        }
        let s = super::super::poles::Face::new(s, 0.0);
        let poles = Poles::new(&s, 1e-9);
        let start = uv.len();
        refine(&s, 5e-2, &poles, &[], &mut uv, &mut tris, RefineLimits { points: 300, seam_periods: [None; 2] });
        flip(&s, 5e-2, &poles, &[], &uv, &mut tris);
        assert!(uv.len() > 2 * start, "{} nodes: not refined", uv.len());
        assert!(poles.asked.get() > 0);
        assert!(poles.asked.get() <= 2 * uv.len(), "{} questions for {} nodes", poles.asked.get(), uv.len());
    }
