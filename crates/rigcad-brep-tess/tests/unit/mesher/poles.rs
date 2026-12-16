    use super::*;

    /// The memo gives the kernel's own answer at every node, and asks the kernel once per
    /// iso-line: on a 9 x 9 grid of each curved face of the coil and of a sphere (whose poles
    /// collapse a whole row), 2 directions x 9 iso-lines x 2 reaches, not 324 questions.
    #[test]
    fn the_pole_classifier_is_asked_once_per_iso_line() {
        for name in ["smlib_coil_lower_half", "sphere_r4"] {
            for face in &crate::fixtures::fixture(name).faces {
                let Ok((s, _)) = super::super::surface::eval_surface(face.parameters(), face.domain) else { panic!("{name}: evaluates") };
                if matches!(s, EvalSurface::Plane { .. }) {
                    continue;
                }
                let f = Face::new(s, 0.0);
                let dom = super::super::uv::domain(&f);
                let [(u0, u1), (v0, v1)] = dom.range.map(|r| r.unwrap_or((0.0, 1.0)));
                let at = |a: f64, b: f64, i: usize| a + (b - a) * i as f64 / 8.0;
                for reach in [0.0, 1e-3] {
                    for i in 0..9 {
                        for j in 0..9 {
                            let q = [at(u0, u1, i), at(v0, v1, j)];
                            for d in 0..2 {
                                let Ok(want) = rigcad_brep::eval::uv::degenerate_within(f.kernel(), q, d, reach) else { panic!("{name}: classifies {q:?}") };
                                assert_eq!(f.pole(q, d, reach), want, "{name} {q:?}");
                            }
                        }
                    }
                }
                assert_eq!(f.asked(), 2 * 9 * 2, "{name}");
                assert!(f.refusal().is_none(), "{name}");
            }
        }
    }

    /// A node a little past a spline's parameter range is asked at its nearest point of the
    /// range when it lies within the face's tolerance, and refuses the face, naming how far off it
    /// is, when it does not: nothing is taken for the answer past the range.
    #[test]
    fn a_node_past_the_range_is_clamped_within_the_tolerance_and_refused_beyond() {
        let face = &crate::fixtures::fixture("smlib_coil_lower_half").faces[0];
        let Ok((s, _)) = super::super::surface::eval_surface(face.parameters(), face.domain) else { panic!("evaluates") };
        let probe = Face::new(s.clone(), 0.0);
        // A direction the surface does not close along, so the node stays past its range.
        let (Some(lo), Some(hi)) = (probe.kernel().interval(0), probe.kernel().interval(1)) else { panic!("a spline's ranges") };
        let ranges = [lo, hi];
        let Some(k) = (0..2).find(|&k| {
            let mut q = [0.5 * (lo.0 + lo.1), 0.5 * (hi.0 + hi.1)];
            q[k] = ranges[k].1 + 1e-6 * (1.0 + ranges[k].1.abs());
            probe.kernel().wrap(q)[k] > ranges[k].1
        }) else {
            panic!("an open direction")
        };
        let mut on = [0.5 * (lo.0 + lo.1), 0.5 * (hi.0 + hi.1)];
        on[k] = ranges[k].1;
        let mut off = on;
        off[k] = ranges[k].1 + 1e-6 * (1.0 + ranges[k].1.abs());
        // Within a tolerance of 1 mm: the answer on the range, no refusal.
        let within = Face::new(s.clone(), 1.0);
        for d in 0..2 {
            assert_eq!(within.pole(off, d, 0.0), probe.pole(on, d, 0.0));
        }
        assert!(within.refusal().is_none(), "{:?}", within.refusal());
        // With no tolerance: refused, with the distance named.
        let beyond = Face::new(s, 0.0);
        assert!(!beyond.pole(off, 0, 0.0));
        let Some(why) = beyond.refusal() else { panic!("refused") };
        assert!(why.contains("off the surface's parameter range"), "{why}");
    }
