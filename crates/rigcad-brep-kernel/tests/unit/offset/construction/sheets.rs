    use super::*;

    /// The quadratic Bezier `(-10, 0), (0, 10), (10, 0)` in xy extruded 20 along z
    /// (`two_spans`: a knot inserted at 1/2), u along the curve, v along z.
    pub(crate) fn parabola(two_spans: bool) -> Nurb {
        let (pts, uk): (Vec<(f64, f64)>, Vec<f64>) = if two_spans {
            (
                vec![(-10.0, 0.0), (-5.0, 5.0), (5.0, 5.0), (10.0, 0.0)],
                vec![0., 0., 0., 0.5, 1., 1., 1.],
            )
        } else {
            (
                vec![(-10.0, 0.0), (0.0, 10.0), (10.0, 0.0)],
                vec![0., 0., 0., 1., 1., 1.],
            )
        };
        let net = pts
            .iter()
            .map(|&(x, y)| vec![CPoint::new(x, y, 0.0, NOW), CPoint::new(x, y, 20.0, NOW)])
            .collect();
        Nurb::new(net, 2, 1, uk, vec![0., 0., 1., 1.]).unwrap()
    }

    /// The rational quarter cylinder r10 about z, 20 high, normal outward (u around,
    /// v up: `S_u x S_v` points away from the axis).
    fn quarter_cylinder() -> Nurb {
        quarter_cylinder_at(0.0, 0.0)
    }

    /// [`quarter_cylinder`] about the vertical line through `(ox, oy)`.
    fn quarter_cylinder_at(ox: f64, oy: f64) -> Nurb {
        let c = core::f64::consts::FRAC_1_SQRT_2;
        let net = [(10.0, 0.0, 1.0), (10.0, 10.0, c), (0.0, 10.0, 1.0)]
            .iter()
            .map(|&(x, y, w)| {
                let (x, y) = (x + ox, y + oy);
                vec![
                    CPoint::new(x * w, y * w, 0.0, w),
                    CPoint::new(x * w, y * w, 20.0 * w, w),
                ]
            })
            .collect();
        Nurb::new(
            net,
            2,
            1,
            vec![0., 0., 0., 1., 1., 1.],
            vec![0., 0., 1., 1.],
        )
        .unwrap()
    }

    /// `|G - (S + d n)|` at a fresh grid of parameters, its largest value.
    fn sampled_error(s: &Nurb, g: &Nurb, d: f64) -> f64 {
        let (ub, vb, ps) = patches(s).unwrap();
        let (gub, gvb, gp) = patches(g).unwrap();
        let mut worst: f64 = 0.0;
        for i in 0..=100 {
            for j in 0..=100 {
                // irrational-ish steps, away from the interpolation nodes
                let u = (f64::from(i) * 0.618_034 / 100.0 + 0.001).fract();
                let v = (f64::from(j) * 0.414_214 / 100.0 + 0.002).fract();
                let (p, n) = point_and_normal(&ub, &vb, &ps, u, v).unwrap();
                let patch = &gp[span_of(&gub, u)][span_of(&gvb, v)];
                let (a, b) = local(patch.range, u, v);
                let gpt = eval3(&patch.p, a, b);
                worst = worst.max((gpt - (p + n * d)).length());
            }
        }
        worst
    }

    /// `s` (a B-spline net) extended `how` past its u max by `e`: its net, the old end now an
    /// interior knot of multiplicity `p` (the joint).
    fn extended_net(s: &Nurb, how: crate::surface::extend::Continuity, e: f64) -> Nurb {
        use crate::nurbs::b_spline_surface::BSplineSurface;
        use crate::surface::side::BoxSide;
        use crate::surface::surface::{Surface, SurfaceKind};
        let k = Kernel::default();
        let src = Surface::from(BSplineSurface::from_gw_nurb(s));
        let dom = src.natural_uv_domain_with_nurb(&k).unwrap();
        let out = src
            .extended_by_distance(&k, &dom, BoxSide::UMax, how, e)
            .unwrap()
            .expect("extended")
            .surface;
        let SurfaceKind::BSpline(net) = out.kind() else {
            panic!("not a B-spline: {out:?}");
        };
        net.gw_nurb().unwrap().clone()
    }

    #[test]
    fn a_tangent_continuous_extension_joint_at_multiplicity_p_is_no_crease() {
        use crate::surface::extend::Continuity;
        let s = parabola(false);
        for how in [Continuity::Natural, Continuity::Tangent, Continuity::Ruled] {
            let g = extended_net(&s, how, 6.0);
            let (p, _) = g.degrees();
            // the joint: the old end, u = 1, now inside at multiplicity p
            let at = g.u_knots().iter().filter(|&&x| x == 1.0).count();
            assert_eq!(at, p, "{how:?}: {:?}", g.u_knots());
            for d in [2.0, -2.0] {
                let tol = 1e-7;
                let made = certified_offset(&Kernel::default(), &g, d, tol).unwrap();
                assert!(made.bound <= tol, "{how:?} d {d}: bound {}", made.bound);
                let err = sampled_error(&g, &made.surface, d);
                assert!(
                    err <= made.bound * 1.000_001 + 1e-12,
                    "{how:?} d {d}: {err}"
                );
            }
        }
    }

    #[test]
    fn a_kink_at_multiplicity_p_is_a_crease() {
        // two quadratic spans meeting at (0, 10) at multiplicity 2, their tangents there
        // (10, 5) and (10, -5): a real crease
        let pts = [
            (-10.0, 0.0),
            (-5.0, 7.5),
            (0.0, 10.0),
            (5.0, 7.5),
            (10.0, 0.0),
        ];
        let net = pts
            .iter()
            .map(|&(x, y)| vec![CPoint::new(x, y, 0.0, NOW), CPoint::new(x, y, 20.0, NOW)])
            .collect();
        let s = Nurb::new(
            net,
            2,
            1,
            vec![0., 0., 0., 0.5, 0.5, 1., 1., 1.],
            vec![0., 0., 1., 1.],
        )
        .unwrap();
        let err = certified_offset(&Kernel::default(), &s, 2.0, 1e-7).unwrap_err();
        assert!(
            matches!(err, SolidError::InvalidInput { reason, .. } if reason.starts_with("a crease")),
            "{err:?}"
        );
        // the same joint made smooth (its neighbours on the tangent through it) is none
        let pts = [
            (-10.0, 0.0),
            (-5.0, 10.0),
            (0.0, 10.0),
            (5.0, 10.0),
            (10.0, 0.0),
        ];
        let net = pts
            .iter()
            .map(|&(x, y)| vec![CPoint::new(x, y, 0.0, NOW), CPoint::new(x, y, 20.0, NOW)])
            .collect();
        let s = Nurb::new(
            net,
            2,
            1,
            vec![0., 0., 0., 0.5, 0.5, 1., 1., 1.],
            vec![0., 0., 1., 1.],
        )
        .unwrap();
        let made = certified_offset(&Kernel::default(), &s, 2.0, 1e-7).unwrap();
        assert!(made.bound <= 1e-7);
    }

    #[test]
    fn radius_classes() {
        assert_eq!(classify_radius(1.0, 1e-6), SheetClass::Regular);
        assert_eq!(classify_radius(-1.0, 1e-6), SheetClass::Inverted);
        assert_eq!(classify_radius(1e-9, 1e-6), SheetClass::Spine);
        assert_eq!(classify_radius(-1e-9, 1e-6), SheetClass::Spine);
    }

    #[test]
    fn parabola_offsets_are_certified_and_agree_at_fresh_points() {
        for two in [false, true] {
            let s = parabola(two);
            for d in [2.0, -2.0, 5.0, -11.0] {
                let tol = 1e-7;
                let made = certified_offset(&Kernel::default(), &s, d, tol).unwrap();
                assert!(made.bound <= tol, "bound {}", made.bound);
                let err = sampled_error(&s, &made.surface, d);
                assert!(
                    err <= made.bound * 1.000_001 + 1e-12,
                    "d {d}: {err} > {}",
                    made.bound
                );
            }
        }
    }

    /// "Certify geometry" off: the sampled net states twice the distance its samples measure,
    /// within the tolerance, and the sheet's certificate proves it within the ceiling a blend
    /// built off is proved within; a net sampling cannot settle is the certified one.
    #[test]
    fn sampled_offsets_state_twice_what_they_measure_and_prove_close_to_it() {
        let k = Kernel::default();
        let cases: Vec<(Nurb, f64)> = [false, true]
            .into_iter()
            .flat_map(|two| [2.0, -2.0, 5.0, -11.0].map(|d| (parabola(two), d)))
            .chain([1.0, -3.0].map(|d| (quarter_cylinder(), d)))
            .collect();
        for (s, d) in cases {
            for tol in [1e-7, 1e-5, 1e-3] {
                let (made, sampled) = sampled_offset(&k, &s, d, tol).unwrap();
                assert!(made.bound <= tol, "d {d} tol {tol}: stated {}", made.bound);
                if !sampled {
                    assert_eq!(made.bound, certified_offset(&k, &s, d, tol).unwrap().bound);
                    continue;
                }
                let measured = sampled_error(&s, &made.surface, d);
                let proved = offset_bound(&k, &s, &made.surface, d).unwrap();
                assert!(
                    measured <= proved * 1.000_001 + 1e-12,
                    "{measured} > {proved}"
                );
                assert!(
                    proved
                        <= crate::surface::procedural_blend::UNCERTIFIED_CEILING * made.bound
                            + 1e-12,
                    "d {d} tol {tol}: proved {proved} past the ceiling of {}",
                    made.bound
                );
            }
        }
    }

    #[test]
    fn rational_cylinder_offset_is_certified() {
        let s = quarter_cylinder();
        for d in [1.0, -3.0] {
            let made = certified_offset(&Kernel::default(), &s, d, 1e-7).unwrap();
            assert!(made.bound <= 1e-7);
            let err = sampled_error(&s, &made.surface, d);
            assert!(err <= made.bound * 1.000_001 + 1e-12);
            // the exact offset is the cylinder of radius 10 + d
            let (ub, vb, gp) = patches(&made.surface).unwrap();
            for &(u, v) in &[(0.1, 0.3), (0.77, 0.5), (0.5, 0.9)] {
                let patch = &gp[span_of(&ub, u)][span_of(&vb, v)];
                let (a, b) = local(patch.range, u, v);
                let p = eval3(&patch.p, a, b);
                let r = (p.x * p.x + p.y * p.y).sqrt();
                assert!((r - (10.0 + d)).abs() <= 1e-7, "{r}");
            }
        }
    }

    #[test]
    fn parabola_folds_past_its_apex_radius() {
        // 1 / k at the apex (x = 0) is 10: the normal S_u x S_v points to -y, at the
        // centre of curvature (0, -5), so a positive distance moves towards it
        for two in [false, true] {
            let s = parabola(two);
            assert_eq!(
                certify_regular(&Kernel::default(), &s, 2.0, None).unwrap(),
                Regularity::Regular
            );
            assert_eq!(
                certify_regular(&Kernel::default(), &s, 5.0, None).unwrap(),
                Regularity::Regular
            );
            assert_eq!(
                certify_regular(&Kernel::default(), &s, 9.5, None).unwrap(),
                Regularity::Regular
            );
            assert_eq!(
                certify_regular(&Kernel::default(), &s, -11.0, None).unwrap(),
                Regularity::Regular
            );
            let Regularity::Folds { largest, .. } =
                certify_regular(&Kernel::default(), &s, 11.0, None).unwrap()
            else {
                panic!("t11 towards the centre folds");
            };
            assert!((largest - 10.0).abs() < 1e-9, "{largest}");
        }
    }

    /// The part `u <= 1/4` of a parameter box (x <= -5 on the parabola).
    struct FirstQuarter;

    impl FaceRegion for FirstQuarter {
        fn place(&self, range: [f64; 4], _: &Reach) -> Place {
            if range[1] <= 0.25 {
                Place::Inside
            } else if range[0] > 0.25 {
                Place::Outside
            } else {
                Place::Unknown
            }
        }
        fn contains(&self, u: f64, _: f64) -> bool {
            u <= 0.25
        }
    }

    /// #20961: a fold off the face says nothing of the face's offset. On the parabola
    /// `y = (100 - x^2) / 20` (x = 20u - 10) the radius of curvature is
    /// `10 (1 + x^2 / 100)^(3/2)`, 10 at the apex and `10 * 1.25^(3/2) = 13.975...` at
    /// x = -5, the least over `u <= 1/4`: there an 11 offset, which folds at the apex, is
    /// regular, and a 15 one folds, naming that radius.
    #[test]
    fn a_fold_off_the_face_is_not_the_faces() {
        let at_quarter = 10.0 * det::powf(1.25f64, 1.5);
        for two in [false, true] {
            let s = parabola(two);
            let k = Kernel::default();
            assert!(matches!(
                certify_regular(&k, &s, 11.0, None).unwrap(),
                Regularity::Folds { .. }
            ));
            assert_eq!(
                certify_regular_on(&k, &s, 11.0, None, &FirstQuarter, None).unwrap(),
                Regularity::Regular
            );
            let Regularity::Folds { largest, .. } =
                certify_regular_on(&k, &s, 15.0, None, &FirstQuarter, None).unwrap()
            else {
                panic!("a 15 offset folds on u <= 1/4");
            };
            assert!(
                (largest - at_quarter).abs() < 1e-9,
                "{largest} vs {at_quarter}"
            );
        }
    }

    /// The part `0.30 <= u <= 0.31` of a parameter box: no sample of the 9 x 9 grid of a
    /// patch over `[0, 1]` or `[0, 1/2]` falls on it.
    struct Sliver;

    impl FaceRegion for Sliver {
        fn place(&self, range: [f64; 4], _: &Reach) -> Place {
            if range[0] >= 0.30 && range[1] <= 0.31 {
                Place::Inside
            } else if range[1] < 0.30 || range[0] > 0.31 {
                Place::Outside
            } else {
                Place::Unknown
            }
        }
        fn contains(&self, u: f64, _: f64) -> bool {
            (0.30..=0.31).contains(&u)
        }
    }

    /// A face between the sizing's samples is still sized from the point where its fold was
    /// proved: on the parabola over `0.30 <= u <= 0.31` (x from -4 to -3.8) the radius of
    /// curvature `10 (1 + x^2 / 100)^(3/2)` is least at x = -3.8, `10 * 1.1444^(3/2)`, and a
    /// 15 offset folds there.
    #[test]
    fn a_sliver_between_the_samples_is_sized() {
        let least = 10.0 * det::powf(1.1444f64, 1.5);
        for two in [false, true] {
            let s = parabola(two);
            let Regularity::Folds { largest, .. } =
                certify_regular_on(&Kernel::default(), &s, 15.0, None, &Sliver, None).unwrap()
            else {
                panic!("a 15 offset folds on the sliver");
            };
            assert!((largest - least).abs() < 1e-9, "{largest} vs {least}");
        }
    }

    /// The quadratic profile `(0, 0), (400, 0), (800 - c, 0), (800, c), (800, 400), (800, 800),
    /// (760, 840), (700, 840)` in xy (uniform knots, six spans), ruled from `c = 300` at z = 0 to
    /// `c = 0` at z = 100: at z = 100 two control points coincide and the profile comes to a
    /// corner, so the bend at `u = 1/3` tightens to no radius at all towards that end (a hull's
    /// chine whose rows of control points meet at its end). Its NURB normal points out of the
    /// bend, so an offset by -5 folds near the corner. Sampled 9 x 9 per patch, no sample sees
    /// the bend tighter than 10 (the one at the corner has no normal), and the radius named was
    /// once the least sample, 10.26 at `u = 1/6`, more than the 5 asked: a size that cannot be
    /// the largest wall. The size named is now less than 5, found from the fold, and the fold's
    /// point lies on the bend, near (800 - c / 2, c / 2) for some `c` between 0 and 300.
    #[test]
    fn a_bend_that_tightens_between_the_samples_names_a_wall_less_than_the_distance() {
        let profile = |c: f64| {
            [
                (0.0, 0.0),
                (400.0, 0.0),
                (800.0 - c, 0.0),
                (800.0, c),
                (800.0, 400.0),
                (800.0, 800.0),
                (760.0, 840.0),
                (700.0, 840.0),
            ]
        };
        let net = profile(300.0)
            .iter()
            .zip(profile(0.0).iter())
            .map(|(&(x0, y0), &(x1, y1))| {
                vec![
                    CPoint::new(x0, y0, 0.0, NOW),
                    CPoint::new(x1, y1, 100.0, NOW),
                ]
            })
            .collect();
        let u = vec![
            0.,
            0.,
            0.,
            1. / 6.,
            2. / 6.,
            3. / 6.,
            4. / 6.,
            5. / 6.,
            1.,
            1.,
            1.,
        ];
        let s = Nurb::new(net, 2, 1, u, vec![0., 0., 1., 1.]).unwrap();
        let k = Kernel::default();
        let Regularity::Folds { largest, at } = certify_regular(&k, &s, -5.0, None).unwrap() else {
            panic!("a -5 offset folds where the bend tightens");
        };
        assert!(largest < 5.0, "{largest}");
        let Some([x, y, z]) = at else {
            panic!("the fold's point is named");
        };
        // near the bend, far from (450, 0, 0), where the least sample was
        assert!(
            x > 600.0 && x <= 800.0 + 1e-6 && y > -1e-6 && y < 200.0 && (0.0..=100.0).contains(&z),
            "{x} {y} {z}"
        );
        // on whichever side, a fold never names a wall as thick as the distance
        for d in [-5.0, 5.0, -0.5, 0.5] {
            if let Regularity::Folds { largest, .. } = certify_regular(&k, &s, d, None).unwrap() {
                assert!(largest < d.abs(), "{d}: {largest}");
            }
        }
    }

    /// A flat patch (z = 0) whose top row leaves its corner along its side, so the normal
    /// vanishes there: no curvature to size a wall by, whichever side, and no proof.
    #[test]
    fn a_flat_patch_tangent_at_a_corner_names_no_wall() {
        let pts = [
            [(0.0, 0.0), (0.0, 10.0)],
            [(5.0, 0.0), (0.0, 15.0)],
            [(10.0, 0.0), (5.0, 15.0)],
        ];
        let net = pts
            .iter()
            .map(|row| {
                row.iter()
                    .map(|&(x, y)| CPoint::new(x, y, 0.0, NOW))
                    .collect()
            })
            .collect();
        let s = Nurb::new(
            net,
            2,
            1,
            vec![0., 0., 0., 1., 1., 1.],
            vec![0., 0., 1., 1.],
        )
        .unwrap();
        for d in [1.0, -1.0] {
            assert_eq!(
                certify_regular(&Kernel::default(), &s, d, None).unwrap(),
                Regularity::NotCertified
            );
        }
    }

    #[test]
    fn rational_cylinder_folds_inside_its_radius() {
        let s = quarter_cylinder();
        assert_eq!(
            certify_regular(&Kernel::default(), &s, -9.0, None).unwrap(),
            Regularity::Regular
        );
        let Regularity::Folds { largest, .. } =
            certify_regular(&Kernel::default(), &s, -10.5, None).unwrap()
        else {
            panic!("an inset past the radius folds");
        };
        assert!((largest - 10.0).abs() < 1e-9, "{largest}");
    }

    /// #13685: inset by exactly its radius the cylinder's offset collapses onto its axis,
    /// `Q = 0` everywhere, and its patches' middles evaluate `Q` a few ulps either side of 0.
    /// A middle below 0 by rounding is no fold: no fold is proved, the budget runs out, and
    /// the answer is not certified, never a fold naming a size (goldens
    /// `member_cylinder_extend_inset_at_radius` measured `Q = -1.1e-13` there).
    #[test]
    fn a_cylinder_inset_by_its_radius_is_not_certified_never_a_fold() {
        let s = quarter_cylinder();
        assert_eq!(
            certify_regular(&Kernel::default(), &s, -10.0, None).unwrap(),
            Regularity::NotCertified
        );
    }

    /// The fold witness: on the quarter cylinder (radius 10, its NURB normal outward), an
    /// inset past the radius is proved to fold at any point, one by exactly the radius
    /// (`det(I - d W) = 0`) is not, nor is one short of it.
    #[test]
    fn a_fold_is_proved_only_past_the_radius() {
        let net = witness_net(&quarter_cylinder()).unwrap();
        for (u, v) in [(0.5, 0.5), (0.1, 0.9), (0.9, 0.2)] {
            assert!(proved_fold(&net, -10.5, u, v), "{u} {v}");
            assert!(!proved_fold(&net, -10.0, u, v), "{u} {v}");
            assert!(!proved_fold(&net, -9.5, u, v), "{u} {v}");
            assert!(!proved_fold(&net, 10.5, u, v), "{u} {v}");
        }
    }

    /// The quarter cylinder's homogeneous net degree-elevated to (`p`, `q`) (each step
    /// `Q_i = i/(n+1) P_(i-1) + (1 - i/(n+1)) P_i` on the weighted points): the same
    /// surface, of a G2 round's degrees.
    fn elevated_quarter_cylinder(p: usize, q: usize) -> Nurb {
        let lerp = |a: CPoint, b: CPoint, t: f64| {
            CPoint::new(
                a.x * t + b.x * (1.0 - t),
                a.y * t + b.y * (1.0 - t),
                a.z * t + b.z * (1.0 - t),
                a.w * t + b.w * (1.0 - t),
            )
        };
        let elevate = |row: &[CPoint]| -> Vec<CPoint> {
            let n = row.len() - 1;
            let mut out = vec![row[0]];
            for i in 1..=n {
                let t = i as f64 / (n + 1) as f64;
                out.push(lerp(row[i - 1], row[i], t));
            }
            out.push(row[n]);
            out
        };
        let base = quarter_cylinder();
        let mut net: Vec<Vec<CPoint>> = base.cpts();
        while net.len() < p + 1 {
            let columns: Vec<Vec<CPoint>> = (0..net[0].len())
                .map(|j| elevate(&net.iter().map(|r| r[j]).collect::<Vec<_>>()))
                .collect();
            net = (0..columns[0].len())
                .map(|i| columns.iter().map(|c| c[i]).collect())
                .collect();
        }
        while net[0].len() < q + 1 {
            net = net.iter().map(|r| elevate(r)).collect();
        }
        let knots = |d: usize| {
            let mut k = vec![0.0; d + 1];
            k.extend(vec![1.0; d + 1]);
            k
        };
        Nurb::new(net, p, q, knots(p), knots(q)).unwrap()
    }

    /// #2487: a rational patch of a G2 round's degrees (septic across, cubic along: the
    /// quarter cylinder elevated) is certified regular outside its radius and folds inside
    /// it at that radius. Its regularity form `Q` is of degree 112 across, past the
    /// Bernstein forms' cap, which refused it (and with it the offset of every body with a
    /// G2 round, status 1001); with `w` divided out it is of degree 80.
    #[test]
    fn a_septic_rational_patch_is_certified_as_its_cylinder() {
        let s = elevated_quarter_cylinder(7, 3);
        let k = Kernel::default();
        assert_eq!(
            certify_regular(&k, &s, 2.0, None).unwrap(),
            Regularity::Regular
        );
        assert_eq!(
            certify_regular(&k, &s, -9.0, None).unwrap(),
            Regularity::Regular
        );
        let Regularity::Folds { largest, .. } = certify_regular(&k, &s, -10.5, None).unwrap()
        else {
            panic!("an inset past the radius folds");
        };
        assert!((largest - 10.0).abs() < 1e-9, "{largest}");
    }

    /// A patch whose margin lies inside its forms' counted rounding is not certified, and
    /// one whose margin is past it is: `q0` and `q1` constant 1 and `X` just below 1, so
    /// `Q = 1 - X` is positive as computed in both. A form with a NaN coefficient (an
    /// overflow, which the coefficients' extremes pass over) or an infinite bound
    /// certifies nothing.
    #[test]
    fn a_margin_inside_the_counted_rounding_is_not_certified() {
        let b = Binomials::new();
        let form = |x: f64, err: f64| Bounded {
            f: Bernstein2::constant(x),
            err,
        };
        let forms = |margin: f64, err: f64| RegularityForms {
            q0: form(1.0, err),
            q1: form(1.0, 0.0),
            x2: form((1.0 - margin) * (1.0 - margin), 0.0),
            pole_factored: false,
        };
        assert!(!forms(1e-12, 1e-10).certified(&b).unwrap());
        assert!(forms(1e-8, 1e-10).certified(&b).unwrap());
        assert!(!forms(1e-8, f64::INFINITY).certified(&b).unwrap());
        let mut overflowed = forms(1e-8, 0.0);
        overflowed.q0 = Bounded {
            f: Bernstein2::new(1, 0, vec![1.0, f64::NAN]).unwrap(),
            err: 0.0,
        };
        assert!(!overflowed.certified(&b).unwrap());
    }

    /// The regularity forms are built in the patch's own frame, so their counted rounding
    /// follows the patch's size, not its distance from the origin: the quarter cylinder
    /// (radius 10) moved 10^12 from the origin certifies as it does at the origin, regular
    /// inset to 9.5 and outset, not certified inset by its radius (`Q = 0` everywhere), a
    /// fold past it.
    #[test]
    fn a_cylinder_far_from_the_origin_is_certified_as_at_the_origin() {
        let k = Kernel::default();
        for (s, far) in [
            (quarter_cylinder(), false),
            (quarter_cylinder_at(1e12, -1e12), true),
        ] {
            for d in [-5.0, -9.0, -9.5, 5.0] {
                assert_eq!(
                    certify_regular(&k, &s, d, None).unwrap(),
                    Regularity::Regular,
                    "{d} {far}"
                );
            }
            assert_eq!(
                certify_regular(&k, &s, -10.0, None).unwrap(),
                Regularity::NotCertified,
                "{far}"
            );
            let Regularity::Folds { largest, .. } = certify_regular(&k, &s, -10.5, None).unwrap()
            else {
                panic!("an inset past the radius folds ({far})");
            };
            assert!((largest - 10.0).abs() < 1e-3, "{largest} {far}");
        }
    }

    /// 32 of the 472 spans of the round from #18557: a 0.28 round along the top edge of an
    /// extruded spline outline, rational of degree 3 along the edge and 2 across, written
    /// out as its Bezier patches (`tests/data/issue_18557_spline_round_spans.json`).
    fn spline_round_spans() -> Nurb {
        let data: serde_json::Value = serde_json::from_str(include_str!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/tests/data/issue_18557_spline_round_spans.json"
        )))
        .unwrap();
        let floats = |v: &serde_json::Value| -> Vec<f64> {
            v.as_array()
                .unwrap()
                .iter()
                .map(|x| x.as_f64().unwrap())
                .collect()
        };
        let net = data["net"]
            .as_array()
            .unwrap()
            .iter()
            .map(|row| {
                row.as_array()
                    .unwrap()
                    .iter()
                    .map(|c| match floats(c)[..] {
                        [x, y, z, w] => CPoint::new(x, y, z, w),
                        _ => panic!("a control point is x, y, z, w"),
                    })
                    .collect()
            })
            .collect();
        let degree = |key: &str| usize::try_from(data[key].as_u64().unwrap()).unwrap();
        Nurb::new(
            net,
            degree("p"),
            degree("q"),
            floats(&data["u"]),
            floats(&data["v"]),
        )
        .unwrap()
    }

    /// #18557: a shell 0.24 thick insets the 0.28 round by 86 % of its radius. The offset
    /// is regular, `det(I - d W)` about 1 - 0.24 / 0.28 = 0.14 across the round, and is
    /// certified within the patch budget; bounding `q0` and `X q1` apart took about 790
    /// patches for each of these 32 and ran out of it. Inset by its radius it is not
    /// certified (the offset collapses onto the round's spine), and past it the offset
    /// folds, naming the round's radius 0.28, to the net's approximation of the round.
    #[test]
    fn a_round_inset_close_to_its_radius_is_certified_within_the_budget() {
        let s = spline_round_spans();
        let k = Kernel::default();
        for d in [-0.24, -0.2, -0.1] {
            assert_eq!(
                certify_regular(&k, &s, d, None).unwrap(),
                Regularity::Regular,
                "{d}"
            );
        }
        assert_ne!(
            certify_regular(&k, &s, -0.28, None).unwrap(),
            Regularity::Regular
        );
        let Regularity::Folds { largest, .. } = certify_regular(&k, &s, -0.3, None).unwrap() else {
            panic!("an inset past the round's radius folds");
        };
        assert!((largest - 0.28).abs() < 1e-5, "{largest}");
    }

    /// The forms restricted to `[u0, u1] x [v0, v1]`, each form by [`Bernstein2::restrict`] on
    /// its own: the reference the split pieces are compared with.
    fn restricted(f: &ErrorForms, [u0, u1, v0, v1]: [f64; 4]) -> ErrorForms {
        ErrorForms {
            e: f.e.restrict(u0, u1, v0, v1),
            t: f.t.restrict(u0, u1, v0, v1),
            x2: f.x2.restrict(u0, u1, v0, v1),
            side: f.side.restrict(u0, u1, v0, v1),
            w: f.w.as_ref().map(|w| w.restrict(u0, u1, v0, v1)),
        }
    }

    /// The bounds after splitting into quarters, after halving in u and after halving in v,
    /// as the certificate first took them: each piece restricted from the whole patch.
    fn split_bounds_by_restriction(f: &ErrorForms, d: f64) -> [f64; 3] {
        let worst = |pieces: &[[f64; 4]]| {
            pieces
                .iter()
                .map(|&piece| restricted(f, piece).bound(d))
                .fold(0.0, f64::max)
        };
        [
            worst(&[
                [0.0, 0.5, 0.0, 0.5],
                [0.5, 1.0, 0.0, 0.5],
                [0.0, 0.5, 0.5, 1.0],
                [0.5, 1.0, 0.5, 1.0],
            ]),
            worst(&[[0.0, 0.5, 0.0, 1.0], [0.5, 1.0, 0.0, 1.0]]),
            worst(&[[0.0, 1.0, 0.0, 0.5], [0.0, 1.0, 0.5, 1.0]]),
        ]
    }

    /// [`patch_bound`] as first written, on the bounds by restriction.
    fn patch_bound_by_restriction(
        f: &ErrorForms,
        d: f64,
        tol: f64,
        mid: (f64, f64),
    ) -> (f64, [Option<f64>; 2]) {
        let mut bound = f.bound(d);
        let mut splits = [None, None];
        if bound > tol {
            let [quarters, by_u, by_v] = split_bounds_by_restriction(f, d);
            bound = bound.min(quarters);
            if bound > tol {
                if by_u <= by_v {
                    splits[0] = Some(mid.0);
                } else {
                    splits[1] = Some(mid.1);
                }
                if !by_u.is_finite() && !by_v.is_finite() {
                    splits = [Some(mid.0), Some(mid.1)];
                }
            }
        }
        (bound, splits)
    }

    /// The bits of a patch's bound and splits, so NaN and the sign of zero compare too.
    fn bits((bound, splits): (f64, [Option<f64>; 2])) -> (u64, [Option<u64>; 2]) {
        (bound.to_bits(), splits.map(|s| s.map(f64::to_bits)))
    }

    /// The distance of the net `g` from the offset of `s` by `d`, at the base's own
    /// parameters, as [`offset_net_bound`] first proved it: on each patch the smaller of the
    /// patch's bound and its quarters' by restriction. On every patch on the way, the patch's
    /// [`patch_bound`] at `tol` (and at 0, so every patch splits) is checked against the one
    /// by restriction, bit for bit.
    fn net_bound_by_restriction(s: &Nurb, g: &Nurb, d: f64, tol: f64) -> f64 {
        let b = Binomials::new();
        let (ub, vb, ps) = patches(s).unwrap();
        let (gub, _) = breakpoints(g.u_knots(), DEGREE).unwrap();
        let (gvb, _) = breakpoints(g.v_knots(), DEGREE).unwrap();
        let mut worst: f64 = 0.0;
        for (iu, row) in offset_patches(g).unwrap().iter().enumerate() {
            for (iv, gpatch) in row.iter().enumerate() {
                let range = [gub[iu], gub[iu + 1], gvb[iv], gvb[iv + 1]];
                let mid = (0.5 * (range[0] + range[1]), 0.5 * (range[2] + range[3]));
                let spatch = &ps[span_of(&ub, mid.0)][span_of(&vb, mid.1)];
                let forms = error_forms_for_patch(spatch, range, gpatch, d, &b).unwrap();
                for at in [tol, 0.0] {
                    assert_eq!(
                        bits(patch_bound(spatch, range, gpatch, d, at, &b, mid).unwrap()),
                        bits(patch_bound_by_restriction(&forms, d, at, mid)),
                        "patch ({iu}, {iv}) at {at}"
                    );
                }
                let [quarters, _, _] = split_bounds_by_restriction(&forms, d);
                worst = worst.max(forms.bound(d).min(quarters));
            }
        }
        worst
    }

    /// #24991: a patch's quarters and halves are split from the patch once (at 1/2 in u, each
    /// half then at 1/2 in v), not restricted from it one by one, and bound bit for bit as the
    /// restricted ones did: the proved distance of a net from its offset (`offset_net_bound`,
    /// which a moved body's record proves again for each offset face) and each patch's bound
    /// and splits while the offset is built. Checked on the offsets of the parabola (one span
    /// and two), the rational quarter cylinder inset and outset, and 32 spans of the 0.28 round
    /// on a spline outline that the issue's 0.24 shell insets.
    #[test]
    fn split_quarters_and_halves_bound_as_the_restricted_pieces() {
        let k = Kernel::default();
        let identity = [(0.0, 1.0), (0.0, 1.0)];
        for (name, s, d, tol) in [
            ("parabola", parabola(false), 2.0, 1e-7),
            ("parabola, two spans", parabola(true), -3.0, 1e-7),
            ("quarter cylinder, inset", quarter_cylinder(), -5.0, 1e-7),
            ("quarter cylinder, outset", quarter_cylinder(), 5.0, 1e-7),
            (
                "#18557 round, inset 0.24",
                spline_round_spans(),
                -0.24,
                1e-6,
            ),
        ] {
            let g = certified_offset(&k, &s, d, tol).unwrap().surface;
            let reference = net_bound_by_restriction(&s, &g, d, tol);
            let proved = offset_net_bound(&k, &s, &g, identity, d).unwrap();
            assert!(
                reference.is_finite() && reference > 0.0,
                "{name}: {reference}"
            );
            assert_eq!(
                proved.to_bits(),
                reference.to_bits(),
                "{name}: {proved} vs {reference}"
            );
        }
    }

    /// A certificate is a maximum of per-patch minima. Once a patch establishes
    /// 4, the following whole-patch bounds of 3 cannot affect it, whatever their
    /// quarter bounds. Count subdivisions rather than measuring wall-clock time.
    #[test]
    fn offset_certificate_skips_quarters_below_the_running_maximum() {
        let mut worst = 0.0;
        let mut reference: f64 = 0.0;
        let mut subdivisions = 0;
        for (whole, quarter) in [(8.0_f64, 4.0), (3.0, 2.0), (3.0, 1.0), (9.0, 5.0)] {
            reference = reference.max(whole.min(quarter));
            worst = include_patch_bound(worst, whole, || {
                subdivisions += 1;
                quarter
            });
            assert_eq!(worst.to_bits(), reference.to_bits());
        }
        assert_eq!(subdivisions, 2); // Four before pruning.
                                     // Non-finite bounds must retain f64::min/max's original behaviour.
        for whole in [f64::NAN, f64::INFINITY, 0.0] {
            for quarter in [f64::NAN, f64::INFINITY, 0.0, 2.0] {
                let reference = 1.0_f64.max(whole.min(quarter));
                assert_eq!(
                    include_patch_bound(1.0, whole, || quarter).to_bits(),
                    reference.to_bits()
                );
            }
        }
    }

    /// The quarter cylinder (radius 10) inset close to its radius, `det(I - d W) =
    /// 1 - |d| / 10`, is certified regular: the tangent bound closes on the thin margin where
    /// the coefficients' ranges ran out of the budget. Moved 10^4 from the origin the forms
    /// are built in the patch's own frame, so the same insets certify and the inset by the
    /// radius (`Q = 0` everywhere) still does not; past the radius it folds.
    #[test]
    fn a_cylinder_inset_close_to_its_radius_is_certified() {
        let k = Kernel::default();
        for (s, far) in [
            (quarter_cylinder(), false),
            (quarter_cylinder_at(1e4, -1e4), true),
        ] {
            for d in [-9.9, -9.99] {
                assert_eq!(
                    certify_regular(&k, &s, d, None).unwrap(),
                    Regularity::Regular,
                    "{d} {far}"
                );
            }
            assert_eq!(
                certify_regular(&k, &s, -10.0, None).unwrap(),
                Regularity::NotCertified,
                "{far}"
            );
            let Regularity::Folds { largest, .. } = certify_regular(&k, &s, -10.5, None).unwrap()
            else {
                panic!("an inset past the radius folds ({far})");
            };
            assert!((largest - 10.0).abs() < 1e-9, "{largest} {far}");
        }
    }

    /// #2487's G2 round patch (the quarter cylinder raised to septic across, cubic along)
    /// inset close to its radius: the tangent bound's product `q1 (x2 + c^2)` is of degree
    /// 100 across, within the Bernstein forms' cap, and certifies it.
    #[test]
    fn a_septic_rational_patch_inset_close_to_its_radius_is_certified() {
        let s = elevated_quarter_cylinder(7, 3);
        let k = Kernel::default();
        assert_eq!(
            certify_regular(&k, &s, -9.9, None).unwrap(),
            Regularity::Regular
        );
    }

    /// The tangent bound on patches written out as forms. Figure 2's patch (`q0` from 1 to
    /// 1.3, `X q1` from 0.86 to 1.12, `q1 = 1`): the ranges overlap, the tangent certifies
    /// it; with `q1` written at the forms' cap the product would pass [`MAX_DEGREE`], so it
    /// is not formed and the patch is left to subdivision, not an error. Where `q1 < 0` the
    /// tangent is an upper bound of `Q` and is not used: here `Q = -0.5 + X` is -0.4 at
    /// `u = 0`, where the tangent line would give `R > 0` on the whole patch.
    #[test]
    fn the_tangent_bound_certifies_only_where_it_bounds_from_below() {
        let b = Binomials::new();
        let along_u =
            |c0: f64, c1: f64| Bounded::exact(Bernstein2::new(1, 0, vec![c0, c1]).unwrap());
        let one = |du: usize| Bounded::exact(Bernstein2::new(du, 0, vec![1.0; du + 1]).unwrap());
        let figure = |q1: Bounded| RegularityForms {
            q0: along_u(1.0, 1.3),
            q1,
            x2: along_u(0.86 * 0.86, 1.12 * 1.12),
            pole_factored: false,
        };
        assert!(figure(one(0)).tangent_certified(&b).unwrap());
        assert!(figure(one(0)).certified(&b).unwrap());
        assert!(!figure(one(MAX_DEGREE)).certified(&b).unwrap());
        let saddle = RegularityForms {
            q0: along_u(-0.5, -0.5),
            q1: along_u(-1.0, -1.0),
            x2: along_u(0.01, 4.0),
            pole_factored: false,
        };
        assert!(!saddle.certified(&b).unwrap());
    }

    /// The shell searches a face's least radius on the displaced side once
    /// ([`least_wall`]) and both of its checks use it: given that radius,
    /// [`certify_regular_knowing`] answers what [`certify_regular`] answers by searching, and
    /// [`singular_at`] what [`proved_singular`] does, bit for bit.
    #[test]
    fn the_least_radius_found_once_serves_both_checks() {
        let s = elevated_quarter_cylinder(7, 3);
        let k = Kernel::default();
        let res = 1e-6;
        // the distances `a_septic_rational_patch_is_certified_as_its_cylinder` certifies
        for d in [-10.5, -9.0, 2.0] {
            let least = least_wall(&s, d, None).unwrap();
            let searched = certify_regular(&k, &s, d, None).unwrap();
            assert_eq!(
                certify_regular_knowing(&k, &s, d, None, least).unwrap(),
                searched,
                "{d}"
            );
            if let Regularity::Folds { largest, .. } = searched {
                assert_eq!(least.map(f64::to_bits), Some(largest.to_bits()), "{d}");
            }
        }
        // the collapse test at, short of and past the radius, and outwards
        for d in [-10.5, -10.0, -9.0, 2.0] {
            let least = least_wall(&s, d, None).unwrap();
            assert_eq!(
                least.and_then(|r| singular_at(r, d, res)),
                proved_singular(&s, d, None, res).unwrap(),
                "{d}"
            );
        }
        assert_eq!(least_wall(&s, 0.0, None).unwrap(), None);
        assert!(least_wall(&s, f64::NAN, None).is_err());
    }

    /// A cylinder of radius 10 offset towards its axis: by 10 the offset collapses onto
    /// the axis (refused, the radius named), short of 10 by more than the resolution it
    /// does not, past 10 by more it folds; offset away from the axis, never. A distance
    /// that is not finite is refused as input.
    #[test]
    fn a_round_offset_by_its_radius_is_proved_to_collapse() {
        let s = quarter_cylinder();
        let res = 1e-6;
        let at = proved_singular(&s, -10.0, None, res).unwrap().unwrap();
        assert!(at.collapses, "{at:?}");
        assert!((at.radius - 10.0).abs() < 1e-12, "{at:?}");
        // within the resolution either side of the radius: still a collapse
        for d in [-10.0 + 0.5e-6, -10.0 - 0.5e-6] {
            assert!(
                proved_singular(&s, d, None, res)
                    .unwrap()
                    .unwrap()
                    .collapses
            );
        }
        assert_eq!(proved_singular(&s, -9.99, None, res).unwrap(), None);
        let folds = proved_singular(&s, -10.5, None, res).unwrap().unwrap();
        assert!(
            !folds.collapses && (folds.radius - 10.0).abs() < 1e-12,
            "{folds:?}"
        );
        for d in [10.0, 25.0, 0.0] {
            assert_eq!(proved_singular(&s, d, None, res).unwrap(), None, "{d}");
        }
        assert!(proved_singular(&s, f64::NAN, None, res).is_err());
        assert!(proved_singular(&s, -10.0, None, -1.0).is_err());
    }

    /// A smooth order-1 polar cap (rational biquadratic with `v = 0` collapsed to an apex `P`
    /// whose leaving tangents lie in one base plane) is certified regular for offsets within the
    /// corner radius (`|d| < r`), folds past `-r`, and yields
    /// a certified bicubic offset both on its own and after a `Ruled` extension across the
    /// pole side (which creates a multiplicity-2 C1 joint touching the pole).
    #[test]
    fn smooth_order1_pole_patch_is_certified_and_offset() {
        use crate::surface::extend::Continuity;

        let c = core::f64::consts::FRAC_1_SQRT_2;
        let pt = |x: f64, y: f64, z: f64, w: f64| CPoint::new(x * w, y * w, z * w, w);
        let net = vec![
            vec![
                pt(5.0, 5.0, 0.0, 1.0),
                pt(0.0, 2.0, 0.0, c),
                pt(0.0, 2.0, 5.0, 1.0),
            ],
            vec![
                pt(5.0, 5.0, 0.0, c),
                pt(0.0, 0.0, 0.0, c * c),
                pt(0.0, 0.0, 5.0, c),
            ],
            vec![
                pt(5.0, 5.0, 0.0, 1.0),
                pt(2.0, 0.0, 0.0, c),
                pt(2.0, 0.0, 5.0, 1.0),
            ],
        ];
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let s = Nurb::new(net.clone(), 2, 2, knots.clone(), knots.clone()).unwrap();
        let k = Kernel::default();

        // Certified regular on both sides within the patch's minimum curvature radius
        // (~1.3406 on the r = 2, R = 5 corner), and folds past it.
        for d in [-1.3, -1.0, -0.5, 0.5, 1.0, 5.0] {
            assert_eq!(
                certify_regular(&k, &s, d, None).unwrap(),
                Regularity::Regular,
                "d={d}"
            );
        }
        let Regularity::Folds { largest, .. } = certify_regular(&k, &s, -1.5, None).unwrap() else {
            panic!("offset past minimum curvature radius must fold");
        };
        assert!(largest > 1.3 && largest < 1.4, "largest={largest}");

        // Certified offset converges to tight tolerance on both sides and keeps the pole
        // boundary collapsed bit-identically to `P + d * n_apex`.
        for d in [-0.5, 0.5] {
            let off = certified_offset(&k, &s, d, 1e-4).unwrap();
            assert!(off.bound <= 1e-4, "d={d} bound={}", off.bound);
            // `offset_bound` checks the un-quartered patch hulls, which are slightly looser
            // than the quartered bound `certified_offset` certifies.
            let check = offset_bound(&k, &s, &off.surface, d).unwrap();
            assert!(check.is_finite() && check < 1e-3, "d={d} check={check}");
            let p0 = off.surface.cpt(0, 0).unwrap();
            for i in 1..=off.surface.n() {
                let pi = off.surface.cpt(i, 0).unwrap();
                assert_eq!((pi.x, pi.y, pi.z), (p0.x, p0.y, p0.z), "d={d} i={i}");
            }
        }

        // Rigid 3D rotation + translation far from the origin keeps certification intact.
        let a = Vec3::new(1.0, 2.0, 3.0);
        let a_len = a.length();
        let ax = a * (1.0 / a_len);
        let (ct, st) = (det::cos(0.9), det::sin(0.9));
        let shift = Vec3::new(120.0, -85.0, 40.0);
        let rot_pt = |p: CPoint| {
            let v = Vec3::new(p.x / p.w, p.y / p.w, p.z / p.w);
            let r = v * ct + ax.cross(v) * st + ax * (ax.dot(v) * (1.0 - ct)) + shift;
            CPoint::new(r.x * p.w, r.y * p.w, r.z * p.w, p.w)
        };
        let rot_net: Vec<Vec<CPoint>> = net
            .iter()
            .map(|row| row.iter().map(|&p| rot_pt(p)).collect())
            .collect();
        let s_rot = Nurb::new(rot_net, 2, 2, knots.clone(), knots.clone()).unwrap();
        assert_eq!(
            certify_regular(&k, &s_rot, -1.0, None).unwrap(),
            Regularity::Regular
        );
        assert_eq!(
            certify_regular(&k, &s_rot, 1.0, None).unwrap(),
            Regularity::Regular
        );

        // Ruled extensions across u = 1 (including a very narrow 1e-4 span, like a shell
        // trim-overshoot extension) create a multiplicity-2 C1 joint touching the pole:
        // `joint_meets` certifies tangent continuity and the offset keeps a bit-exact pole.
        for ext_len in [1.0, 1e-4] {
            let ext_nurb = extended_net(&s, Continuity::Ruled, ext_len);
            let off_ext = certified_offset(&k, &ext_nurb, -0.5, 1e-3).unwrap();
            assert!(
                off_ext.bound <= 1e-3,
                "ext={ext_len} bound={}",
                off_ext.bound
            );
            let p0 = off_ext.surface.cpt(0, 0).unwrap();
            for i in 1..=off_ext.surface.n() {
                let pi = off_ext.surface.cpt(i, 0).unwrap();
                assert_eq!(
                    (pi.x, pi.y, pi.z),
                    (p0.x, p0.y, p0.z),
                    "ext={ext_len} i={i}"
                );
            }
        }
    }

    /// The bilinear net with rows `[a, p]` and `[b, q]` (u from the first row to the second,
    /// v from `a` to `p` and from `b` to `q`): its side `v = 1` runs from `p` to `q`.
    fn bilinear(a: [f64; 3], p: [f64; 3], b: [f64; 3], q: [f64; 3]) -> Nurb {
        let c = |x: [f64; 3]| CPoint::new(x[0], x[1], x[2], NOW);
        let knots = vec![0.0, 0.0, 1.0, 1.0];
        Nurb::new(
            vec![vec![c(a), c(p)], vec![c(b), c(q)]],
            1,
            1,
            knots.clone(),
            knots,
        )
        .unwrap()
    }

    /// A side that is short is still a side: the stored surface turns through a right angle
    /// over it, and its offset is not the offset of the net with the side made one point.
    ///
    /// Two nets, each a triangle in the plane `z = 0` but for one corner stored twice, `h`
    /// apart in `z`, where `z` is 0: at `x = 2^40` with `h = 2^-10` (four units in the last
    /// place of `x`), and at the origin with a side of 100 and `h = 2^-45`. On the stored net,
    /// at the first row's end of the side, `S_u = (0, 0, h)` and `S_v` runs along `-y`, so the
    /// normal `S_u x S_v` is exactly `+x`, square to the plane's `z`: the offset by `d` there
    /// is `d` along `x`, where the plane's is `d` along `z`, `sqrt(2) d` away. The stored
    /// surface also folds there at `d = 1` (below). So the side is no pole and the offset is
    /// not certified regular, however far inside the rounding of the net's largest coordinate
    /// `h` is (`gamma(32)` of twice it is 7.8e-3 for the first net and 7.1e-13 for the
    /// second): read as a pole (solidcraft#24714, a wider allowance tried and withdrawn), the
    /// certified offset of both came out at `(.., .., -1)` there with bounds of 6.1e-4 and
    /// 3.9e-14.
    #[test]
    fn a_side_inside_the_rounding_of_the_nets_size_is_still_a_side() {
        let x = 1_099_511_627_776.0_f64; // 2^40
        let far = (
            bilinear(
                [x, 1.0, 0.0],
                [x, 0.0, 0.0],
                [x + 1.0, 1.0, 0.0],
                [x, 0.0, 1.0 / 1024.0],
            ),
            1.0 / 1024.0,
            1.0,
        );
        let h = 1.0 / 35_184_372_088_832.0_f64; // 2^-45
        let near = (
            bilinear(
                [0.0, 100.0, 0.0],
                [0.0; 3],
                [100.0, 100.0, 0.0],
                [0.0, 0.0, h],
            ),
            h,
            100.0,
        );
        let k = Kernel::default();
        for (s, h, side) in [far, near] {
            // the stored net at (u, v) = (0, 1): S_u = q - p, S_v = p - a
            let at = |i: usize, j: usize| {
                let c = s.cpt(i, j).unwrap();
                Vec3::new(c.x, c.y, c.z)
            };
            let (su, sv) = (at(1, 1) - at(0, 1), at(0, 1) - at(0, 0));
            assert_eq!((su.x, su.y, su.z), (0.0, 0.0, h));
            assert_eq!((sv.x, sv.y, sv.z), (0.0, -side, 0.0));
            let n = su.cross(sv);
            assert_eq!((n.x, n.y, n.z), (h * side, 0.0, 0.0));
            // a bilinear net has `S_uu = S_vv = 0`, so there `K = -(S_uv . n)^2 / |S_u x S_v|^2`
            // with `n` the unit normal, and `H = 0` as `S_u . S_v = 0`: the principal
            // curvatures are `+-sqrt(-K)`, and `det(I - d W) = 1 + d^2 K` is negative for
            // `d = 1`: the stored surface's offset by 1 folds at the side
            let suv = at(0, 0) - at(0, 1) - at(1, 0) + at(1, 1);
            assert_eq!(su.dot(sv), 0.0);
            let gauss = -(suv.x * suv.x) / (n.x * n.x);
            assert!(1.0 + gauss < -1.0e6, "h={h}: 1 + K = {}", 1.0 + gauss);

            let (_, _, ps) = patches(&s).unwrap();
            for patch in ps.iter().flatten() {
                assert_eq!(detect_pole(patch), None, "h={h}");
            }
            for d in [-1.0, 1.0] {
                assert_ne!(
                    certify_regular(&k, &s, d, None).unwrap(),
                    Regularity::Regular,
                    "h={h} d={d}"
                );
            }
        }
    }

    /// The same for a net the pole proof applies to (quadratic towards the collapsed side): a
    /// flat triangle with corners `(-90, -80, 140)`, `(90, -80, 140)` and `(0, -30, 0)`, the
    /// last stored twice, `e = 2.8e-14` (one unit in the last place of 140) apart in each
    /// coordinate, as two rows computed apart leave it. The stored side runs along
    /// `(1, -1, 1)`, which has a part along the triangle's normal `(0, 25200, 9000)`
    /// (`cos = (-25200 + 9000) / (sqrt(3) * 26758.9..) = -0.3495`), and the stored normal is
    /// square to the side, so it is at least `asin 0.3495 = 20.4` degrees from the triangle's:
    /// the stored surface's `S + d n` is at least `2 d sin 10.2 deg = 0.35 d` from the
    /// plane's offset there. The side is no pole, and the offset is not certified regular
    /// (it was `Regular` with the wider allowance, at d = -12, 12, -1, 1).
    #[test]
    fn a_flat_triangle_whose_corner_is_stored_twice_is_not_certified_as_its_plane() {
        let big = 140.0_f64;
        let e = big.next_up() - big;
        assert!(e > 2.8e-14 && e < 2.9e-14, "{e}");
        let net = vec![
            vec![
                CPoint::new(-90.0, -80.0, 140.0, NOW),
                CPoint::new(90.0, -80.0, 140.0, NOW),
            ],
            vec![
                CPoint::new(-45.0, -55.0, 70.0, NOW),
                CPoint::new(45.0, -55.0, 70.0, NOW),
            ],
            vec![
                CPoint::new(0.0, -30.0, 0.0, NOW),
                CPoint::new(e, -30.0 - e, e, NOW),
            ],
        ];
        let s = Nurb::new(
            net,
            2,
            1,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
        )
        .unwrap();
        let at = |i: usize, j: usize| {
            let c = s.cpt(i, j).unwrap();
            Vec3::new(c.x, c.y, c.z)
        };
        // the stored net at (u, v) = (1, 0): S_u = 2 (P20 - P10), S_v = P21 - P20
        let (su, sv) = ((at(2, 0) - at(1, 0)) * 2.0, at(2, 1) - at(2, 0));
        let stored = su.cross(sv);
        let plane = (at(0, 1) - at(0, 0)).cross(at(2, 0) - at(0, 0));
        let cos = stored.dot(plane).abs() / (stored.length() * plane.length());
        assert!(
            cos < 0.94,
            "the stored normal is {cos} (cosine) from the plane's"
        );
        let (_, _, ps) = patches(&s).unwrap();
        for patch in ps.iter().flatten() {
            assert_eq!(detect_pole(patch), None);
        }
        let k = Kernel::default();
        for d in [-12.0, 12.0, -1.0, 1.0] {
            assert_ne!(
                certify_regular(&k, &s, d, None).unwrap(),
                Regularity::Regular,
                "d={d}"
            );
        }
    }

    /// A sharp conical apex (whose leaving tangents span a 45-degree cone rather than a single
    /// tangent plane) must NOT be falsely certified regular by pole factoring: inward toward
    /// the axis it folds (unbounded curvature at the apex), and outward it stays uncertified.
    #[test]
    fn sharp_cone_pole_is_not_falsely_certified() {
        let c = core::f64::consts::FRAC_1_SQRT_2;
        let pt = |x: f64, y: f64, z: f64, w: f64| CPoint::new(x * w, y * w, z * w, w);
        let net = vec![
            vec![pt(0.0, 0.0, 0.0, 1.0), pt(2.0, 0.0, 2.0, 1.0)],
            vec![pt(0.0, 0.0, 0.0, c), pt(2.0, 2.0, 2.0, c)],
            vec![pt(0.0, 0.0, 0.0, 1.0), pt(0.0, 2.0, 2.0, 1.0)],
        ];
        let ku = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let kv = vec![0.0, 0.0, 1.0, 1.0];
        let cone = Nurb::new(net, 2, 1, ku, kv).unwrap();
        let k = Kernel::default();
        assert_eq!(
            certify_regular(&k, &cone, 0.5, None).unwrap(),
            Regularity::NotCertified
        );
        assert!(matches!(
            certify_regular(&k, &cone, -0.5, None).unwrap(),
            Regularity::Folds { largest, .. } if largest < 1e-6
        ));
    }

    /// A closed full-turn cylinder net (`u` periodic, degree 2 rational) has continuous
    /// normals across its seam, while a square tube has a 90° crease at its seam:
    /// `seam_normals_within` certifies the cylinder and refuses the creased tube.
    #[test]
    fn seam_normals_within_accepts_smooth_cylinder_and_refuses_creased_tube() {
        let c = core::f64::consts::FRAC_1_SQRT_2;
        let circle = [
            (1.0, 0.0, 1.0),
            (1.0, 1.0, c),
            (0.0, 1.0, 1.0),
            (-1.0, 1.0, c),
            (-1.0, 0.0, 1.0),
            (-1.0, -1.0, c),
            (0.0, -1.0, 1.0),
            (1.0, -1.0, c),
            (1.0, 0.0, 1.0),
        ];
        let pt = |x: f64, y: f64, z: f64, w: f64| CPoint::new(x * w, y * w, z * w, w);
        let cyl_net: Vec<Vec<CPoint>> = circle
            .iter()
            .map(|&(x, y, w)| vec![pt(x, y, 0.0, w), pt(x, y, 2.0, w)])
            .collect();
        let ku = vec![
            0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
        ];
        let kv = vec![0.0, 0.0, 1.0, 1.0];
        let cyl = Nurb::new(cyl_net, 2, 1, ku, kv).unwrap();
        assert!(seam_normals_within(&cyl, true, 3.0, 1e-5).unwrap());
        assert!(seam_normals_within(&cyl, true, -0.5, 1e-5).unwrap());

        let sq = [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0), (1.0, 0.0)];
        let sq_net: Vec<Vec<CPoint>> = sq
            .iter()
            .map(|&(x, y)| vec![CPoint::new(x, y, 0.0, NOW), CPoint::new(x, y, 2.0, NOW)])
            .collect();
        let sq_nurb = Nurb::new(
            sq_net,
            1,
            1,
            vec![0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
        )
        .unwrap();
        assert!(!seam_normals_within(&sq_nurb, true, 0.25, 1e-4).unwrap());
        assert!(seam_normals_within(&sq_nurb, true, 0.0, 1e-4).unwrap());
    }

    /// `boundary_lies_on_quadric` certifies a revolved boundary curve on its coaxial cylinder
    /// both bare (`d = 0`) and offset along its tangent normal (`d = +3`), and refuses a
    /// cylinder of another radius or a tilted cone whose normal does not match the offset.
    #[test]
    fn boundary_lies_on_quadric_certifies_tangent_offset_and_refuses_mismatched() {
        use crate::surface::implicit::Implicit;
        use crate::surface::side::BoxSide;
        let c = core::f64::consts::FRAC_1_SQRT_2;
        let circle = [
            (1.0, 0.0, 1.0),
            (1.0, 1.0, c),
            (0.0, 1.0, 1.0),
            (-1.0, 1.0, c),
            (-1.0, 0.0, 1.0),
            (-1.0, -1.0, c),
            (0.0, -1.0, 1.0),
            (1.0, -1.0, c),
            (1.0, 0.0, 1.0),
        ];
        // Cubic Bezier profile tangent to r = 25 at z = 20 and r = 15 at z = 60.
        let gen = [(25.0, 20.0), (25.0, 31.0), (15.0, 45.0), (15.0, 60.0)];
        let net: Vec<Vec<CPoint>> = circle
            .iter()
            .map(|&(cx, cy, w)| {
                gen.iter()
                    .map(|&(r, z)| CPoint::new(cx * r * w, cy * r * w, z * w, w))
                    .collect()
            })
            .collect();
        let ku = vec![
            0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
        ];
        let kv = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        let s = Nurb::new(net, 2, 3, ku.clone(), kv).unwrap();
        let cyl = |radius: f64| Implicit::Cone {
            origin: Vec3::ZERO,
            axis: Vec3::Z,
            radius,
            tan_angle: 0.0,
        };
        assert!(boundary_lies_on_quadric(&s, BoxSide::VMin, 0.0, &cyl(25.0), 1e-5).unwrap());
        assert!(boundary_lies_on_quadric(&s, BoxSide::VMax, 0.0, &cyl(15.0), 1e-5).unwrap());
        assert!(!boundary_lies_on_quadric(&s, BoxSide::VMin, 0.0, &cyl(28.0), 1e-5).unwrap());

        assert!(boundary_lies_on_quadric(&s, BoxSide::VMin, 3.0, &cyl(28.0), 1e-5).unwrap());
        assert!(boundary_lies_on_quadric(&s, BoxSide::VMax, 3.0, &cyl(18.0), 1e-5).unwrap());
        assert!(boundary_lies_on_quadric(&s, BoxSide::VMin, -3.0, &cyl(22.0), 1e-5).unwrap());
        assert!(!boundary_lies_on_quadric(&s, BoxSide::VMin, 3.0, &cyl(25.0), 1e-5).unwrap());

        // A tilted cone (tan_angle != 0) is refused for nonzero offset because its normal
        // varies with distance off the base cone.
        let tilted_cone = Implicit::Cone {
            origin: Vec3::new(0.0, 0.0, 20.0),
            axis: Vec3::Z,
            radius: 25.0 + 3.0 * core::f64::consts::SQRT_2,
            tan_angle: 1.0,
        };
        assert!(!boundary_lies_on_quadric(&s, BoxSide::VMin, 3.0, &tilted_cone, 1e-5).unwrap());

        // A straight frustum meeting cyl(25) non-tangently at z = 20: bare curve lies on
        // cyl(25), but d = +3 against cyl(28) is refused because the normals do not align.
        let frustum_gen = [(25.0, 20.0), (15.0, 60.0)];
        let frustum_net: Vec<Vec<CPoint>> = circle
            .iter()
            .map(|&(cx, cy, w)| {
                frustum_gen
                    .iter()
                    .map(|&(r, z)| CPoint::new(cx * r * w, cy * r * w, z * w, w))
                    .collect()
            })
            .collect();
        let frustum = Nurb::new(frustum_net, 2, 1, ku, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        assert!(boundary_lies_on_quadric(&frustum, BoxSide::VMin, 0.0, &cyl(25.0), 1e-5).unwrap());
        assert!(!boundary_lies_on_quadric(&frustum, BoxSide::VMin, 3.0, &cyl(28.0), 1e-5).unwrap());
    }
