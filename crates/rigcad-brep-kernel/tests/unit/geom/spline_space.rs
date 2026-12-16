    use super::*;
    fn number(x: f64) -> [f64; 4] {
        [x, 2.0 * x, -x, 1.0]
    }

    #[test]
    fn confluent_cubic_fit_matches_independently_derived_hermite_controls() {
        // f(t)=2+3t-4t²+5t³; f(0)=2,f'(0)=3,f(1)=6,f'(1)=10.
        let conditions = vec![
            Cond { t: 1., der: 1 },
            Cond { t: 0., der: 0 },
            Cond { t: 1., der: 0 },
            Cond { t: 0., der: 1 },
        ];
        let operator = Interpolant::new(Space::polynomial(3, 0., 1.).unwrap(), conditions).unwrap();
        let controls = operator
            .fit(&[number(10.), number(2.), number(6.), number(3.)])
            .unwrap();
        for (actual, want) in controls.iter().zip([2., 3., 8. / 3., 6.]) {
            assert!((actual[0] - want).abs() < 1e-12);
        }
        for t in [0., 0.125, 0.5, 0.875, 1.] {
            let p = operator.space().eval(&controls, t, 0).unwrap();
            let expected = 2. + 3. * t - 4. * t * t + 5. * t * t * t;
            assert!((p[0] - expected).abs() < 1e-12);
            assert!((p[1] - 2. * expected).abs() < 1e-12);
            assert!((p[2] + expected).abs() < 1e-12);
        }
    }

    /// A bicubic polynomial lies in every tensor-product cubic space, so the complete
    /// interpolants of its values and end derivatives give it back, with its derivatives.
    #[test]
    fn tensor_fit_of_complete_interpolants_reproduces_a_bicubic() {
        let f = |u: f64, v: f64| 1.0 + 2.0 * u - v * v + 3.0 * u * u * u * v + u * v * v * v;
        let fu = |u: f64, v: f64| 2.0 + 9.0 * u * u * v + v * v * v;
        let fv = |u: f64, v: f64| -2.0 * v + 3.0 * u * u * u + 3.0 * u * v * v;
        let fuv = |u: f64, v: f64| 9.0 * u * u + 3.0 * v * v;
        let (ub, vb) = ([0.0, 0.25, 0.6, 1.0], [0.0, 0.5, 1.0]);
        let iu = Interpolant::complete(Space::with_breaks(3, &ub).unwrap(), &ub).unwrap();
        let iv = Interpolant::complete(Space::with_breaks(3, &vb).unwrap(), &vb).unwrap();
        let (cu, cv) = (iu.conds().to_vec(), iv.conds().to_vec());
        let net = tensor_fit(&iu, &iv, |k, l| {
            let (c, d) = (cu[k], cv[l]);
            match (c.der, d.der) {
                (0, 0) => f(c.t, d.t),
                (1, 0) => fu(c.t, d.t),
                (0, _) => fv(c.t, d.t),
                _ => fuv(c.t, d.t),
            }
        })
        .unwrap();
        for (u, v) in [(0.1, 0.9), (0.5, 0.3), (0.95, 0.05)] {
            let n0 = iu.space().basis(u, 0).unwrap();
            let n1 = iu.space().basis(u, 1).unwrap();
            let m0 = iv.space().basis(v, 0).unwrap();
            let m1 = iv.space().basis(v, 1).unwrap();
            assert!((contract(&net, &n0, &m0) - f(u, v)).abs() < 1e-12);
            assert!((contract(&net, &n1, &m0) - fu(u, v)).abs() < 1e-12);
            assert!((contract(&net, &n0, &m1) - fv(u, v)).abs() < 1e-12);
            assert!((contract(&net, &n1, &m1) - fuv(u, v)).abs() < 1e-12);
        }
    }

    #[test]
    fn ordered_lu_preserves_first_maximum_pivot_and_known_solution() {
        // A*[1,2,3]=[5,6,8]; the first-column maximum ties in rows1 and2.
        let factor = Lu::new(3, vec![0., 1., 1., 2., 2., 0., 2., 0., 2.]).unwrap();
        assert_eq!(factor.piv[0], 1);
        let result = factor.solve(&[[5.; 4], [6.; 4], [8.; 4]]).unwrap();
        assert_eq!(result, [[1.; 4], [2.; 4], [3.; 4]]);
        assert!(Lu::new(2, vec![1., 1., 1., 1.]).is_err());
        assert!(factor.solve(&[[1.; 4]]).is_err());
        assert!(factor.solve(&[[f64::NAN; 4]; 3]).is_err());
    }

    #[test]
    fn embedding_preserves_homogeneous_values_and_direct_difference_factors() {
        let from = Space::polynomial(1, 0., 1.).unwrap();
        let to = Space::with_breaks(3, &[0., 0.125, 0.5, 1.]).unwrap();
        let values = [[2., 3., 4., 1.], [5., -2., 8., 2.]];
        let embedded = embed(&from, &values, &to).unwrap();
        for t in [0., 0.01, 0.125, 0.5, 0.99, 1.] {
            let before = from.eval(&values, t, 0).unwrap();
            let after = to.eval(&embedded, t, 0).unwrap();
            for (a, b) in before.into_iter().zip(after) {
                assert!((a - b).abs() < 1e-12);
            }
        }
        assert!(embed(&to, &embedded, &from).is_err());
        let from = Space::polynomial(1, -1., 2.).unwrap();
        let tiny = 2.0 - f64::EPSILON;
        let target = Space::with_breaks(1, &[-1., tiny, 2.]).unwrap();
        let source = [[1., 0., 0., 1e12], [2., 0., 0., 1.]];
        let split = embed(&from, &source, &target).unwrap();
        let alpha = (tiny + 1.) / 3.;
        let beta = (2. - tiny) / 3.;
        let want = source[1][3] * alpha + source[0][3] * beta;
        assert_eq!(split[1][3], want);
        assert_ne!(
            split[1][3],
            source[1][3] * alpha + source[0][3] * (1. - alpha)
        );
    }

    #[test]
    fn hostile_space_and_interpolation_requests_are_bounded_refusals() {
        assert!(Space::polynomial(usize::MAX, 0., 1.).is_err());
        assert!(Space::with_breaks(usize::MAX, &[0., 1.]).is_err());
        assert!(Space::new(1, vec![0., 0., 0.5, 0.5, 1., 1.]).is_err());
        assert!(Space::new(1, vec![0., 0., f64::NAN, 1.]).is_err());
        let space = Space::polynomial(3, 0., 1.).unwrap();
        assert!(space.basis(f64::NAN, 0).is_err());
        assert!(space
            .basis(0.5, usize::MAX)
            .unwrap()
            .1
            .iter()
            .all(|&x| x == 0.));
        assert!(Interpolant::new(space.clone(), vec![Cond { t: 0.5, der: 0 }; 4]).is_err());
        assert!(Interpolant::lowest(
            vec![Cond { t: 0.5, der: 0 }; MAX_SPACE_DIMENSION + 1],
            0.,
            1.
        )
        .is_err());
        assert!(space.refined(&vec![0.5; MAX_SPACE_DIMENSION + 1]).is_err());
    }

    #[test]
    fn standard_nurbs_failures_keep_unsupported_limit_and_invalid_classification() {
        let unsupported = Space::polynomial(usize::MAX, 0., 1.).unwrap_err();
        assert_eq!(unsupported.nurbs_failure(), Some(&NurbsFailure::Degree));
        let limit = Space::with_breaks(1, &vec![0.; MAX_SPACE_DIMENSION + 1]).unwrap_err();
        assert_eq!(limit.nurbs_failure(), Some(&NurbsFailure::Storage));
        let invalid = Space::new(1, vec![0., 0., f64::NAN, 1.]).unwrap_err();
        assert_eq!(invalid.nurbs_failure(), Some(&NurbsFailure::Knots));
        let singular = Interpolant::new(
            Space::polynomial(1, 0., 1.).unwrap(),
            vec![Cond { t: 0.5, der: 0 }; 2],
        )
        .unwrap_err();
        assert_eq!(singular.nurbs_failure(), Some(&NurbsFailure::Singular));
        for error in [unsupported, limit, invalid, singular] {
            assert!(!error.is_defect());
        }
    }
    #[test]
    fn ordered_fill_band_and_dense_solve_the_analytic_tridiagonal_system() {
        use crate::geom::ordered_solve::{Band, Normal};
        // A has diagonal 4 and adjacent entries -1. x_i=i+1 gives
        // b=(2,4,...,14,25) for eight scalar coordinates.
        let rhs = vec![2., 4., 6., 8., 10., 12., 14., 25.];
        let mut left = Band::new(8, 1).unwrap();
        let mut right = Normal::new(8, 1).unwrap();
        let mut dense = Normal::new(8, 7).unwrap();
        for r in 0usize..8 {
            for s in 0usize..8 {
                let value = if r == s {
                    4.
                } else if r.abs_diff(s) == 1 {
                    -1.
                } else {
                    0.
                };
                left.add(r, s, value);
                right.add(r, s, value);
                dense.add(r, s, value);
            }
        }
        for actual in [
            left.solve(rhs.clone()).unwrap(),
            right.solve(rhs.clone()).unwrap(),
            dense.solve(rhs).unwrap(),
        ] {
            for (i, value) in actual.into_iter().enumerate() {
                assert!((value - (i + 1) as f64).abs() < 1e-12);
            }
        }
    }

    #[test]
    fn ordered_fill_schur_elimination_and_cross_patch_promotion_preserve_known_solution() {
        use crate::geom::ordered_solve::Normal;
        // The two interiors meet at shared coordinate 2. Optionally coupling
        // coordinates 1 and 3 promotes both into the dense Schur block.
        for cross in [false, true] {
            let mut matrix =
                Normal::blocks(vec![Some(0), Some(0), None, Some(1), Some(1)]).unwrap();
            for r in 0usize..5 {
                for s in 0usize..5 {
                    let value = if r == s {
                        4.
                    } else if r.abs_diff(s) == 1 {
                        -1.
                    } else if cross && matches!((r, s), (1, 3) | (3, 1)) {
                        0.25
                    } else {
                        0.
                    };
                    matrix.add(r, s, value);
                }
            }
            let rhs = if cross {
                vec![6., -8.75, 1., 12., -7.]
            } else {
                vec![6., -9.5, 1., 12.5, -7.]
            };
            let actual = matrix.solve(rhs).unwrap();
            for (value, want) in actual.into_iter().zip([1., -2., 0.5, 3., -1.]) {
                assert!((value - want).abs() < 1e-12);
            }
        }
        let mut no_shared = Normal::blocks(vec![Some(0), Some(0)]).unwrap();
        no_shared.add(0, 0, 2.);
        no_shared.add(1, 1, 4.);
        for (value, want) in no_shared
            .solve(vec![6., -8.])
            .unwrap()
            .into_iter()
            .zip([3., -2.])
        {
            assert!((value - want).abs() < 1e-12);
        }
    }

    #[test]
    fn ordered_fill_refuses_hostile_dimensions_shapes_and_singular_systems_with_standard_errors() {
        use crate::error::nurbs::LinearSolveFailure as F;
        use crate::geom::ordered_solve::{Band, Normal, MAX_SHARED_UNKNOWNS};
        let check = |error: SolidError, reason: F| {
            assert_eq!(
                error.nurbs_failure(),
                Some(&NurbsFailure::LinearSolve(reason))
            );
            assert!(!error.is_defect());
        };
        check(Band::new(usize::MAX, 0).err().unwrap(), F::TooLarge);
        check(Band::new(1, usize::MAX).err().unwrap(), F::InvalidShape);
        check(
            Normal::blocks(vec![Some(usize::MAX)]).err().unwrap(),
            F::InvalidShape,
        );
        check(
            Band::new(1, 0).unwrap().solve(vec![0.]).unwrap_err(),
            F::FitSingular,
        );
        check(
            Normal::new(2, 1).unwrap().solve(vec![0., 0.]).unwrap_err(),
            F::PatchSingular,
        );
        let mut band = Band::new(1, 0).unwrap();
        band.add(0, 0, 1.);
        check(band.clone().solve(vec![]).unwrap_err(), F::InvalidShape);
        check(band.solve(vec![f64::NAN]).unwrap_err(), F::FitNonFinite);
        let mut dense = Normal::new(1, 1).unwrap();
        dense.add(0, 0, 1.);
        check(dense.solve(vec![f64::NAN]).unwrap_err(), F::PatchNonFinite);
        let mut blocks = Normal::blocks(vec![None]).unwrap();
        blocks.add(usize::MAX, 0, 1.);
        check(blocks.solve(vec![0.]).unwrap_err(), F::InvalidShape);
        let count = MAX_SHARED_UNKNOWNS + 1;
        check(
            Normal::blocks(vec![None; count])
                .unwrap()
                .solve(vec![0.; count])
                .unwrap_err(),
            F::SharedLimit { given: count },
        );
        let mut band = Band::new(1, 0).unwrap();
        band.add(0, 0, 4.);
        band.add(usize::MAX, usize::MAX, 1.);
        assert_eq!(band.solve(vec![4.]).unwrap(), vec![1.]);
    }

    fn close_to(a: f64, b: f64) -> bool {
        (a - b).abs() < 1e-10
    }

    /// End factors (#24168): each end slope is the factor times the end secant, the slope stays
    /// positive for every factor in `(0, 3]` (through four points the end intervals' change of
    /// speed, positive for factors below 5), factor 1 is [`Monotone::new`] itself, and a factor
    /// out of range or not a number is refused. Through two points both ends are ends: the
    /// slope is positive for any two factors in range but 3 and 3, where it is `3 (1 − 2t)²`
    /// secants, 0 at the midpoint ([`Monotone::with_end_factors`]).
    #[test]
    fn monotone_end_factors_scale_the_end_slopes_and_keep_it_increasing() {
        // uneven data: a steep middle makes the slope beside each end large against its secant
        let (x, y) = (vec![0.0, 0.1, 0.5, 1.0], vec![0.0, 0.02, 0.95, 1.0]);
        let (d0, d2) = (0.02 / 0.1, 0.05 / 0.5);
        for a in [0.1, 0.25, 0.5, 1.0, 2.0, 3.0] {
            for b in [0.1, 1.0, 3.0] {
                let m = Monotone::with_end_factors(x.clone(), y.clone(), [a, b]).unwrap();
                assert!(close_to(m.eval(0.0)[1], a * d0) && close_to(m.eval(1.0)[1], b * d2));
                for (xk, yk) in x.iter().zip(&y) {
                    assert!(close_to(m.eval(*xk)[0], *yk));
                }
                for k in 0..=2000 {
                    let d = m.eval(f64::from(k) / 2000.0)[1];
                    assert!(d > 0.0, "factors {a}, {b}: slope {d} at {k}");
                }
            }
            // two points: both ends are ends; positive but at the corner of the square
            let two = Monotone::with_end_factors(vec![0.0, 1.0], vec![0.0, 1.0], [a, 3.0]).unwrap();
            for k in 0..=200 {
                let t = f64::from(k) / 200.0;
                let d = two.eval(t)[1];
                if a < 3.0 || k != 100 {
                    assert!(d > 0.0, "{a}: slope {d} at {t}");
                } else {
                    assert!(d.abs() < 1e-12, "3 and 3: slope {d} at the midpoint");
                }
                if a == 3.0 {
                    let want = 3.0 * (1.0 - 2.0 * t) * (1.0 - 2.0 * t);
                    assert!((d - want).abs() < 1e-12, "3 and 3: {d} vs {want} at {t}");
                }
            }
        }
        let plain = Monotone::new(x.clone(), y.clone()).unwrap();
        assert_eq!(
            Monotone::with_end_factors(x.clone(), y.clone(), [1.0, 1.0]).unwrap(),
            plain
        );
        for bad in [0.0, -1.0, 3.0 + 1e-9, f64::NAN, f64::INFINITY] {
            assert!(Monotone::with_end_factors(x.clone(), y.clone(), [bad, 1.0]).is_err());
            assert!(Monotone::with_end_factors(x.clone(), y.clone(), [1.0, bad]).is_err());
        }
    }

    /// End factors through four points (#24168 review): the end intervals change speed, so
    /// beside each inner node next to an end the value, slope and second derivative are the
    /// strength-1 function's (`τ(1) = 1`, `τ'(1) = 1`, `τ''(1) = 0`), and the interval between
    /// the inner nodes is the strength-1 cubic itself. Read at `ε = 1e-9` inside the end
    /// interval, where `τ − s`, `τ' − 1` and `τ''` are of order `(ε/h)³`, `(ε/h)²` and `ε/h`
    /// (`h = 0.1` and `0.5`): the second derivatives agree within 1e-5 per unit², where scaling
    /// the end slope alone moves the one beside `x₁` by `2 (σ − 1) m₀ / h₀`, 8 at `σ = 3`.
    #[test]
    fn monotone_end_factors_keep_the_inner_nodes_as_smooth_as_strength_one() {
        let (x, y) = (vec![0.0, 0.1, 0.5, 1.0], vec![0.0, 0.02, 0.95, 1.0]);
        let one = Monotone::new(x.clone(), y.clone()).unwrap();
        let eps = 1e-9;
        for a in [0.1, 0.5, 2.0, 3.0] {
            for b in [0.1, 1.0, 3.0] {
                let m = Monotone::with_end_factors(x.clone(), y.clone(), [a, b]).unwrap();
                for t in [0.1 - eps, 0.5 + eps] {
                    let (f, g) = (m.eval(t), one.eval(t));
                    assert!(
                        (f[0] - g[0]).abs() < 1e-12
                            && (f[1] - g[1]).abs() < 1e-9
                            && (f[2] - g[2]).abs() < 1e-5,
                        "factors {a}, {b} at {t}: {f:?} vs {g:?}"
                    );
                }
                for k in 0..=100 {
                    let t = 0.1 + 0.4 * f64::from(k) / 100.0;
                    assert_eq!(m.eval(t), one.eval(t), "factors {a}, {b} at {t}");
                }
            }
        }
    }

    /// The end slopes of extreme data and factors (#24168 review). A finite secant of 2^1023
    /// (a rise of 2^508 over 2^-515) times 3 overflows: refused as numerical, through two
    /// points (the slope scaled) and through three (the change of speed), at either end; at
    /// factor 1 the same data still builds. A factor of 2^-55 is in range: through three
    /// points the end slope is that factor times the end secant, at either end, where
    /// `1 + (σ − 1) g` would round `σ − 1` to −1 and give 0.
    #[test]
    fn monotone_end_factors_refuse_an_overflow_and_keep_a_tiny_slope() {
        let numerical = |r: &Result<Monotone>| {
            r.as_ref()
                .is_err_and(|e| matches!(e.nurbs_failure(), Some(NurbsFailure::Numerical)))
        };
        let (w, rise) = (
            crate::math::det::powi(2.0, -515),
            crate::math::det::powi(2.0, 508),
        );
        // the steep secant at the first end, then at the last; through three points the other
        // interval is a unit wide, so the inner slope stays a number
        let cases = [
            (vec![0.0, w], vec![0.0, rise], [[3.0, 1.0], [1.0, 3.0]]),
            (
                vec![0.0, w, 1.0],
                vec![0.0, rise, 2.0 * rise],
                [[3.0, 1.0], [3.0, 3.0]],
            ),
            (
                vec![-1.0, 0.0, w],
                vec![0.0, rise, 2.0 * rise],
                [[1.0, 3.0], [3.0, 3.0]],
            ),
        ];
        for (x, y, scaled) in cases {
            assert!(Monotone::with_end_factors(x.clone(), y.clone(), [1.0, 1.0]).is_ok());
            for factors in scaled {
                let r = Monotone::with_end_factors(x.clone(), y.clone(), factors);
                assert!(numerical(&r), "{factors:?}: {r:?}");
            }
        }
        let tiny = crate::math::det::powi(2.0, -55);
        let (x, y) = (vec![0.0, 0.5, 1.0], vec![0.0, 0.5, 1.0]);
        let first = Monotone::with_end_factors(x.clone(), y.clone(), [tiny, 1.0]).unwrap();
        let last = Monotone::with_end_factors(x, y, [1.0, tiny]).unwrap();
        assert_eq!(first.eval(0.0)[1], tiny);
        assert_eq!(last.eval(1.0)[1], tiny);
    }

    #[test]
    fn monotone_cubic_is_monotone_and_straight_through_two_points() {
        let m = Monotone::new(vec![0.0, 0.3, 0.5, 1.0], vec![0.0, 0.05, 0.9, 1.0]).unwrap();
        let mut last = -1.0;
        for k in 0..=200 {
            let [y, d, _] = m.eval(f64::from(k) / 200.0);
            assert!(y >= last && d >= 0.0, "{k}");
            last = y;
        }
        assert!(close_to(m.eval(0.3)[0], 0.05) && close_to(m.eval(0.5)[0], 0.9));
        let line = Monotone::new(vec![0.0, 1.0], vec![2.0, 4.0]).unwrap();
        assert!(
            close_to(line.eval(0.25)[0], 2.5)
                && close_to(line.eval(0.7)[1], 2.0)
                && close_to(line.eval(0.7)[2], 0.0)
        );
        assert!(Monotone::new(vec![0.0, 0.0], vec![0.0, 1.0]).is_err());
        assert!(Monotone::new(vec![0.0, 1.0], vec![1.0, 0.0]).is_err());
        assert!(Monotone::new(vec![0.0, f64::NAN], vec![0.0, 1.0]).is_err());
        // A width below the smallest normal number: each point is finite and increases, but
        // the secant 1 / 1e-310 overflows. Refused, not a cubic whose value is NaN at its ends.
        let tiny = Monotone::new(vec![0.0, 1e-310], vec![0.0, 1.0]);
        assert!(
            tiny.as_ref()
                .is_err_and(|e| matches!(e.nurbs_failure(), Some(NurbsFailure::Numerical))),
            "{tiny:?}"
        );
    }
