    use super::basis::{Side, basis_derivatives, binomial, local_basis, local_basis_array};
    use super::partials::{MAX_PARTIAL_ORDER, orders, tabulate, trig_derivative};
    use super::uv::{
        Starts, closed, closed_curve, collapsed, domain, project, project_with, unwrap,
    };
    use super::{MAX_EVAL_KNOTS, MAX_EVAL_POINTS, MAX_SPLINE_DEGREE, Vec3, basis_ders, span_of};
    use crate::{EvalCurve, EvalSurface};

    const KNOTS: [f64; 8] = [0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0];

    /// The basis through this crate: span, partition of unity, `N₂,₂ = (u−1)²/2` at 1.5, the
    /// hat, Pascal.
    #[test]
    fn the_basis_is_the_kernels() {
        assert_eq!(MAX_SPLINE_DEGREE, rigcad_brep_record::brep::MAX_SPLINE_DEGREE);
        let line = EvalCurve {
            degree: 1,
            knots: vec![0.0, 0.0, 1.0, 1.0],
            ctrl: vec![[0.0; 4]; 2],
        };
        assert!(line.knots.len() <= MAX_EVAL_KNOTS && line.ctrl.len() <= MAX_EVAL_POINTS);
        assert_eq!(span_of(&KNOTS, 2, 5, 1.5), 3);
        let d = basis_ders(&KNOTS, 3, 2, 1.5).unwrap();
        assert!((d[0][2] - 0.125).abs() < 1e-15 && (d[1][2] - 0.5).abs() < 1e-15);
        let (first, ders) = basis_derivatives(&KNOTS, 2, 5, 1.5, 1).unwrap();
        assert_eq!(first, 1);
        assert!((ders.iter().map(|d| d[0]).sum::<f64>() - 1.0).abs() < 1e-15);
        assert_eq!(
            local_basis(&[0.0, 1.0, 2.0], 0.5, Side::Right, 1),
            vec![0.5, 1.0]
        );
        assert_eq!(local_basis_array(&[0.0, 1.0], 1.0, Side::Left, 0)[0], 1.0);
        assert_eq!(binomial(5, 2), 10.0);
    }

    /// Partials and parameters through this crate, on the saddle `z = uv`.
    #[test]
    fn partials_and_parameters_are_the_kernels() {
        assert_eq!(orders().count(), 15);
        assert_eq!(MAX_PARTIAL_ORDER, 4);
        assert!(tabulate(|_, _| Some(Vec3::ZERO)).is_some());
        assert_eq!(trig_derivative(0.0, 1), (-0.0, 1.0));
        let ctrl = vec![
            [0.0, 0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0, 1.0],
            [0.0, 1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0, 1.0],
        ];
        let unit = || vec![0.0, 0.0, 1.0, 1.0];
        let s = EvalSurface::nurbs([1, 1], [unit(), unit()], [2, 2], ctrl.clone());
        let d = s.partials(0.25, 0.5).unwrap();
        assert!((d[1][1] - Vec3::new(0.0, 0.0, 1.0)).length() < 1e-15);
        let dom = domain(&s);
        assert_eq!(
            closed([1, 1], &[unit(), unit()], [2, 2], &ctrl),
            [false, false]
        );
        let p = Vec3::new(0.3, 0.7, 0.21);
        let [u, v] = project(&s, &dom, p, None, 1e-9).unwrap();
        assert!((u - 0.3).abs() < 1e-7 && (v - 0.7).abs() < 1e-7);
        assert!(project_with(&s, &dom, &Starts::default(), p, None, 1e-9).is_some());
        assert_eq!(unwrap(7.0, 0.0, None), 7.0);
        assert_eq!(collapsed([1.0, 1.0], &dom, 1e-6), [false, false]);
        let line = EvalCurve {
            degree: 1,
            knots: unit(),
            ctrl: vec![[0.0, 0.0, 0.0, 1.0], [2.0, 0.0, 0.0, 1.0]],
        };
        assert!(!closed_curve(&line));
    }
