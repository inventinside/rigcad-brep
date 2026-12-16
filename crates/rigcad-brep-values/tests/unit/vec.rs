    use super::*;

    #[test]
    fn operators_are_component_wise_and_serde_is_an_array() {
        let (a, b) = (Vec3::new(1., 2., 3.), Vec3::new(-4., 0.5, 8.));
        assert_eq!(a + b, Vec3::new(-3., 2.5, 11.));
        assert_eq!(a - b, Vec3::new(5., 1.5, -5.));
        assert_eq!(a * 2., Vec3::new(2., 4., 6.));
        assert_eq!(b / 2., Vec3::new(-2., 0.25, 4.));
        assert_eq!(-a, Vec3::new(-1., -2., -3.));
        let mut c = a;
        c += b;
        c -= a;
        assert_eq!(c, b);
        assert_eq!(serde_json::to_string(&a).unwrap(), "[1.0,2.0,3.0]");
        assert_eq!(
            serde_json::from_str::<Vec2>("[0.5,-1.0]").unwrap(),
            Vec2::new(0.5, -1.)
        );
        assert_eq!(Vec2::new(1., 2.).extend(3.), a);
        assert!(!Vec3::new(f64::NAN, 0., 0.).is_finite());
    }

    #[test]
    fn a_point_shows_as_parameters_write_it() {
        assert_eq!(
            Vec3::new(-1060.6601717798214, 1060.66, 0.0).to_string(),
            "[-1060.66, 1060.66, 0]"
        );
        assert_eq!(Vec3::new(-0.0001, 2.5, -0.0).to_string(), "[0, 2.5, 0]");
    }
