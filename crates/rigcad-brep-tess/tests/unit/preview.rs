    use super::*;
    use rigcad_brep_record::Vec3;

    fn mesh(triangles: usize, at: Vec3) -> Mesh {
        Mesh {
            positions: vec![Vec3::ZERO, Vec3::X, at],
            triangles: vec![[0, 1, 2]; triangles],
            ..Mesh::default()
        }
    }

    #[test]
    fn the_budget_is_taken_before_meshing_and_charged_after() {
        assert!(admit(6, 5).is_err());
        assert!(admit(6, 6).is_ok());
        let mut left = 10;
        assert!(charge(&mesh(11, Vec3::Y), &mut left).is_err());
        assert_eq!(left, 10);
        assert!(charge(&mesh(4, Vec3::new(0.0, f64::NAN, 0.0)), &mut left).is_err());
        assert_eq!(left, 10);
        assert!(charge(&mesh(4, Vec3::Y), &mut left).is_ok());
        assert_eq!(left, 6);
        assert_eq!(tolerance(100.0, 0), tolerance(100.0, 1));
        assert_eq!(
            tolerance(100.0, 9),
            MeshTolerance::display(100.0 * 0.01 / 8.0)
        );
        assert_eq!(tolerance(1e-3, 8).chord, 1e-3);
    }
