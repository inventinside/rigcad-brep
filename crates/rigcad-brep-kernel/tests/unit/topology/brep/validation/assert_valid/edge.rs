    use super::*;
    use crate::boolean::api_brep::boolean_difference;
    use crate::primitive::api_primitives::{create_box, create_cylinder};

    /// The edges whose faces are tangent at both ends ([`edge_ends`], WR-668).
    fn tangent_edges(k: &Kernel, b: &Brep) -> (usize, usize) {
        let ids: Vec<EdgeId> = b.edges().ids().collect();
        let mut tangent = 0;
        for &e in &ids {
            let ends = edge_ends(k, b, e).unwrap();
            let [s, t] = &ends.faces_tangent;
            if *s.as_ref().unwrap() && *t.as_ref().unwrap() {
                tangent += 1;
            }
        }
        (tangent, ids.len())
    }

    /// WR-668's edge context: a box's faces meet at right angles at every edge end;
    /// a box minus a cylinder resting on its face x = 20 (WR-540's shape) keeps the
    /// tangency as an edge whose faces (the plane's and the cylinder's) are tangent
    /// at both ends.
    #[test]
    fn wr_668_edge_ends_read_the_faces_tangency() {
        let mut k = Kernel::default();
        let block = create_box(&mut k, Point3::new(20.0, 5.0, 5.0), 15.0, 15.0, 27.5).unwrap();
        assert_eq!(tangent_edges(&k, &block), (0, 12));
        let block = create_box(&mut k, Point3::new(20.0, 5.0, 5.0), 15.0, 15.0, 27.5).unwrap();
        let pin = create_cylinder(&mut k, Point3::new(25.0, 12.5, 22.5), 5.0, 25.0).unwrap();
        let cut = boolean_difference(&mut k, block, pin).unwrap();
        let (tangent, _) = tangent_edges(&k, &cut);
        assert!(tangent >= 1, "{tangent}");
    }

    /// The bodies of [`kept_binormals_are_the_evaluated_ones`]: a box, a cylinder, a box
    /// less a cylinder resting on its face (WR-540's tangent edges) and a vendored filleted
    /// boss, the same each call.
    fn binormal_bodies(k: &mut Kernel) -> Vec<Brep> {
        let corner = Point3::new(20.0, 5.0, 5.0);
        let mut out = vec![create_box(k, corner, 15.0, 15.0, 27.5).unwrap()];
        out.push(create_cylinder(k, Point3::new(0.0, 0.0, 0.0), 1.5, 4.0).unwrap());
        let cut = create_box(k, corner, 15.0, 15.0, 27.5).unwrap();
        let pin = create_cylinder(k, Point3::new(25.0, 12.5, 22.5), 5.0, 25.0).unwrap();
        out.push(boolean_difference(k, cut, pin).unwrap());
        out.push(filleted_boss(k));
        out
    }

    /// The vendored `tests/data/issue_2621_solidcraft_m10_filleted_boss.smb`: a boss with
    /// a filleted rim.
    fn filleted_boss(k: &mut Kernel) -> Brep {
        use crate::geom::attribute::AttributeStore;
        use crate::topology::api_files::read_brep_from_file;
        use crate::topology::brep::p10::TopologyEnv;
        use crate::topology::topology::NotifyRecords;
        let bytes = include_bytes!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../solidcore/tests/data/issue_2621_solidcraft_m10_filleted_boss.smb"
        ));
        let fresh = Brep::new();
        let mut store = AttributeStore::new();
        let mut records = NotifyRecords::new();
        let key_of = |e| fresh.owner_identity(e);
        let mut env = TopologyEnv {
            all_attributes: &[],
            attributes: &mut store,
            key_of: &key_of,
            records: &mut records,
            next_key: 1 << 50,
        };
        let mut b = read_brep_from_file(k, Some(bytes.to_vec()), false, false, &mut env).unwrap();
        b.refresh_cached_topology();
        b
    }

    /// The full check of [`binormal_bodies`] reports what it reported before the edge
    /// check kept its binormals: no failure line on any of them.
    #[test]
    fn binormal_bodies_check_as_before() {
        use crate::topology::brep::validation::{check_brep_full, CheckLevel, ValidityScope};
        let mut k = Kernel::default();
        for (i, mut b) in binormal_bodies(&mut k).into_iter().enumerate() {
            let check =
                check_brep_full(&mut k, &mut b, CheckLevel::Level2, ValidityScope::Body).unwrap();
            assert_eq!(check.lines(), Vec::<String>::new(), "body {i}");
        }
    }

    /// [`Binormals`] gives back, bit for bit, what `evaluate_binormal` returns on the same
    /// body never asked before; the second asking of every loop edge use is a kept value,
    /// and a write to the B-rep drops every kept value.
    #[test]
    fn kept_binormals_are_the_evaluated_ones() {
        let mut k = Kernel::default();
        let mut bodies = binormal_bodies(&mut k);
        let fresh = binormal_bodies(&mut k);
        let options = BinormalOptions::default();
        for (b, mut fresh) in bodies.iter_mut().zip(fresh) {
            let mut memo = Binormals::default();
            let mut uses = Vec::new();
            for eu in b.edgeuses().ids().collect::<Vec<_>>() {
                if !eu1::is_loop_edgeuse(b, eu).unwrap() {
                    continue;
                }
                let e = b.edgeuse(eu).unwrap().edge.unwrap();
                uses.push((eu, b.edge(e).unwrap().interval.evaluate(0.456)));
            }
            assert!(!uses.is_empty());
            for round in 0..2 {
                for &(eu, t) in &uses {
                    let got = memo.eval(&k, b, eu, t);
                    let want = evaluate_binormal(&k, &mut fresh, eu, t, true, &options);
                    assert_eq!(format!("{got:?}"), format!("{want:?}"), "round {round}");
                    let bits = |v: crate::math::Vec3| [v.x, v.y, v.z].map(f64::to_bits);
                    let (got, want) = (got.unwrap(), want.unwrap());
                    assert_eq!(bits(got.binormal), bits(want.binormal));
                    assert_eq!(bits(got.tangent), bits(want.tangent));
                    assert_eq!(bits(got.face_normal), bits(want.face_normal));
                    assert_eq!(bits(got.point), bits(want.point));
                }
            }
            // the first evaluation on a face can build its surface's cache (a write), so
            // only the second round is all kept values
            assert_eq!(memo.kept.len(), uses.len());
            let (eu, t) = uses[0];
            b.edgeuse_mut(eu).unwrap();
            memo.eval(&k, b, eu, t).unwrap();
            assert_eq!(memo.kept.len(), 1, "a write kept the old values");
        }
    }
