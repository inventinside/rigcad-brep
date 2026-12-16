    use super::*;

    fn sample(b: &brep::Brep, ei: usize, rules: &Rules, h: f64) -> Nodes {
        match sample_edge(b, ei, rules, h) {
            Ok(n) => n,
            Err(e) => panic!("{e}"),
        }
    }

    fn ends(b: &brep::Brep, ei: usize) -> [Vec3; 2] {
        b.edges[ei].vertices.map(|v| {
            let p = b.vertices[v as usize].point;
            Vec3::new(p[0], p[1], p[2])
        })
    }

    #[test]
    fn circle_edges_are_within_tolerance_and_end_on_vertices() {
        let cyl = crate::fixtures::fixture("cylinder_r10_h5");
        for tol in [0.1, 0.01, 0.001] {
            for (ei, e) in cyl.edges.iter().enumerate() {
                let pts = sample(&cyl, ei, &Rules { tol, max_len: f64::INFINITY, turn: None }, f64::INFINITY).points;
                assert!(pts.len() >= 2);
                let [front, back] = ends(&cyl, ei);
                assert_eq!(pts.first().copied(), Some(front));
                assert_eq!(pts.last().copied(), Some(back));
                if matches!(e.curve, Curve::Line { .. }) {
                    assert_eq!(pts.len(), 2);
                    continue;
                }
                // Circle of radius 10: every chord's middle sags at most `tol` (plus rounding).
                for w in pts.windows(2) {
                    let m = (w[0] + w[1]) * 0.5;
                    let r = (m.x * m.x + m.y * m.y).sqrt();
                    assert!(10.0 - r <= tol * 1.0001, "sag {} at tol {tol}", 10.0 - r);
                }
            }
        }
    }

    #[test]
    fn edges_are_split_to_the_side_length_and_turn() {
        let cyl = crate::fixtures::fixture("cylinder_r10_h5");
        for (ei, e) in cyl.edges.iter().enumerate() {
            let pts = sample(&cyl, ei, &Rules { tol: 1.0, max_len: f64::INFINITY, turn: None }, 1.2).points;
            for w in pts.windows(2) {
                assert!(w[0].dist(w[1]) <= 1.2 + 1e-9, "side {}", w[0].dist(w[1]));
            }
            if matches!(e.curve, Curve::Line { .. }) {
                // 5 mm in sides of at most 1.2: five equal sides.
                assert_eq!(pts.len(), 6);
            }
            // The ends are the vertices' own points, to the last bit.
            let [front, back] = ends(&cyl, ei);
            assert_eq!(pts.first().copied(), Some(front));
            assert_eq!(pts.last().copied(), Some(back));
        }
        // A coarse tolerance alone would leave a few long chords; a 30° facet angle keeps every
        // side within 30° of arc: at least 12 around each of the two circles.
        let thirty =
            Rules { tol: 5.0, max_len: f64::INFINITY, turn: Some(crate::mesher::size::Turn { angle: std::f64::consts::PI / 6.0, floor: 0.0 }) };
        let sides: usize = (0..cyl.edges.len())
            .filter(|&ei| !matches!(cyl.edges[ei].curve, Curve::Line { .. }))
            .map(|ei| sample(&cyl, ei, &thirty, f64::INFINITY).points.len() - 1)
            .sum();
        assert!(sides >= 24, "{sides}");
    }

    /// The nodes of every edge where two curved faces meet carry their curve parameters: each
    /// face's pcurve of the edge puts each node on that face's surface, at the node.
    #[test]
    fn edge_nodes_carry_their_parameters_on_both_faces() {
        // A pin with a cross hole cut through it.
        let body = crate::fixtures::fixture("cylinder_with_cross_hole");
        let rules = Rules { tol: 0.01, max_len: f64::INFINITY, turn: None };
        let curved = |f: u32| !matches!(body.faces[f as usize].surface, brep::Surface::Plane { .. } | brep::Surface::PlaneThrough { .. });
        let (mut edges, mut checked) = (0, 0);
        for (ei, e) in body.edges.iter().enumerate() {
            if e.uses.len() != 2 || !e.uses.iter().all(|u| curved(u.face)) {
                continue;
            }
            let n = sample(&body, ei, &rules, f64::INFINITY);
            edges += 1;
            for u in &e.uses {
                let face = &body.faces[u.face as usize];
                let brep::Loop::Edges { edges: loop_edges } = &face.loops[u.r#loop as usize] else { panic!("an edge loop") };
                let oe = &loop_edges[u.position as usize];
                let Ok((s, map)) = crate::mesher::surface::eval_surface(face.parameters(), face.domain) else { panic!("evaluates") };
                for (t, p) in n.params.iter().zip(&n.points) {
                    let Some(q) = rigcad_brep_convert::curve2(&oe.pcurve).eval(*t) else { panic!("pcurve at {t}") };
                    let q = map.to_eval(q);
                    let Some((at, _, _)) = s.derivs(q[0], q[1]) else { panic!("evaluates") };
                    assert!(at.dist(*p) < 1e-6 + e.tolerance, "{at:?} vs {p:?}");
                    checked += 1;
                }
            }
        }
        assert!(edges > 0 && checked > 20, "{edges} edges, {checked} nodes");
    }
