    use super::*;
    use crate::fixtures::{fixture, size_of};
    use rigcad_brep::math::det;
    use rigcad_brep_record::brep::Surface;

    fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
        [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
    }

    fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
        a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
    }

    fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    }

    /// How far `p` is from the segment `a`–`b`.
    fn off_segment(p: [f64; 3], a: [f64; 3], b: [f64; 3]) -> f64 {
        let (ab, ap) = (sub(b, a), sub(p, a));
        let t = (dot(ap, ab) / dot(ab, ab)).clamp(0.0, 1.0);
        let q = [a[0] + t * ab[0], a[1] + t * ab[1], a[2] + t * ab[2]];
        dot(sub(p, q), sub(p, q)).sqrt()
    }

    /// Whether `p` lies on an edge of `b` (all of `b`'s edges straight).
    fn on_an_edge(b: &Brep, p: [f64; 3]) -> bool {
        b.edges.iter().any(|e| {
            let [a, c] = e.vertices.map(|v| b.vertices[v as usize].point);
            off_segment(p, a, c) < 1e-9
        })
    }

    #[test]
    fn a_boxs_lines_are_at_their_parameters_and_end_on_its_edges() {
        let (b, size) = (fixture("box_10x6x4"), size_of("box_10x6x4"));
        let lines = isoparms(&b, 3, 0, MeshTolerance::chord(0.01), size).unwrap();
        assert!(lines.len() >= 12, "{}", lines.len());
        for line in &lines {
            // a plane's lines are straight: every point on the chord between its ends
            let (p, q) = (line[0], line[line.len() - 1]);
            assert!(
                line.iter().all(|x| off_segment(*x, p, q) < 1e-9),
                "{line:?}"
            );
            assert!(on_an_edge(&b, p) && on_an_edge(&b, q), "{line:?}");
            // on the face whose plane holds it, at one of its three u
            let at_its_u = b.faces.iter().any(|f| {
                let Surface::Plane {
                    origin,
                    u_axis,
                    v_axis,
                } = f.parameters()
                else {
                    return false;
                };
                let n = cross(*u_axis, *v_axis);
                let on_plane = |x: [f64; 3]| dot(sub(x, *origin), n).abs() < 1e-9;
                let u = |x: [f64; 3]| dot(sub(x, *origin), *u_axis) / dot(*u_axis, *u_axis);
                let [u0, u1] = f.domain[0];
                on_plane(p)
                    && on_plane(q)
                    && (u(p) - u(q)).abs() < 1e-9
                    && (1..=3).any(|i| (u(p) - (u0 + f64::from(i) * (u1 - u0) / 4.0)).abs() < 1e-9)
            });
            assert!(at_its_u, "{line:?}");
        }
        // none asked, none drawn; too many refused
        assert!(
            isoparms(&b, 0, 0, MeshTolerance::chord(0.01), size)
                .unwrap()
                .is_empty()
        );
        assert!(matches!(
            isoparms(&b, MAX_ISOPARMS + 1, 0, MeshTolerance::chord(0.01), size),
            Err(TessError::Invalid(_))
        ));
    }

    /// `p`'s distance from the axis of a face's cylinder, and its radius.
    fn radial(s: &Surface, p: [f64; 3]) -> Option<(f64, f64)> {
        let Surface::Cylinder { frame, radius } = s else {
            return None;
        };
        let w = sub(p, frame.origin);
        let (x, y) = (dot(w, frame.x_axis), dot(w, frame.y_axis));
        Some((det::hypot(x, y), *radius))
    }

    #[test]
    fn lines_stop_at_a_hole() {
        let (b, size) = (fixture("box_with_hole"), size_of("box_with_hole"));
        let tol = 0.01;
        let lines = isoparms(&b, 7, 7, MeshTolerance::chord(tol), size).unwrap();
        let hole = b
            .faces
            .iter()
            .find(|f| matches!(f.surface, Surface::Cylinder { .. }))
            .unwrap();
        // ends on the hole's rim: on its sampled circle, within the tolerance inside it
        let on_rim = |p: [f64; 3]| {
            let (r, radius) = radial(&hole.surface, p).unwrap();
            (radius - tol * 1.01..=radius + 1e-9).contains(&r)
        };
        let at_hole = lines
            .iter()
            .filter(|l| on_rim(l[0]) || on_rim(l[l.len() - 1]))
            .count();
        assert!(at_hole > 0, "no line ends at the hole");
        // and no line crosses it: no chord's middle in the hole on the faces it cuts
        for l in &lines {
            for w in l.windows(2) {
                let m = [
                    (w[0][0] + w[1][0]) / 2.0,
                    (w[0][1] + w[1][1]) / 2.0,
                    (w[0][2] + w[1][2]) / 2.0,
                ];
                let (r, radius) = radial(&hole.surface, m).unwrap();
                let on_wall = on_rim(w[0]) && on_rim(w[1]);
                assert!(
                    on_wall || r >= radius - tol * 1.01,
                    "{w:?} crosses the hole"
                );
            }
        }
    }

    #[test]
    fn a_cylinders_lines_sag_within_the_tolerance() {
        let (b, size) = (fixture("cylinder_r10_h5"), size_of("cylinder_r10_h5"));
        let side = b
            .faces
            .iter()
            .find(|f| matches!(f.surface, Surface::Cylinder { .. }))
            .unwrap();
        for tol in [0.1, 0.01] {
            let lines = isoparms(&b, 4, 4, MeshTolerance::chord(tol), size).unwrap();
            let mut round = 0;
            for l in &lines {
                let on_side = l.iter().all(|p| {
                    let (r, radius) = radial(&side.surface, *p).unwrap();
                    (r - radius).abs() <= tol * 1.0001
                });
                if !on_side || l.len() < 3 {
                    continue;
                }
                round += 1;
                for w in l.windows(2) {
                    let m = [
                        (w[0][0] + w[1][0]) / 2.0,
                        (w[0][1] + w[1][1]) / 2.0,
                        (w[0][2] + w[1][2]) / 2.0,
                    ];
                    let (r, radius) = radial(&side.surface, m).unwrap();
                    assert!(radius - r <= tol * 1.0001, "sag {} at {tol}", radius - r);
                }
            }
            assert!(round > 0, "no line round the cylinder at {tol}");
        }
    }

    /// The centre and radius of `b`'s sphere face.
    fn sphere(b: &Brep) -> ([f64; 3], f64) {
        b.faces
            .iter()
            .find_map(|f| match &f.surface {
                Surface::Sphere { frame, radius } => Some((frame.origin, *radius)),
                _ => None,
            })
            .unwrap()
    }

    /// The lines of `b` that lie on its sphere (every point at its radius), each checked: its
    /// chords sag at most `tol` inside the sphere.
    fn sphere_lines(b: &Brep, lines: &[Vec<[f64; 3]>], tol: f64) -> Vec<Vec<[f64; 3]>> {
        let (c, r) = sphere(b);
        let from_centre = |p: [f64; 3]| dot(sub(p, c), sub(p, c)).sqrt();
        let on: Vec<Vec<[f64; 3]>> = lines
            .iter()
            .filter(|l| {
                l.iter()
                    .all(|p| (from_centre(*p) - r).abs() <= tol * 1.0001)
            })
            .cloned()
            .collect();
        for l in &on {
            for w in l.windows(2) {
                let m = [0, 1, 2].map(|i| (w[0][i] + w[1][i]) / 2.0);
                let sag = r - from_centre(m);
                assert!((-1e-9..=tol * 1.0001).contains(&sag), "sag {sag} on {w:?}");
            }
        }
        on
    }

    #[test]
    fn a_whole_spheres_lines_are_one_run_each() {
        let (b, size) = (fixture("sphere_r12"), size_of("sphere_r12"));
        let tol = 0.01;
        let lines = isoparms(&b, 5, 3, MeshTolerance::chord(tol), size).unwrap();
        // one face, its boundary a seam from pole to pole: every line is one run
        assert_eq!(lines.len(), 8, "{}", lines.len());
        let on = sphere_lines(&b, &lines, tol);
        assert_eq!(on.len(), 8);
        // the meridians run from pole to pole, the parallels close
        let pole = |p: [f64; 3]| det::hypot(p[0], p[1]) < 1e-6;
        let meridians = on
            .iter()
            .filter(|l| pole(l[0]) && pole(l[l.len() - 1]))
            .count();
        let rounds = on
            .iter()
            .filter(|l| dot(sub(l[0], l[l.len() - 1]), sub(l[0], l[l.len() - 1])) < 1e-12)
            .count();
        assert_eq!(
            meridians + rounds,
            8,
            "{meridians} meridians, {rounds} round"
        );
        assert!(meridians > 0 && rounds > 0);
    }

    #[test]
    fn a_half_spheres_lines_stay_on_its_half() {
        let (b, size) = (fixture("smlib_half_sphere"), size_of("smlib_half_sphere"));
        let tol = 0.01;
        let lines = isoparms(&b, 4, 4, MeshTolerance::chord(tol), size).unwrap();
        let on = sphere_lines(&b, &lines, tol);
        assert!(!on.is_empty());
        // every point of the sphere's lines on one side of the rim's plane z = 0
        let zs: Vec<f64> = on.iter().flatten().map(|p| p[2]).collect();
        assert!(
            zs.iter().all(|z| *z >= -1e-9) || zs.iter().all(|z| *z <= 1e-9),
            "both sides of the rim"
        );
        // and a meridian reaches the pole
        assert!(on.iter().flatten().any(|p| det::hypot(p[0], p[1]) < 1e-6));
    }

    #[test]
    fn a_pocketed_spheres_lines_lie_on_it() {
        let (b, size) = (
            fixture("sphere_r10_with_pocket"),
            size_of("sphere_r10_with_pocket"),
        );
        let tol = 0.01;
        let lines = isoparms(&b, 6, 6, MeshTolerance::chord(tol), size).unwrap();
        let on = sphere_lines(&b, &lines, tol);
        assert!(on.len() >= 6, "{}", on.len());
    }

    #[test]
    fn the_tolerance_is_the_plans_for_the_bodys_size() {
        // a chord of 1e-9 on a body a million across is the plan's millionth of it: 1
        let b = fixture("cylinder_r10_h5");
        let fine = isoparms(&b, 0, 2, MeshTolerance::chord(1e-3), 0.0).unwrap();
        let coarse = isoparms(&b, 0, 2, MeshTolerance::chord(1e-9), 1e6).unwrap();
        let count = |ls: &[Vec<[f64; 3]>]| ls.iter().map(Vec::len).sum::<usize>();
        assert!(
            count(&coarse) < count(&fine),
            "{} {}",
            count(&coarse),
            count(&fine)
        );
        let side = b
            .faces
            .iter()
            .find(|f| matches!(f.surface, Surface::Cylinder { .. }))
            .unwrap();
        let on_side = |p: &[f64; 3]| {
            let (r, radius) = radial(&side.surface, *p).unwrap();
            (r - radius).abs() <= 1.0001
        };
        for l in coarse.iter().filter(|l| l.iter().all(on_side)) {
            for w in l.windows(2) {
                let m = [0, 1, 2].map(|i| (w[0][i] + w[1][i]) / 2.0);
                let (r, radius) = radial(&side.surface, m).unwrap();
                assert!(radius - r <= 1.0001, "sag {}", radius - r);
            }
        }
    }

    /// Whether `p` lies on a triangle of `mesh` within `eps`: in its plane and inside it.
    fn on_mesh(mesh: &crate::Mesh, p: [f64; 3], eps: f64) -> bool {
        mesh.triangles.iter().any(|t| {
            let [a, b, c] = t.map(|i| {
                let v = mesh.positions[i as usize];
                [v.x, v.y, v.z]
            });
            let (ab, ac, ap) = (sub(b, a), sub(c, a), sub(p, a));
            let n = cross(ab, ac);
            let area = dot(n, n).sqrt();
            if area == 0.0 || dot(ap, n).abs() > eps * area {
                return false;
            }
            // the barycentric coordinates of p, within eps of the triangle's sides
            let (d00, d01, d11) = (dot(ab, ab), dot(ab, ac), dot(ac, ac));
            let (d20, d21) = (dot(ap, ab), dot(ap, ac));
            let den = d00 * d11 - d01 * d01;
            let v = (d11 * d20 - d01 * d21) / den;
            let w = (d00 * d21 - d01 * d20) / den;
            let slack = eps * (d00.max(d11)).sqrt() / area;
            v >= -slack && w >= -slack && v + w <= 1.0 + slack
        })
    }

    #[test]
    fn a_concave_necks_lines_lie_on_its_triangles() {
        // the inside of a torus is a neck: concave along its tube's circles, where the true
        // surface lies behind the chords; every isoparm point on a displayed triangle
        let (b, size) = (fixture("torus_22_4"), size_of("torus_22_4"));
        let t = MeshTolerance::display_of(size);
        let lines = isoparms(&b, 6, 6, t, size).unwrap();
        assert!(lines.len() >= 12, "{}", lines.len());
        let (mesh, _) = plan(&b, &t, size).unwrap().0.evaluate();
        for l in &lines {
            for p in l {
                assert!(on_mesh(&mesh, *p, 1e-9), "{p:?} off the mesh");
            }
        }
    }
