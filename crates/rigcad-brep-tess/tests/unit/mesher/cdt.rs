    use super::*;

    fn area(uv: &[[f64; 2]], tris: &[[u32; 3]]) -> f64 {
        tris.iter()
            .map(|t| {
                let (a, b, c) = (uv[t[0] as usize], uv[t[1] as usize], uv[t[2] as usize]);
                0.5 * ((b[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (b[1] - a[1]))
            })
            .sum()
    }

    #[test]
    fn square_with_a_hole_keeps_its_boundary() {
        let mut b = vec![[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        b.extend([[0.4, 0.4], [0.4, 0.6], [0.6, 0.6], [0.6, 0.4]]);
        let loops = [0..4, 4..8];
        let flat = |u: f64, v: f64| Some((Vec3::new(u, v, 0.0), Some(Vec3::Z)));
        for refine in [false, true] {
            let refine = refine.then_some((
                Sag {
                    eval: &flat,
                    tol: 1e-3,
                    h: 0.1,
                    turn: None,
                    scale: [2.0, 1.0],
                },
                2000,
            ));
            let label = refine.is_some();
            let Some((extra, tris)) = triangulate(
                &b,
                &loops,
                Fill {
                    seeds: &[[0.2, 0.2], [0.5, 0.5]],
                    refine,
                    shape: true,
                    lenient: false,
                    flat: None,
                },
            ) else {
                panic!("meshes")
            };
            let mut uv = b.clone();
            uv.extend(extra);
            assert!((area(&uv, &tris) - 0.96).abs() < 1e-12, "refined: {label}");
            // No added point on the boundary: boundary segments stay whole.
            for r in &loops {
                for k in r.clone() {
                    let next = if k + 1 == r.end { r.start } else { k + 1 };
                    let (p, q) = (k as u32, next as u32);
                    let uses = tris
                        .iter()
                        .filter(|t| {
                            (0..3).any(|e| {
                                (t[e] == p && t[(e + 1) % 3] == q)
                                    || (t[e] == q && t[(e + 1) % 3] == p)
                            })
                        })
                        .count();
                    assert_eq!(uses, 1, "segment {p}-{q}");
                }
            }
        }
    }

    #[test]
    fn crossing_loops_are_refused_unless_lenient() {
        let b = [[0.0, 0.0], [1.0, 1.0], [1.0, 0.0], [0.0, 1.0]];
        let whole = std::slice::from_ref(&(0..4));
        assert!(
            triangulate(
                &b,
                whole,
                Fill {
                    seeds: &[],
                    refine: None,
                    shape: false,
                    lenient: false,
                    flat: None
                }
            )
            .is_none()
        );
        // Lenient, the crossing side is left out and what the rest encloses is filled.
        let Some((_, tris)) = triangulate(
            &b,
            whole,
            Fill {
                seeds: &[],
                refine: None,
                shape: false,
                lenient: true,
                flat: None,
            },
        ) else {
            panic!("a lenient fill")
        };
        assert!(!tris.is_empty());
    }

    /// The smallest angle of each triangle, in degrees.
    fn smallest_angles(uv: &[[f64; 2]], tris: &[[u32; 3]]) -> Vec<f64> {
        tris.iter()
            .map(|t| {
                let p = t.map(|i| uv[i as usize]);
                (0..3)
                    .map(|k| {
                        let (a, b, c) = (p[k], p[(k + 1) % 3], p[(k + 2) % 3]);
                        let (u, v) = ([b[0] - a[0], b[1] - a[1]], [c[0] - a[0], c[1] - a[1]]);
                        det::atan2((u[0] * v[1] - u[1] * v[0])
                            .abs(), u[0] * v[0] + u[1] * v[1])
                            .to_degrees()
                    })
                    .fold(180.0, f64::min)
            })
            .collect()
    }

    #[test]
    fn a_flat_disc_keeps_its_rim_and_has_no_slivers() {
        // A disc's rim alone triangulates into fans of slivers; shaped, every triangle keeps the
        // angle, the rim stays whole and the points added stay within the bound.
        let n = 128;
        let rim: Vec<[f64; 2]> = (0..n)
            .map(|k| det::sin_cos(k as f64 * std::f64::consts::TAU / n as f64))
            .map(|(s, c)| [10.0 * c, 10.0 * s])
            .collect();
        let whole = std::iter::once(0..n).collect::<Vec<_>>();
        let bare = triangulate(
            &rim,
            &whole,
            Fill {
                seeds: &[],
                refine: None,
                shape: false,
                lenient: false,
                flat: None,
            },
        );
        let Some((_, bare)) = bare else {
            panic!("meshes")
        };
        assert!(
            smallest_angles(&rim, &bare).iter().any(|a| *a < 5.0),
            "the rim alone makes slivers"
        );
        let flat = Flat {
            min_angle: 15.0,
            max_points: n,
            min_area: 1e-6,
        };
        let Some((extra, tris)) = triangulate(
            &rim,
            &whole,
            Fill {
                seeds: &[],
                refine: None,
                shape: false,
                lenient: false,
                flat: Some(flat),
            },
        ) else {
            panic!("meshes")
        };
        assert!(extra.len() <= n);
        let mut uv = rim.clone();
        uv.extend(extra);
        let exact = 0.5 * n as f64 * 100.0 * det::sin(std::f64::consts::TAU / n as f64);
        assert!((area(&uv, &tris) - exact).abs() < 1e-9);
        let worst = smallest_angles(&uv, &tris)
            .into_iter()
            .fold(180.0, f64::min);
        assert!(worst >= 15.0 - 1e-9, "smallest angle {worst}");
    }

    #[test]
    fn lattice_seeds_are_equilateral_and_clear_of_the_boundary() {
        let outer = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
        let hole = [[4.0, 4.0], [4.0, 6.0], [6.0, 6.0], [6.0, 4.0]];
        let seeds = lattice(
            [(0.0, 10.0), (0.0, 10.0)],
            [1.0, 1.0],
            &[&outer, &hole],
            [1.0, 1.0],
        );
        assert!(!seeds.is_empty());
        for p in &seeds {
            let clear = |poly: &[[f64; 2]]| {
                (0..4).all(|k| dist_to_segment(*p, poly[k], poly[(k + 1) % 4]) >= 0.5)
            };
            assert!(clear(&outer) && clear(&hole), "{p:?}");
        }
        // Nearest neighbours one side apart, six of them in the open.
        let near = |p: [f64; 2]| {
            seeds
                .iter()
                .filter(|q| (det::hypot(q[0] - p[0], q[1] - p[1]) - 1.0).abs() < 1e-9)
                .count()
        };
        assert!(seeds.iter().any(|p| near(*p) == 6));
        assert!(seeds.iter().all(|p| {
            seeds
                .iter()
                .all(|q| p == q || det::hypot(q[0] - p[0], q[1] - p[1]) > 1.0 - 1e-9)
        }));
    }

    #[test]
    fn coordinates_that_underflow_are_taken_as_zero() {
        // A parameter that is zero in exact arithmetic, left at 1e-300 by projection.
        let b = [[1e-300, 0.0], [1.0, -1e-310], [1.0, 1.0], [0.0, 1.0]];
        let whole = std::slice::from_ref(&(0..4));
        let Some((extra, tris)) = triangulate(
            &b,
            whole,
            Fill {
                seeds: &[],
                refine: None,
                shape: false,
                lenient: false,
                flat: None,
            },
        ) else {
            panic!("meshes")
        };
        assert!(extra.is_empty());
        assert_eq!(tris.len(), 2);
    }
    #[test]
    fn display_constraints_recover_final_crossings_without_changing_uv_coverage() {
        let points = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        let paths = vec![vec![[0.0, 0.25], [1.0, 0.25]], vec![[0.5, 0.0], [0.5, 1.0]], vec![[0.0, 0.75], [1.0, 0.75]]];
        for clockwise in [false, true] {
            let mut original = [[0, 1, 2], [0, 2, 3]];
            if clockwise {
                for triangle in &mut original {
                    triangle.swap(1, 2);
                }
            }
            let result = constrain_existing(&points, &original, &paths).unwrap();
            assert_eq!(&result.points[..points.len()], &points);
            let edges: std::collections::BTreeSet<_> =
                result.triangles.iter().flat_map(|&[a, b, c]| [[a.min(b), a.max(b)], [b.min(c), b.max(c)], [a.min(c), a.max(c)]]).collect();
            let mut sum = 0.0;
            for &[a, b, c] in &result.triangles {
                let [a, b, c] = [a, b, c].map(|id| result.points[id as usize]);
                let signed = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
                assert!(if clockwise { signed < 0.0 } else { signed > 0.0 });
                sum += signed.abs();
            }
            assert!((sum - 2.0).abs() < 1e-12);
            for (input, path) in paths.iter().zip(&result.paths) {
                assert_eq!(result.points[*path.first().unwrap() as usize], input[0]);
                assert_eq!(result.points[*path.last().unwrap() as usize], input[1]);
                for pair in path.windows(2) {
                    assert!(edges.contains(&[pair[0].min(pair[1]), pair[0].max(pair[1])]), "every guide segment must be an actual skin side");
                }
            }
            let vertical: Vec<_> = result.paths[1].iter().map(|&id| result.points[id as usize]).collect();
            assert!(vertical.contains(&[0.5, 0.25]));
            assert!(vertical.contains(&[0.5, 0.5]));
            assert!(vertical.contains(&[0.5, 0.75]), "later constraints must subdivide an earlier guide's final chain");
        }
        let mut hostile = points;
        hostile[0][0] = f64::NAN;
        assert!(constrain_existing(&hostile, &[[0, 1, 2]], &paths).is_none());
        assert!(constrain_existing(&points, &[[0, 1, 99]], &paths).is_none());
        assert!(constrain_existing(&points, &[[0, 1, 2], [0, 2, 3]], &[vec![[0.5, 0.5], [0.5, 0.5]]]).is_none());
        let tiny = [[0.0, 0.0], [1e-100, 0.0], [1.0, 1.0], [0.0, 1.0]];
        assert!(constrain_existing(&tiny, &[[0, 1, 2], [0, 2, 3]], &paths).is_none(), "normalizing distinct original nodes is unsupported");
        let close = vec![vec![[0.0, 0.5], [1.0, 0.5]], vec![[0.0, 0.5 + 1e-12], [1.0, 0.5 + 1e-12]]];
        let separate = constrain_existing(&points, &[[0, 1, 2], [0, 2, 3]], &close).unwrap();
        for (input, path) in close.iter().zip(&separate.paths) {
            for &id in path {
                assert!((separate.points[id as usize][1] - input[0][1]).abs() < 8.0 * f64::EPSILON);
            }
        }
        assert!(separate.paths[0].iter().all(|id| !separate.paths[1].contains(id)), "nearby long constraints keep distinct identities");
    }

    #[test]
    fn display_constraints_keep_a_normal_sixteen_cell_guide_grid_with_bounded_work() {
        let cells = 20usize;
        let mut uv = Vec::new();
        let mut triangles = Vec::new();
        for y in 0..=cells {
            for x in 0..=cells {
                uv.push([x as f64 / cells as f64, y as f64 / cells as f64]);
                if x < cells && y < cells {
                    let a = (y * (cells + 1) + x) as u32;
                    let b = a + 1;
                    let c = a + (cells + 1) as u32;
                    triangles.extend([[a, b, c + 1], [a, c + 1, c]]);
                }
            }
        }
        let guides = 16usize;
        let mut paths = Vec::new();
        for y in 0..=guides {
            for x in 0..=guides {
                if x < guides {
                    paths.push((0..=24).map(|i| [(x as f64 + i as f64 / 24.0) / guides as f64, y as f64 / guides as f64]).collect());
                }
                if y < guides {
                    paths.push((0..=24).map(|i| [x as f64 / guides as f64, (y as f64 + i as f64 / 24.0) / guides as f64]).collect());
                }
            }
        }
        let refined = constrain_existing(&uv, &triangles, &paths).unwrap();
        assert_eq!(refined.paths.len(), 544);
        let sides: std::collections::BTreeSet<_> =
            refined.triangles.iter().flat_map(|&[a, b, c]| [[a.min(b), a.max(b)], [b.min(c), b.max(c)], [a.min(c), a.max(c)]]).collect();
        for path in refined.paths {
            for pair in path.windows(2) {
                assert!(sides.contains(&[pair[0].min(pair[1]), pair[0].max(pair[1])]));
            }
        }
    }

    #[test]
    fn refine_sag_evaluates_each_interior_edge_once() {
        let b = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        let loops = std::slice::from_ref(&(0..4));
        let mut seeds = Vec::new();
        for i in 1..=3u32 {
            for j in 1..=3u32 {
                seeds.push([f64::from(i) * 0.25, f64::from(j) * 0.25]);
            }
        }
        let evals = std::cell::Cell::new(0usize);
        let flat = |u: f64, v: f64| {
            evals.set(evals.get() + 1);
            Some((Vec3::new(u, v, 0.0), Some(Vec3::Z)))
        };
        let sag = Sag {
            eval: &flat,
            tol: 1e-3,
            h: 10.0,
            turn: None,
            scale: [1.0, 1.0],
        };
        let Some((extra, tris)) = triangulate(
            &b,
            loops,
            Fill {
                seeds: &seeds,
                refine: Some((sag, 200)),
                shape: false,
                lenient: false,
                flat: None,
            },
        ) else {
            panic!("meshes")
        };
        let mut uv = b.to_vec();
        uv.extend(extra);
        assert!((area(&uv, &tris) - 1.0).abs() < 1e-12);
        let num_verts = uv.len();
        let num_faces = tris.len();
        // Every interior edge borders 2 faces; the 4 boundary edges border 1 face.
        let interior_edges = (3 * num_faces - 4) / 2;
        assert!(interior_edges > 10);
        // Each vertex cached once + each face centroid once + each interior edge once.
        assert_eq!(evals.get(), num_verts + num_faces + interior_edges);
    }

    #[test]
    fn union_and_clipped_regions_with_many_boxes_keep_exact_area() {
        let mut boundary = Vec::new();
        let mut loops = Vec::new();
        let mut region_of = Vec::new();
        let push_rect = |boundary: &mut Vec<[f64; 2]>,
                         loops: &mut Vec<std::ops::Range<usize>>,
                         x0: f64,
                         y0: f64,
                         x1: f64,
                         y1: f64| {
            let start = boundary.len();
            boundary.extend([[x0, y0], [x1, y0], [x1, y1], [x0, y1]]);
            loops.push(start..boundary.len());
        };
        // Region 0: a large frame [0, 50]^2 with 16 small 1x1 holes (exercises overflow + hole BoxGrid).
        push_rect(&mut boundary, &mut loops, 0.0, 0.0, 50.0, 50.0);
        region_of.push(0);
        for gx in 0..4u32 {
            for gy in 0..4u32 {
                let x = 5.0 + f64::from(gx) * 10.0;
                let y = 5.0 + f64::from(gy) * 10.0;
                push_rect(&mut boundary, &mut loops, x, y, x + 1.0, y + 1.0);
                region_of.push(0);
            }
        }
        // Regions 1..=20: disjoint 2x2 islands outside the frame (exercises region BoxGrid).
        for idx in 0..20u32 {
            let x = 60.0 + f64::from(idx % 5) * 4.0;
            let y = f64::from(idx / 5) * 4.0;
            push_rect(&mut boundary, &mut loops, x, y, x + 2.0, y + 2.0);
            region_of.push(idx as usize + 1);
        }
        let Some((extra, tris)) = triangulate_union(&boundary, &loops, &region_of) else {
            panic!("union meshes")
        };
        let mut uv = boundary.clone();
        uv.extend(extra);
        let expected_union_area = 2500.0 - 16.0 + 20.0 * 4.0;
        assert!(
            (area(&uv, &tris) - expected_union_area).abs() < 1e-9,
            "union area {}",
            area(&uv, &tris)
        );

        // Clipped region: outer [0, 50]^2 with 16 disjoint 1x1 holes (exercises hole BoxGrid in clipped_region).
        let clipped_loops = &loops[..17];
        let Some((c_extra, c_tris)) = triangulate_clipped(
            &boundary[..17 * 4],
            clipped_loops,
            Fill {
                seeds: &[],
                refine: None,
                shape: false,
                lenient: false,
                flat: None,
            },
        ) else {
            panic!("clipped meshes")
        };
        let mut c_uv = boundary[..17 * 4].to_vec();
        c_uv.extend(c_extra);
        assert!((area(&c_uv, &c_tris) - (2500.0 - 16.0)).abs() < 1e-9);
    }
