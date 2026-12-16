    use super::*;
    use rigcad_brep::math::det;

    fn circle(c: [f64; 2], r: f64, n: usize, ccw: bool) -> Vec<[f64; 2]> {
        (0..n)
            .map(|k| {
                let a = std::f64::consts::TAU * k as f64 / n as f64 * if ccw { 1.0 } else { -1.0 };
                [c[0] + r * det::cos(a), c[1] + r * det::sin(a)]
            })
            .collect()
    }

    /// A single loop over all `n` boundary points.
    fn one(n: usize) -> [std::ops::Range<usize>; 1] {
        [std::ops::Range { start: 0, end: n }]
    }

    fn lines(a: f64, b: f64, n: usize) -> Vec<f64> {
        (0..=n).map(|k| a + (b - a) * k as f64 / n as f64).collect()
    }

    /// Every boundary segment is the side of exactly one triangle, every inner side of two,
    /// and the triangles cover the region's area.
    fn check(boundary: &[[f64; 2]], loops: &[std::ops::Range<usize>], area: f64, out: &(Vec<[f64; 2]>, Vec<[u32; 3]>)) {
        let (extra, tris) = out;
        let mut all = boundary.to_vec();
        all.extend_from_slice(extra);
        let mut sides: std::collections::HashMap<(u32, u32), i32> = std::collections::HashMap::new();
        let mut sum = 0.0;
        for t in tris {
            let [a, b, c] = t.map(|i| all[i as usize]);
            let ar = 0.5 * ((b[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (b[1] - a[1]));
            assert!(ar > 0.0, "counter-clockwise");
            sum += ar;
            for e in 0..3 {
                *sides.entry((t[e], t[(e + 1) % 3])).or_default() += 1;
            }
        }
        for r in loops {
            let n = r.len();
            for k in 0..n {
                let (a, b) = ((r.start + k) as u32, (r.start + (k + 1) % n) as u32);
                assert_eq!(sides.get(&(a, b)).copied().unwrap_or(0), 1, "boundary side {a}-{b} used once, forwards");
                sides.remove(&(a, b));
            }
        }
        for (&(a, b), &k) in &sides {
            assert_eq!(k, 1);
            assert_eq!(sides.get(&(b, a)).copied(), Some(1), "inner side {a}-{b} shared");
        }
        assert!((sum - area).abs() < 1e-9 * area.max(1.0), "area {sum} vs {area}");
    }

    #[test]
    fn a_disc_is_cells_and_a_band() {
        let b = circle([0.0, 0.0], 1.0, 64, true);
        let loops = one(64);
        let poly_area = 0.5 * 64.0 * det::sin(std::f64::consts::TAU / 64.0);
        let Some(out) = cut_grid(&b, &loops, &lines(-1.0, 1.0, 10), &lines(-1.0, 1.0, 10), &[], [1.0, 1.0]) else { panic!("meshes") };
        check(&b, &loops, poly_area, &out);
        // Most of the disc is grid cells (two triangles each).
        assert!(out.1.len() > 100, "{}", out.1.len());
    }

    #[test]
    fn a_square_with_a_hole() {
        let mut b = vec![[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0]];
        b.extend(circle([2.0, 2.0], 1.0, 32, false));
        let loops = [0..4, 4..36];
        let hole = 0.5 * 32.0 * det::sin(std::f64::consts::TAU / 32.0);
        let Some(out) = cut_grid(&b, &loops, &lines(0.0, 4.0, 16), &lines(0.0, 4.0, 16), &[], [1.0, 1.0]) else { panic!("meshes") };
        check(&b, &loops, 16.0 - hole, &out);
    }

    #[test]
    fn a_curved_triangle_in_a_stretched_metric() {
        // A three-cornered patch (as a vertex blend in its parameters), u twice as long as v.
        let mut b: Vec<[f64; 2]> = (0..=8).map(|k| [k as f64 / 8.0, 0.0]).collect();
        b.extend((1..8).map(|k| {
            let a = std::f64::consts::FRAC_PI_2 * k as f64 / 8.0;
            [det::cos(a), det::sin(a)]
        }));
        b.extend((1..8).rev().map(|k| [0.0, k as f64 / 8.0]));
        let n = b.len();
        let loops = one(n);
        let area: f64 = (0..n)
            .map(|k| {
                let (p, q) = (b[k], b[(k + 1) % n]);
                0.5 * (p[0] * q[1] - q[0] * p[1])
            })
            .sum();
        let Some(out) = cut_grid(&b, &loops, &lines(0.0, 1.0, 12), &lines(0.0, 1.0, 6), &[], [2.0, 1.0]) else { panic!("meshes") };
        check(&b, &loops, area, &out);
    }

    /// The hole's motorcycle traces (lines through its four extremes) become T-mesh lines that
    /// stop where the traces stop; the mesh stays exact on the boundary and covers the region.
    #[test]
    fn a_square_with_a_hole_and_its_traces() {
        let mut b = vec![[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0]];
        b.extend(circle([1.7, 2.3], 1.0, 32, false));
        let loops = [0..4, 4..36];
        let hole = 0.5 * 32.0 * det::sin(std::f64::consts::TAU / 32.0);
        let traces = super::super::motorcycle::traces(&b, &loops, [1.0, 1.0], 0.0);
        assert_eq!(traces.len(), 4, "{traces:?}");
        let Some(out) = cut_grid(&b, &loops, &lines(0.0, 4.0, 16), &lines(0.0, 4.0, 16), &traces, [1.0, 1.0]) else { panic!("meshes") };
        check(&b, &loops, 16.0 - hole, &out);
        // The traces run through the hole's extremes: along v = 2.3 from its u-extremes and
        // along u = 1.7 from its v-extremes; their lines are in the grid.
        for (d, x) in [(0, 1.7), (1, 2.3)] {
            assert!(out.0.iter().any(|p| (p[d] - x).abs() < 1e-9), "a grid point on line {d} = {x}");
        }
    }

    #[test]
    fn nothing_kept_is_refused() {
        let b = circle([0.0, 0.0], 0.1, 16, true);
        assert!(cut_grid(&b, &one(16), &lines(-1.0, 1.0, 1), &lines(-1.0, 1.0, 1), &[], [1.0, 1.0]).is_none());
    }

    #[test]
    fn segments_meet_boxes() {
        assert!(segment_meets_box([-1.0, 0.5], [2.0, 0.5], [0.0, 0.0], [1.0, 1.0]));
        assert!(!segment_meets_box([-1.0, 2.0], [2.0, 2.0], [0.0, 0.0], [1.0, 1.0]));
        assert!(segment_meets_box([0.5, 0.5], [0.6, 0.6], [0.0, 0.0], [1.0, 1.0]));
        assert!(!segment_meets_box([2.0, 0.0], [3.0, 1.0], [0.0, 0.0], [1.0, 1.0]));
    }
