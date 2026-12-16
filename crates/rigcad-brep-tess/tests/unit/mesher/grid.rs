    use super::*;

    /// A unit square boundary with `k` nodes per side, counter-clockwise from (0, 0).
    fn square(k: usize) -> Vec<[f64; 2]> {
        let mut b = Vec::new();
        for i in 0..k {
            b.push([i as f64 / k as f64, 0.0]);
        }
        for i in 0..k {
            b.push([1.0, i as f64 / k as f64]);
        }
        for i in 0..k {
            b.push([1.0 - i as f64 / k as f64, 1.0]);
        }
        for i in 0..k {
            b.push([0.0, 1.0 - i as f64 / k as f64]);
        }
        b
    }

    fn area(uv: &[[f64; 2]], tris: &[[u32; 3]]) -> f64 {
        tris.iter().map(|t| signed_area(uv, *t).unwrap_or(f64::NAN) * 0.5).sum()
    }

    #[test]
    fn grid_and_strips_tile_the_box_exactly() {
        for (k, us, vs) in [(1, vec![0.5], vec![0.5]), (5, vec![0.3, 0.6], vec![0.2, 0.4, 0.8]), (13, vec![0.5], vec![0.1, 0.9])] {
            let b = square(k);
            let Some(q) = quad(&b) else { panic!("a quad") };
            let Some((extra, tris)) = structured(&b, &q, &us, &vs) else { panic!("meshes") };
            let mut uv = b.clone();
            uv.extend(extra);
            assert!((area(&uv, &tris) - 1.0).abs() < 1e-12, "k = {k}");
            assert!(tris.iter().all(|t| signed_area(&uv, *t).is_some_and(|a| a > 0.0)));
            // Every boundary segment is used by exactly one triangle (no node skipped).
            let n = b.len() as u32;
            for i in 0..n {
                let (p, q) = (i, (i + 1) % n);
                let uses = tris.iter().filter(|t| (0..3).any(|e| (t[e] == p && t[(e + 1) % 3] == q) || (t[e] == q && t[(e + 1) % 3] == p))).count();
                assert_eq!(uses, 1, "boundary segment {p}-{q}");
            }
        }
    }

    #[test]
    fn a_pole_side_is_a_two_node_chain() {
        // A triangle-like patch whose top side is a pole (two copies of one point in 3D).
        let b = vec![[0.0, 0.0], [0.5, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        let Some(q) = quad(&b) else { panic!("a quad") };
        let Some((extra, tris)) = structured(&b, &q, &[0.5], &[0.5]) else { panic!("meshes") };
        // One grid node, (0.5, 0.5), fanned to each of the five boundary segments: one triangle
        // each, the pole's single segment among them, every one of positive area, tiling the box.
        assert_eq!(extra, [[0.5, 0.5]]);
        assert_eq!(tris.len(), 5);
        let mut uv = b.clone();
        uv.extend(extra);
        assert!(tris.iter().all(|t| signed_area(&uv, *t).is_some_and(|a| a > 0.0)));
        assert!((area(&uv, &tris) - 1.0).abs() < 1e-12);
    }

    #[test]
    fn straight_faces_are_one_strip() {
        // Five nodes along the bottom, three along the top, single-segment ends.
        let b = vec![[0.0, 0.0], [0.25, 0.0], [0.5, 0.0], [0.75, 0.0], [1.0, 0.0], [1.0, 1.0], [0.5, 1.0], [0.0, 1.0]];
        let Some(q) = quad(&b) else { panic!("a quad") };
        let Some(tris) = strip(&b, &q, 0) else { panic!("a strip") };
        assert_eq!(tris.len(), 6);
        assert!((area(&b, &tris) - 1.0).abs() < 1e-12);
        // Transposed: the long sides run along v.
        let t: Vec<[f64; 2]> = b.iter().map(|p| [p[1], p[0]]).rev().collect();
        let Some(q) = quad(&t) else { panic!("a quad") };
        let Some(tris) = strip(&t, &q, 1) else { panic!("a strip") };
        assert!((area(&t, &tris) - 1.0).abs() < 1e-12);
        assert!(strip(&b, &q, 0).is_none() || strip(&t, &q, 0).is_none());
    }

    /// A strip whose two long sides carry the same parameters (a cylinder wall along its axis)
    /// takes the same diagonals when one side's nodes are off by rounding, either way: a copy
    /// moved to another place meshes as the original (#16815).
    #[test]
    fn a_strip_splits_its_quads_alike_when_its_nodes_are_off_by_rounding() {
        // Six nodes along the bottom and the same six along the top, single-segment ends.
        let k = 6;
        let mut b: Vec<[f64; 2]> = (0..k).map(|i| [i as f64 / (k - 1) as f64, 0.0]).collect();
        b.extend((0..k).rev().map(|i| [i as f64 / (k - 1) as f64, 1.0]));
        let mesh = |b: &[[f64; 2]]| {
            let Some(q) = quad(b) else { panic!("a quad") };
            let Some(tris) = strip(b, &q, 0) else { panic!("a strip") };
            tris
        };
        let exact = mesh(&b);
        assert_eq!(exact.len(), 2 * (k - 1));
        for off in [-1e-14, 1e-14] {
            let mut moved = b.clone();
            // The top's inner nodes: its corners stay on the box.
            for p in moved.iter_mut().skip(k + 1).take(k - 2) {
                p[0] += off;
            }
            assert_eq!(mesh(&moved), exact, "top off by {off}");
        }
    }

    #[test]
    fn not_a_quad() {
        // A hole-like loop inside the box, and a five-cornered loop.
        assert!(quad(&[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0]]).is_none());
        let pentagon = [[0.0, 0.0], [1.0, 0.0], [1.0, 0.5], [0.5, 1.0], [0.0, 1.0]];
        assert!(quad(&pentagon).is_none());
    }
