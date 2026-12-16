    use super::*;

    fn area(uv: &[[f64; 2]], tris: &[[u32; 3]]) -> f64 {
        tris.iter()
            .map(|t| {
                let (a, b, c) = (uv[t[0] as usize], uv[t[1] as usize], uv[t[2] as usize]);
                0.5 * ((b[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (b[1] - a[1]))
            })
            .sum()
    }

    /// A trapezoid (a strip with mitred ends), counter-clockwise, `k` nodes per side.
    fn trapezoid(k: usize) -> Vec<[f64; 2]> {
        let corners = [[0.0, 0.0], [10.0, 0.0], [8.0, 2.0], [2.0, 2.0]];
        let mut b = Vec::new();
        for w in 0..4 {
            let (p, q) = (corners[w], corners[(w + 1) % 4]);
            for i in 0..k {
                let f = i as f64 / k as f64;
                b.push([p[0] + (q[0] - p[0]) * f, p[1] + (q[1] - p[1]) * f]);
            }
        }
        b
    }

    #[test]
    fn trapezoid_is_tiled_exactly() {
        for k in [2, 5] {
            for reverse in [false, true] {
                let mut b = trapezoid(k);
                if reverse {
                    b.reverse();
                }
                let fixed: Vec<Vec3> = b.iter().map(|p| Vec3::new(p[0], p[1], 0.0)).collect();
                let Some((extra, tris)) = coons(&b, &fixed, [1.0, 1.0], 10_000, 1.0, None) else { panic!("meshes (k {k})") };
                let mut uv = b.clone();
                uv.extend(extra);
                assert!((area(&uv, &tris) - 16.0).abs() < 1e-9, "k {k} reverse {reverse}: {}", area(&uv, &tris));
            }
        }
    }

    /// Opposite sides with different node counts (20 against 4): the interior grid takes the
    /// larger side's level (a tessellator's inner level), so the dense side meets it node for node
    /// and the sparse side steps down to it through a transition row. Covered exactly, nothing
    /// missing or doubled.
    #[test]
    fn the_interior_level_is_the_larger_sides_and_the_sparser_side_steps_down() {
        // A 4 × 4 square: bottom in 20 segments, the other sides in 4.
        let mut b: Vec<[f64; 2]> = (0..20).map(|k| [k as f64 * 0.2, 0.0]).collect();
        b.extend((0..4).map(|k| [4.0, k as f64]));
        b.extend((0..4).map(|k| [4.0 - k as f64, 4.0]));
        b.extend((0..4).map(|k| [0.0, 4.0 - k as f64]));
        let fixed: Vec<Vec3> = b.iter().map(|p| Vec3::new(p[0], p[1], 0.0)).collect();
        let Some((extra, tris)) = coons(&b, &fixed, [1.0, 1.0], 10_000, 1.0, None) else { panic!("meshes") };
        let mut uv = b.clone();
        uv.extend(extra.iter().copied());
        assert!((area(&uv, &tris) - 16.0).abs() < 1e-9);
        // Level 20 along s (the bottom's), 4 along t: 19 × 3 interior points; plus the transition
        // row by the 4-segment top (√(4 · 20) ≈ 9 segments: 8 points).
        assert_eq!(extra.len(), 19 * 3 + 8, "{}", extra.len());
        // Every inner side shared by two triangles, every boundary side used once: nothing
        // missing or doubled at the transition's ends.
        let mut sides: std::collections::HashMap<(u32, u32), i32> = std::collections::HashMap::new();
        for t in &tris {
            for e in 0..3 {
                *sides.entry((t[e], t[(e + 1) % 3])).or_default() += 1;
            }
        }
        let n = b.len() as u32;
        for (&(a, c), &k) in &sides {
            assert_eq!(k, 1, "side {a}-{c} once each way");
            let boundary = a < n && c < n && (c == (a + 1) % n);
            assert!(boundary || sides.contains_key(&(c, a)), "inner side {a}-{c} shared");
        }
    }

    #[test]
    fn five_corners_is_not_a_coons_patch() {
        let b = [[0.0, 0.0], [1.0, 0.0], [1.0, 0.5], [0.5, 1.0], [0.0, 1.0]];
        let fixed: Vec<Vec3> = b.iter().map(|p| Vec3::new(p[0], p[1], 0.0)).collect();
        assert!(coons(&b, &fixed, [1.0, 1.0], 100, 1.0, None).is_none());
    }

    /// A planar strip with a fillet at one end and a chamfer at the other, in mm (a face of
    /// robustness seed 33): its corners make the one-segment chamfer a side facing the long one,
    /// and at some target sides the blend folds beside the chamfer. The transition row's end
    /// triangles are turned like its zips, never to fit the blend, so a fold leaves a triangle
    /// inverted and the blend is refused; any blend given covers the loop exactly once.
    #[test]
    #[allow(clippy::approx_constant)] // measured coordinates, one of them near ln 10
    fn a_blend_folding_beside_a_short_side_is_refused_not_overlapped() {
        let b: Vec<[f64; 2]> = vec![
            [24.0000, 3.0150],
            [23.0000, 4.4292],
            [16.6667, 4.4292],
            [10.3333, 4.4292],
            [4.0000, 4.4292],
            [4.0000, 3.0150],
            [4.0002, 2.9836],
            [4.0010, 2.9520],
            [4.0023, 2.9201],
            [4.0040, 2.8880],
            [4.0064, 2.8556],
            [4.0092, 2.8231],
            [4.0127, 2.7905],
            [4.0167, 2.7577],
            [4.0213, 2.7248],
            [4.0265, 2.6919],
            [4.0322, 2.6589],
            [4.0386, 2.6259],
            [4.0456, 2.5929],
            [4.0532, 2.5600],
            [4.0614, 2.5272],
            [4.0702, 2.4945],
            [4.0797, 2.4619],
            [4.0897, 2.4295],
            [4.1004, 2.3974],
            [4.1117, 2.3655],
            [4.1236, 2.3339],
            [4.1362, 2.3026],
            [4.1493, 2.2717],
            [4.1630, 2.2412],
            [4.1773, 2.2111],
            [4.1922, 2.1814],
            [4.2076, 2.1523],
            [4.2236, 2.1237],
            [4.2402, 2.0956],
            [4.2573, 2.0681],
            [4.2748, 2.0412],
            [4.2929, 2.0150],
            [4.3114, 1.9895],
            [4.3304, 1.9646],
            [4.3499, 1.9405],
            [4.3697, 1.9171],
            [4.3899, 1.8945],
            [4.4105, 1.8726],
            [4.4315, 1.8516],
            [4.4528, 1.8313],
            [4.4744, 1.8119],
            [4.4962, 1.7934],
            [4.5184, 1.7757],
            [4.5407, 1.7588],
            [4.5633, 1.7428],
            [4.5860, 1.7277],
            [4.6089, 1.7135],
            [4.6319, 1.7001],
            [4.6550, 1.6876],
            [4.6783, 1.6760],
            [4.7015, 1.6653],
            [4.7248, 1.6554],
            [4.7482, 1.6464],
            [4.7715, 1.6382],
            [4.7948, 1.6309],
            [4.8180, 1.6244],
            [4.8412, 1.6188],
            [4.8643, 1.6139],
            [4.8873, 1.6098],
            [4.9101, 1.6065],
            [4.9329, 1.6040],
            [4.9554, 1.6022],
            [4.9778, 1.6012],
            [5.0000, 1.6008],
            [11.3333, 1.6008],
            [17.6667, 1.6008],
            [24.0000, 1.6008],
        ];
        let fixed: Vec<Vec3> = b.iter().map(|p| Vec3::new(p[0], p[1], 0.0)).collect();
        let n = b.len();
        let loop_area: f64 = (0..n).map(|k| 0.5 * (b[k][0] * b[(k + 1) % n][1] - b[(k + 1) % n][0] * b[k][1])).sum();
        for h in [0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0] {
            let Some((extra, tris)) = coons(&b, &fixed, [1.0, 1.0], 100_000, h, None) else { continue };
            let mut uv = b.clone();
            uv.extend(extra);
            assert!((area(&uv, &tris) - loop_area).abs() < 1e-9 * loop_area, "h {h}: {} for {loop_area}", area(&uv, &tris));
            let mut sides: std::collections::HashMap<(u32, u32), usize> = std::collections::HashMap::new();
            for t in &tris {
                for k in 0..3 {
                    *sides.entry((t[k], t[(k + 1) % 3])).or_default() += 1;
                }
            }
            assert!(sides.values().all(|&k| k == 1), "h {h}: a side used twice the same way");
        }
    }
