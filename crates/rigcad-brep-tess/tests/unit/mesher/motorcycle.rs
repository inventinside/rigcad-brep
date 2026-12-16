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

    #[test]
    fn a_convex_face_has_no_traces() {
        let b = circle([0.0, 0.0], 1.0, 32, true);
        assert!(traces(&b, &[std::ops::Range { start: 0, end: 32 }], [1.0, 1.0], 0.0).is_empty());
        let sq = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        assert!(traces(&sq, &[std::ops::Range { start: 0, end: 4 }], [1.0, 1.0], 0.0).is_empty());
    }

    /// A centred round hole: its four extremes are concave peaks, and each motorcycle runs
    /// straight to the outer square (none meets another).
    #[test]
    fn a_hole_sends_four_traces_to_the_outside() {
        let mut b = vec![[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0]];
        b.extend(circle([2.0, 2.0], 1.0, 32, false));
        let t = traces(&b, &[0..4, 4..36], [1.0, 1.0], 0.0);
        assert_eq!(t.len(), 4, "{t:?}");
        let on = |axis: usize, at: f64, from: f64, to: f64| {
            t.iter().any(|x| x.axis == axis && (x.at - at).abs() < 1e-12 && (x.from - from).abs() < 1e-9 && (x.to - to).abs() < 1e-9)
        };
        assert!(on(1, 2.0, 0.0, 1.0), "left: v = 2 from u = 0 to the hole");
        assert!(on(1, 2.0, 3.0, 4.0), "right");
        assert!(on(0, 2.0, 0.0, 1.0), "below");
        assert!(on(0, 2.0, 3.0, 4.0), "above");
    }

    /// An L: the reflex corner is a concave peak in both u and v, and its two motorcycles
    /// cut the L into three rectangles.
    #[test]
    fn an_l_is_cut_at_its_reflex_corner() {
        let b = [[0.0, 0.0], [2.0, 0.0], [2.0, 1.0], [1.0, 1.0], [1.0, 2.0], [0.0, 2.0]];
        let t = traces(&b, &[std::ops::Range { start: 0, end: 6 }], [1.0, 1.0], 0.0);
        assert_eq!(t.len(), 2, "{t:?}");
        let has = |axis: usize| {
            t.iter().any(|x| x.axis == axis && x.at == 1.0 && x.from == 0.0 && x.to == 1.0 && x.start == 3 && matches!(x.end, End::Boundary(..)))
        };
        assert!(has(0) && has(1), "{t:?}");
    }

    /// Two holes side by side: the inner motorcycles meet head-on halfway, and a later
    /// motorcycle stops on an earlier one's trace (no crossings).
    #[test]
    fn traces_meet_head_on_and_never_cross() {
        let mut b = vec![[0.0, 0.0], [8.0, 0.0], [8.0, 4.0], [0.0, 4.0]];
        b.extend(circle([2.0, 2.0], 1.0, 32, false));
        b.extend(circle([6.0, 2.5], 1.0, 32, false));
        let t = traces(&b, &[0..4, 4..36, 36..68], [1.0, 1.0], 0.0);
        // Hole 1's right extreme (3, 2) and hole 2's left extreme (5, 2.5) are on different
        // lines; each runs on until it meets the other hole or a trace.
        for (i, a) in t.iter().enumerate() {
            for c in t.iter().skip(i + 1) {
                if a.axis != c.axis {
                    // a on axis line a.at; c crosses it if c.at is strictly within a's span
                    // and a.at strictly within c's.
                    let cross = c.at > a.from + 1e-9 && c.at < a.to - 1e-9 && a.at > c.from + 1e-9 && a.at < c.to - 1e-9;
                    assert!(!cross, "{a:?} crosses {c:?}");
                }
            }
        }
        // Same-line pair: two holes at the same height meet halfway.
        let mut b = vec![[0.0, 0.0], [8.0, 0.0], [8.0, 4.0], [0.0, 4.0]];
        b.extend(circle([2.0, 2.0], 1.0, 32, false));
        b.extend(circle([6.0, 2.0], 1.0, 32, false));
        let t = traces(&b, &[0..4, 4..36, 36..68], [1.0, 1.0], 0.0);
        assert!(t.iter().any(|x| x.axis == 1 && (x.at - 2.0).abs() < 1e-12 && (x.from - 3.0).abs() < 1e-9 && (x.to - 4.0).abs() < 1e-9), "{t:?}");
        assert!(t.iter().any(|x| x.axis == 1 && (x.at - 2.0).abs() < 1e-12 && (x.from - 4.0).abs() < 1e-9 && (x.to - 5.0).abs() < 1e-9), "{t:?}");
        // Those two ended head-on with each other.
        let i = t.iter().position(|x| x.axis == 1 && (x.from - 3.0).abs() < 1e-9).unwrap_or(usize::MAX);
        let j = t.iter().position(|x| x.axis == 1 && (x.from - 4.0).abs() < 1e-9).unwrap_or(usize::MAX);
        assert_eq!(t.get(i).map(|x| x.end), Some(End::HeadOn(j)), "{t:?}");
        assert_eq!(t.get(j).map(|x| x.end), Some(End::HeadOn(i)), "{t:?}");
    }
