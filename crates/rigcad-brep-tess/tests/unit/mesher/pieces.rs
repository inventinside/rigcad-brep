    use super::*;

    fn area(all: &[[f64; 2]], ring: &Ring<u32>) -> f64 {
        ring.iter().map(|&k| all[k as usize]).collect::<Ring<_>>().signed_area()
    }

    #[test]
    fn a_smaller_patch_cannot_host_a_hole() {
        let points = [
            [1., 1.], [1., 3.], [3., 3.], [3., 1.], // clockwise hole, area 4
            [0.5, 0.5], [1.5, 0.5], [1.5, 1.5], [0.5, 1.5], // area 1, contains first point only
            [0., 0.], [4., 0.], [4., 4.], [0., 4.], // true host, area 16
        ];
        let pos = |k: u32| points.get(k as usize).copied();
        let hole = Ring::new(vec![0, 1, 2, 3]);
        let pieces = [
            Piece { ring: Ring::new(vec![4, 5, 6, 7]), holes: vec![] },
            Piece { ring: Ring::new(vec![8, 9, 10, 11]), holes: vec![] },
        ];
        assert_eq!(enclosing_piece(&pieces, &hole, &pos), Some(1));
        assert_eq!(enclosing_piece(&pieces[..1], &hole, &pos), None);
    }

    /// A square cut by four segments meeting at its centre (one point inside the face, shared)
    /// gives four quarters covering it.
    #[test]
    fn a_cross_cuts_a_square_into_four() {
        let b = vec![[0.0, 0.0], [1.0, 0.0], [2.0, 0.0], [2.0, 1.0], [2.0, 2.0], [1.0, 2.0], [0.0, 2.0], [0.0, 1.0]];
        let loops = [std::ops::Range { start: 0, end: 8 }];
        let c = End::Point([1.0, 1.0]);
        let segs = [
            Segment { a: End::Node(1), b: c, count: None },
            Segment { a: End::Node(3), b: c, count: None },
            Segment { a: End::Node(5), b: c, count: None },
            Segment { a: End::Node(7), b: c, count: None },
        ];
        let Some((cut_uv, pieces)) = cut(&b, &loops, &segs, [1.0, 1.0], &|_, _, _, _| vec![0.5]) else { panic!("cuts") };
        assert_eq!(pieces.len(), 4);
        let mut all = b.clone();
        all.extend(cut_uv);
        let total: f64 = pieces.iter().map(|p| area(&all, &p.ring)).sum();
        assert!((total - 4.0).abs() < 1e-12, "{total}");
    }

    /// A segment ending on another (a T-node) splits it there: three patches.
    #[test]
    fn a_t_node_splits_the_segment_it_lands_on() {
        let b = vec![[0.0, 0.0], [1.0, 0.0], [2.0, 0.0], [2.0, 1.0], [2.0, 2.0], [0.0, 2.0], [0.0, 1.0]];
        let loops = [std::ops::Range { start: 0, end: 7 }];
        let segs = [Segment { a: End::Node(6), b: End::Node(3), count: None }, Segment { a: End::Node(1), b: End::On(0, [1.0, 1.0]), count: None }];
        let Some((cut_uv, pieces)) = cut(&b, &loops, &segs, [1.0, 1.0], &|_, _, _, _| Vec::new()) else { panic!("cuts") };
        assert_eq!(pieces.len(), 3, "{pieces:?}");
        let mut all = b.clone();
        all.extend(cut_uv);
        let total: f64 = pieces.iter().map(|p| area(&all, &p.ring)).sum();
        assert!((total - 4.0).abs() < 1e-12, "{total}");
    }

    #[test]
    fn no_segments_no_cut() {
        let b = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        assert!(cut(&b, &[std::ops::Range { start: 0, end: 4 }], &[], [1.0, 1.0], &|_, _, _, _| Vec::new()).is_none());
    }
