    use super::{mixed_saddle_plan, MixedSaddlePlan};
    use crate::kernel::{Kernel, KernelOptions};
    use crate::math::Point3;
    use crate::primitive::api_primitives::create_box;
    use crate::topology::edge;

    #[test]
    fn all_convex_box_corner_is_not_applicable() {
        let mut k = Kernel::new(&KernelOptions::default());
        let mut b = create_box(&mut k, Point3::new(0.0, 0.0, 0.0), 10.0, 10.0, 10.0).unwrap();
        let v0 = b.vertex_list()[0];
        let inc = crate::topology::vertex::edges(&b, v0, None).unwrap();
        assert_eq!(inc.len(), 3);
        let plan = mixed_saddle_plan(&k, &mut b, &inc, &[2.0, 2.0, 2.0]).unwrap();
        assert!(matches!(plan, MixedSaddlePlan::NotApplicable));
    }

    #[test]
    fn fewer_than_three_edges_or_mismatched_sizes_is_not_applicable() {
        let mut k = Kernel::new(&KernelOptions::default());
        let mut b = create_box(&mut k, Point3::new(0.0, 0.0, 0.0), 10.0, 10.0, 10.0).unwrap();
        let edges = b.edge_list().to_vec();
        let two = [edges[0], edges[1]];
        assert!(matches!(
            mixed_saddle_plan(&k, &mut b, &two, &[1.0, 1.0]).unwrap(),
            MixedSaddlePlan::NotApplicable
        ));
        let three = [edges[0], edges[1], edges[2]];
        assert!(matches!(
            mixed_saddle_plan(&k, &mut b, &three, &[1.0, 1.0]).unwrap(),
            MixedSaddlePlan::NotApplicable
        ));
        assert!(edge::start_end_vertices(&b, edges[0]).unwrap().0.is_some());
    }
