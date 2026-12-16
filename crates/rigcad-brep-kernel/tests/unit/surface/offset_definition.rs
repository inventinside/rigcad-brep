    use super::*;
    use crate::kernel::KernelOptions;
    use crate::nurbs::math::{CPoint, NOW};
    use crate::offset::construction::sheets::certified_offset;
    use crate::surface::procedural_blend::convert::{
        definition_surface, face_definition, offset_record_bound, surface_of, surface_record,
    };
    use crate::surface::procedural_blend::record::FaceDefinition;

    /// The quadratic Bezier `(-10, 0), (0, 10), (10, 0)` in xy extruded 20 along z.
    fn parabola() -> Nurb {
        let net = [(-10.0, 0.0), (0.0, 10.0), (10.0, 0.0)]
            .iter()
            .map(|&(x, y)| vec![CPoint::new(x, y, 0.0, NOW), CPoint::new(x, y, 20.0, NOW)])
            .collect();
        Nurb::new(
            net,
            2,
            1,
            vec![0., 0., 0., 1., 1., 1.],
            vec![0., 0., 1., 1.],
        )
        .unwrap()
    }

    /// The parabola's certified offset by 2, wrapped with its definition, and its bound.
    fn sheet(k: &Kernel) -> (Surface, f64) {
        let base = parabola();
        let made = certified_offset(k, &base, 2.0, 1e-6).unwrap();
        let base = Surface::from(BSplineSurface::from_nurb(base, false));
        let net = BSplineSurface::from_nurb(made.surface.clone(), false);
        let bound = sheet_bound(k, &base, &net, 2.0).unwrap();
        let s = certified_sheet_surface(made.surface, base, 2.0, bound).unwrap();
        (s, bound)
    }

    /// 35 parameters off any grid the certificate used: the largest `|net - definition|`.
    fn worst(k: &Kernel, s: &Surface) -> f64 {
        let def = s.offset_definition().unwrap();
        let mut most = 0.0_f64;
        for i in 0..35 {
            let t = f64::from(i);
            let uv = Point2::new((0.0137 + t * 0.0281) % 1.0, (0.311 + t * 0.6180) % 1.0);
            let net = s.evaluate(k, uv, 0, 0, EvaluateFlags::default()).unwrap()[0][0];
            let on = def.evaluate_definition(k, uv).unwrap();
            most = most.max((net - on).length());
        }
        most
    }

    /// The net as a reader builds it from the face's stored numbers, and the definition the
    /// writer records for `s`.
    fn written(k: &Kernel, s: &Surface) -> (FaceDefinition, Surface) {
        let SurfaceKind::BSpline(net) = s.kind() else {
            panic!("a certified sheet is a B-spline net");
        };
        let rec = face_definition(k, s)
            .unwrap()
            .expect("a certified sheet's definition is recorded");
        let json = serde_json::to_string(&rec).unwrap();
        let rec = serde_json::from_str(&json).unwrap();
        (
            rec,
            Surface::from(surface_of(&surface_record(net).unwrap()).unwrap()),
        )
    }

    #[test]
    fn a_certified_sheet_keeps_its_offset_definition() {
        let k = Kernel::new(&KernelOptions::default());
        let (s, bound) = sheet(&k);
        assert!(bound > 0.0);
        assert_eq!(s.certified_bound(), bound);
        assert!(s.procedural_definition().is_some());
        assert!(s.procedural_blend().is_none());
        let e = worst(&k, &s);
        assert!(e <= bound, "{e} past {bound}");
        // the definition is the offset: 2 from the base along its normal
        let def = s.offset_definition().unwrap();
        let uv = Point2::new(0.5, 0.5);
        let p = def
            .base()
            .evaluate(&k, uv, 0, 0, EvaluateFlags::default())
            .unwrap()[0][0];
        let q = def.evaluate_definition(&k, uv).unwrap();
        assert!(((q - p).length() - 2.0).abs() < 1e-12);
    }

    #[test]
    fn a_read_sheet_is_certified_again_and_a_moved_one_is_refused() {
        let k = Kernel::new(&KernelOptions::default());
        let (s, bound) = sheet(&k);
        let (rec, net) = written(&k, &s);
        let read = definition_surface(&k, &rec, &net).unwrap().unwrap();
        assert_eq!(read.certified_bound(), bound);
        assert!(worst(&k, &read) <= bound);
        // one control point moved by 1e-3 is past the bound: refused, not kept
        let SurfaceKind::BSpline(net_nurb) = net.kind() else {
            panic!("a B-spline net");
        };
        let mut moved = surface_record(net_nurb).unwrap();
        moved.points[0][2] += 1e-3;
        let moved = Surface::from(surface_of(&moved).unwrap());
        let FaceDefinition::Offset(stored) = &rec else {
            panic!("an offset");
        };
        let bound = stored.bound;
        assert!(
            matches!(definition_surface(&k, &rec, &moved), Ok(Err(eps)) if eps > bound),
            "a moved net is not certified within the stored bound"
        );
        // the distance changed by 1e-3: refused too
        let mut shifted = rec.clone();
        if let FaceDefinition::Offset(o) = &mut shifted {
            o.distance += 1e-3;
        }
        assert!(
            matches!(definition_surface(&k, &shifted, &net), Ok(Err(eps)) if eps > bound),
            "a changed distance is not certified within the stored bound"
        );
    }

    /// A base with an interior knot at 1/3 and the sheet reversed in u (map `a = 1, b = -1`): the
    /// writer proves the bound from the reversed net and map it writes, and the reader proves the
    /// same, so the sheet goes round.
    #[test]
    fn a_reversed_sheet_on_a_base_knotted_at_a_third_goes_round() {
        use crate::nurbs::b_spline_surface::p1::SurfParamType;
        use crate::nurbs::srf_basic::Direction;
        use crate::nurbs::srf_tool::p1::insert_knot;
        let k = Kernel::new(&KernelOptions::default());
        let base = insert_knot(&parabola(), 1.0 / 3.0, 1, Direction::U).unwrap();
        let made = certified_offset(&k, &base, 2.0, 1e-6).unwrap();
        let base = Surface::from(BSplineSurface::from_nurb(base, false));
        let net = BSplineSurface::from_nurb(made.surface.clone(), false);
        let bound = sheet_bound(&k, &base, &net, 2.0).unwrap();
        let mut s = certified_sheet_surface(made.surface, base, 2.0, bound).unwrap();
        s.reverse(&k, SurfParamType::U).unwrap();
        let (rec, net) = written(&k, &s);
        let FaceDefinition::Offset(stored) = &rec else {
            panic!("an offset");
        };
        assert_eq!(stored.map.b[0], -1.0);
        let read = definition_surface(&k, &rec, &net).unwrap().unwrap();
        assert_eq!(read.certified_bound(), stored.bound);
        assert!(worst(&k, &read) <= stored.bound);
    }

    #[test]
    fn the_definition_follows_a_motion_and_a_uniform_scale() {
        let k = Kernel::new(&KernelOptions::default());
        let (mut s, bound) = sheet(&k);
        let c = core::f64::consts::FRAC_1_SQRT_2;
        let place = Axis2Placement::new(
            Point3::new(3.0, -4.0, 5.0),
            Vec3::new(c, c, 0.0),
            Vec3::new(-c, c, 0.0),
        );
        s.transform(&k, &place, Some(Vec3::new(2.0, 2.0, 2.0)))
            .unwrap();
        let def = s.offset_definition().unwrap();
        assert_eq!(def.distance(), 4.0);
        let b = s.certified_bound();
        assert!(b >= 2.0 * bound, "{b} vs {bound}");
        let e = worst(&k, &s);
        assert!(e <= b, "{e} past {b}");
    }

    #[test]
    fn a_non_uniform_scale_drops_the_definition() {
        let k = Kernel::new(&KernelOptions::default());
        let (mut s, _) = sheet(&k);
        s.transform(
            &k,
            &Axis2Placement::IDENTITY,
            Some(Vec3::new(1.0, 2.0, 1.0)),
        )
        .unwrap();
        assert!(s.offset_definition().is_none());
        assert_eq!(s.certified_bound(), 0.0);
    }

    #[test]
    fn an_offset_by_zero_is_refused_when_read() {
        let k = Kernel::new(&KernelOptions::default());
        let (s, _) = sheet(&k);
        let (mut rec, net) = written(&k, &s);
        if let FaceDefinition::Offset(o) = &mut rec {
            o.distance = 0.0;
        }
        assert!(definition_surface(&k, &rec, &net).is_err());
    }

    /// The sheet's net with every control point's weight set to `w` (`w = 1`: the same points, stored
    /// rational; else the homogeneous points scaled by `w`).
    fn weighted(k: &Kernel, s: &Surface, w: f64) -> (FaceDefinition, Surface) {
        let (rec, net) = written(k, s);
        let SurfaceKind::BSpline(net_nurb) = net.kind() else {
            panic!("a B-spline net");
        };
        let g = net_nurb.gw_nurb().unwrap();
        let rows: Vec<Vec<CPoint>> = g
            .cpts()
            .iter()
            .map(|r| {
                r.iter()
                    .map(|p| CPoint::new(w * p.x, w * p.y, w * p.z, w))
                    .collect()
            })
            .collect();
        let (du, dv) = g.degrees();
        let rational = Nurb::new(rows, du, dv, g.u_knots().to_vec(), g.v_knots().to_vec()).unwrap();
        assert!(rational.is_rational());
        (
            rec,
            Surface::from(BSplineSurface::from_nurb(rational, false)),
        )
    }

    /// A net with a weight other than one is refused by the certificate for its own reason, passed
    /// on typed, not reported as a bound it misses.
    #[test]
    fn a_net_with_a_weight_other_than_one_is_refused_for_its_reason() {
        let k = Kernel::new(&KernelOptions::default());
        let (s, _) = sheet(&k);
        let (rec, net) = weighted(&k, &s, 2.0);
        let error = definition_surface(&k, &rec, &net).unwrap_err().to_string();
        assert!(
            error.contains("a net is a polynomial spline, not rational"),
            "{error}"
        );
    }

    /// A net stored with every weight exactly one is the polynomial net: it is certified, and
    /// reads back with the definition it was written with.
    #[test]
    fn a_net_with_every_weight_one_is_certified_as_the_polynomial_it_is() {
        let k = Kernel::new(&KernelOptions::default());
        let (s, bound) = sheet(&k);
        let (rec, unit) = weighted(&k, &s, 1.0);
        let read = definition_surface(&k, &rec, &unit)
            .unwrap()
            .unwrap_or_else(|proved| panic!("proved {proved} past {bound}"));
        assert_eq!(read.certified_bound(), bound);
        let definition = read.offset_definition().expect("the definition is kept");
        assert_eq!(definition.distance, 2.0);
    }

    /// #24991: a sheet moved by a rigid motion (here translated 10 000 along x) is proved again
    /// for its moved numbers. The move rounds every number, so the reader's proof of the moved
    /// numbers is not the unmoved one: here it comes out about 2e-12 above it, and the unmoved
    /// bound, kept as it was, is refused by the reader. A moved record stores the reader's proof
    /// of its moved numbers ([`offset_record_bound`]), as the kernel's writer does: a reader on a
    /// kernel of its own proves the same, bit for bit, and takes the face.
    #[test]
    fn a_moved_sheet_stores_its_readers_proof_of_the_moved_numbers() {
        let k = Kernel::new(&KernelOptions::default());
        let (s, bound) = sheet(&k);
        let mut moved = s.clone();
        let shift = Axis2Placement::new(
            Point3::new(10_000.0, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        );
        moved.transform(&k, &shift, None).unwrap();
        let (rec, net) = written(&k, &moved);
        let FaceDefinition::Offset(stored) = &rec else {
            panic!("an offset");
        };
        let SurfaceKind::BSpline(nurb) = net.kind() else {
            panic!("a B-spline net");
        };
        let numbers = surface_record(nurb).unwrap();
        // the writer's bound is the one a record moved outside the kernel stores
        assert_eq!(
            offset_record_bound(&k, stored, &numbers).unwrap().to_bits(),
            stored.bound.to_bits()
        );
        // a reader on a kernel of its own (nothing remembered) proves it again, bit for bit
        let fresh = Kernel::new(&KernelOptions::default());
        assert_eq!(
            offset_record_bound(&fresh, stored, &numbers)
                .unwrap()
                .to_bits(),
            stored.bound.to_bits()
        );
        let read = definition_surface(&fresh, &rec, &net).unwrap().unwrap();
        assert_eq!(read.certified_bound(), stored.bound);
        // the moved numbers prove above the unmoved bound: kept as it was, it is refused
        assert!(stored.bound > bound, "{} vs {bound}", stored.bound);
        let mut kept = rec.clone();
        if let FaceDefinition::Offset(o) = &mut kept {
            o.bound = bound;
        }
        assert!(
            matches!(definition_surface(&fresh, &kept, &net), Ok(Err(eps)) if eps == stored.bound),
            "the unmoved bound is refused for the moved numbers"
        );
    }
