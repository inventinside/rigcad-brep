    use super::*;
    use crate::surface::plane::Plane;
    use crate::topology::Face;

    fn line(a: Point3, b: Point3) -> Curve {
        Curve::from(BSplineCurve::create_line_segment(3, a, b).unwrap())
    }

    /// A B-rep with one vertex, one edge (a line from the origin to (2, 0, 0)) and one
    /// face on the plane z = 1.
    fn brep() -> (Brep, VertexId, EdgeId, FaceId) {
        let mut b = Brep::new();
        let v = b.add_vertex(Point3::new(1.0, 2.0, 3.0)).unwrap();
        let e = b.add_edge(v, v).unwrap();
        b.edge_mut(e).unwrap().curve =
            Some(line(Point3::new(0.0, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0)));
        let s = b.add_shell().unwrap();
        let f = b.add_face_record(Face::new(s)).unwrap();
        b.face_mut(f).unwrap().surface = Some(Surface::from(Plane::from_normal(
            Point3::new(0.0, 0.0, 1.0),
            Vec3::new(0.0, 0.0, 1.0),
        )));
        (b, v, e, f)
    }

    /// A region key that is no region of the notifying B-rep stays unresolved
    /// (the documented gap of [`BrepRegions`]); a region of the B-rep resolves.
    #[test]
    fn brep_regions_lookup_defers_foreign_key() {
        use crate::topology::loopuse::notify_ref;
        use shell::RegionLookup;
        let (b, _, _, _) = brep();
        let key_of = |e: EntityRef| notify_ref(e);
        let lookup = BrepRegions {
            b: &b,
            key_of: &key_of,
        };
        for (id, _) in b.regions().iter() {
            let k = notify_ref(EntityRef::Region(id)).key;
            assert!(lookup.resolve_region(k).is_ok());
        }
        let foreign = notify_ref(EntityRef::Region(RegionId::from_index(99))).key;
        assert!(matches!(
            lookup.resolve_region(foreign),
            Err(SolidError::Unported {
                unit: "topology.shell",
                ..
            })
        ));
    }

    /// The region keys of a [`RegionNotifyState`] are arena identities: the heal path's
    /// tracker (`entity_of_notify_key`, the inverse of `notify_ref`) decodes a split's
    /// regions back to themselves for every index (a bare index decoded region `r >= 1`
    /// as `Brep(r - 1)`), and rejects the record-less key of any other entity.
    #[test]
    fn region_only_keys_decode_as_the_tracker_reads_them() {
        use crate::topology::loopuse::{entity_of_notify_key, notify_ref};
        use crate::topology::RegionId;
        for i in [0, 1, 2, 7, u32::MAX] {
            let r = EntityRef::Region(RegionId::from_index(i));
            let key = region_only_key(r);
            assert_eq!(key, notify_ref(r));
            assert_eq!(entity_of_notify_key(key.key), Some(r));
        }
        let other = region_only_key(EntityRef::Face(FaceId::from_index(1)));
        assert_eq!(entity_of_notify_key(other.key), None);
        let mut b = Brep::new();
        let r0 = b
            .add_region_record(crate::topology::Region::default())
            .unwrap();
        let r1 = b
            .add_region_record(crate::topology::Region::default())
            .unwrap();
        let state = RegionNotifyState::new(&b);
        for r in [r0, r1] {
            let key = region_only_key(EntityRef::Region(r)).key;
            assert!(state.records.contains_key(&key));
            assert_eq!(entity_of_notify_key(key), Some(EntityRef::Region(r)));
        }
    }

    /// `MakeEdgeTopology` between two shell vertices deletes the end vertex shell
    /// (`delete pEndShell`) and both shell vertex uses (`delete pVU`): the region keeps
    /// one wire shell and the arenas no orphan (the edge's two vertex uses remain).
    /// Mating a lamina edge with editing off is an `SM_ERR` that says so.
    #[test]
    fn mating_without_editing_is_a_typed_failure() {
        let k = Kernel::default();
        let (mut b, _, e, f) = brep();
        let mating = b.face(f).unwrap().surface.clone().unwrap();
        let mut state = ArenaNotifyState::new(&b);
        let mut env = state.env(None);
        let err =
            mate_lamina_edge_to_surface(&k, &mut b, &mut env, e, &mating, 1.0, 1.0).unwrap_err();
        assert_eq!(err.upstream_status(), Some(SM_ERR));
        assert_eq!(err.operation(), OP);
        assert_eq!(
            err.topology_failure(),
            Some(&TopologyFailure::EditingDisabled)
        );
    }

    #[test]
    fn edge_between_shell_vertices_deletes_the_merged_shell() {
        let mut k = Kernel::default();
        let mut b = Brep::new_with_infinite_region().unwrap();
        let (_, v1) = make_shell_vertex_topology(&mut b, None).unwrap();
        let (end_shell, v2) = make_shell_vertex_topology(&mut b, None).unwrap();
        assert_eq!(b.shells().len(), 2);
        let mut state = ArenaNotifyState::new(&b);
        let mut env = state.env(None);
        make_edge_topology(&mut k, &mut b, None, v1, v2, &mut env).unwrap();
        assert_eq!(b.shells().len(), 1);
        assert!(b.shell(end_shell).is_err());
        let region = b.infinite_region().unwrap();
        assert_eq!(b.region(region).unwrap().shells.len(), 1);
        assert_eq!(b.vertexuses().len(), 2);
    }

    fn solution(objects: &[CacheObject], params: &[f64]) -> Solution<CacheObject> {
        let mut s = Solution::new();
        for (i, o) in objects.iter().enumerate() {
            s.objects[i] = Some(*o);
        }
        s.num_objects = objects.len();
        for (i, p) in params.iter().enumerate() {
            s.start.parameters[i] = *p;
        }
        s
    }

    #[test]
    fn point_from_solution_walks_the_parameters() {
        let (b, v, e, f) = brep();
        // edge (1 parameter), face (2), vertex (0), curve (1)
        let objs = [
            CacheObject::Edge(e),
            CacheObject::Face(f),
            CacheObject::Vertex(v),
            CacheObject::Curve(e),
        ];
        let s = solution(&objs, &[0.25, 0.5, 0.75, 1.0]);
        let edge = b.edge(e).unwrap().curve.as_ref().unwrap();
        assert_eq!(
            point_from_solution(&Kernel::default(), &b, &s, 0).unwrap(),
            edge.evaluate_point(&Kernel::default(), 0.25).unwrap()
        );
        let plane = b.face(f).unwrap().surface.as_ref().unwrap();
        assert_eq!(
            point_from_solution(&Kernel::default(), &b, &s, 1).unwrap(),
            plane
                .evaluate_point(&Kernel::default(), Point2::new(0.5, 0.75))
                .unwrap()
        );
        assert_eq!(
            point_from_solution(&Kernel::default(), &b, &s, 2).unwrap(),
            Point3::new(1.0, 2.0, 3.0)
        );
        assert_eq!(
            point_from_solution(&Kernel::default(), &b, &s, 3).unwrap(),
            edge.evaluate_point(&Kernel::default(), 1.0).unwrap()
        );
    }

    #[test]
    fn point_from_solution_odd_objects() {
        let (b, _, _, f) = brep();
        // a surface object is no curve, edge, vertex or face: SE(SM_ERR), the origin
        let s = solution(&[CacheObject::Surface(f)], &[]);
        assert_eq!(
            point_from_solution(&Kernel::default(), &b, &s, 0).unwrap(),
            Point3::new(0.0, 0.0, 0.0)
        );
        // a null object is dereferenced upstream
        let s = solution(&[], &[]);
        assert!(matches!(
            point_from_solution(&Kernel::default(), &b, &s, 0),
            Err(SolidError::InvalidInput { .. })
        ));
    }

    #[test]
    fn check_and_fix_without_edge_uses() {
        let (mut b, ..) = brep();
        let k = Kernel::default();
        check_and_fix_uv_trim_curves(&k, &mut b).unwrap();
    }

    #[test]
    fn notify_without_cache_only_propagates() {
        let (b, _, e, _) = brep();
        let mut records = crate::topology::topology::NotifyRecords::new();
        let mut attrs = AttributeStore::default();
        let key_of = |x: EntityRef| ObjectRef {
            type_code: 0,
            key: ObjectKey(match x {
                EntityRef::Edge(e) => u64::from(e.index()) + 1,
                _ => 0,
            }),
        };
        let mut env = NotifyEnv {
            records: &mut records,
            attributes: &mut attrs,
            context: None,
            key_of: &key_of,
        };
        for op in [
            NotifyOperation::AddToBrep,
            NotifyOperation::RmFromBrep,
            NotifyOperation::PreEdit,
            NotifyOperation::Destruction,
        ] {
            notify(
                &b,
                &mut env,
                None,
                op,
                [Some(NotifyArg::Entity(EntityRef::Edge(e))), None, None],
            )
            .unwrap();
        }
    }

    /// A review case on #26759: a face added to a built cache through the notification
    /// path (`AddToBrep`) with a surface that keeps a procedural definition clears the
    /// surface tree's `surface_boxes_exact`, which the build set for a box of planes; a
    /// plain face added the same way leaves it set.
    #[test]
    fn a_procedural_face_added_to_a_cache_clears_its_exact_surface_boxes() {
        use crate::math::Vec3;
        use crate::nurbs::b_spline_curve::BSplineCurve;
        use crate::nurbs::b_spline_surface::BSplineSurface;
        use crate::primitive::api_primitives::create_box;
        use crate::surface::procedural_sweep::{ProceduralSweep, ScrewMotion};
        use crate::surface::surface::Surface;
        use crate::topology::loopuse::notify_ref;

        let mut k = Kernel::default();
        let mut b = create_box(&mut k, Point3::ZERO, 10.0, 10.0, 10.0).unwrap();
        let keys = |o: CacheObject| caller_cache_key(&notify_ref, o);
        let mut cache =
            Some(brep_cache::make_brep_cache(&k, CacheSource::Brep(&b), &keys).unwrap());
        let exact = |c: &Option<BrepCache>| {
            c.as_ref()
                .and_then(BrepCache::surface_tree)
                .unwrap()
                .surface_boxes_exact()
        };
        assert!(exact(&cache), "a box of planes vouches for its boxes");

        let faces = crate::topology::brep::faces(&b, None).unwrap();
        let mut records = crate::topology::topology::NotifyRecords::new();
        let mut attrs = AttributeStore::default();
        let add = |b: &Brep, cache: &mut Option<BrepCache>, records: &mut _, attrs: &mut _, f| {
            let mut env = NotifyEnv {
                records,
                attributes: attrs,
                context: None,
                key_of: &notify_ref,
            };
            let mut slot = BrepCacheSlot { kernel: &k, cache };
            notify(
                b,
                &mut env,
                Some(&mut slot),
                NotifyOperation::AddToBrep,
                [Some(NotifyArg::Entity(EntityRef::Face(f))), None, None],
            )
            .unwrap();
        };
        // a plain face joins: still exact
        add(&b, &mut cache, &mut records, &mut attrs, faces[0]);
        assert!(exact(&cache), "a plane joined");

        // a face whose surface keeps a swept definition joins
        let mut swept = Surface::from(
            BSplineSurface::create_bilinear_surface(
                Vec3::new(0.0, 0.0, 0.0),
                Vec3::new(10.0, 0.0, 0.0),
                Vec3::new(0.0, 10.0, 0.0),
                Vec3::new(10.0, 10.0, 0.0),
            )
            .unwrap(),
        );
        let line = BSplineCurve::create_line_segment(
            3,
            Vec3::new(0.0, 0.0, 0.0),
            Vec3::new(10.0, 0.0, 1.0),
        )
        .unwrap();
        let motion = ScrewMotion::new(Vec3::ZERO, Vec3::Z, 1.5, None).unwrap();
        swept.set_sweep_definition(
            ProceduralSweep::create(&line, motion, &[0.0, 0.5, 1.0], &[0.25, 0.25]).unwrap(),
        );
        b.face_mut(faces[1]).unwrap().surface = Some(swept);
        add(&b, &mut cache, &mut records, &mut attrs, faces[1]);
        assert!(!exact(&cache), "a swept face joined");
    }

    /// The bytes of the upstream test file `name`.
    fn test_file(name: &str) -> Vec<u8> {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../upstream/TestFiles/pt_TestFiles")
            .join(name);
        std::fs::read(path).unwrap()
    }

    /// B-rep file `name` as a read leaves it.
    fn read_brep_file(k: &mut Kernel, name: &str) -> Brep {
        use crate::topology::database_io::FileType;
        use crate::topology::loopuse::notify_ref;
        use crate::topology::topology::NotifyRecords;
        let mut b = Brep::new_with_infinite_region().unwrap();
        let mut records = NotifyRecords::new();
        let mut attributes = AttributeStore::default();
        let mut env = crate::topology::brep::p10::TopologyEnv {
            all_attributes: &[],
            attributes: &mut attributes,
            key_of: &notify_ref,
            records: &mut records,
            next_key: 1 << 50,
        };
        let bytes = test_file(name);
        crate::topology::brep::p7::read_from_file(
            k,
            &mut b,
            bytes,
            FileType::Ascii,
            false,
            &mut env,
        )
        .unwrap();
        b
    }

    /// The B-reps of part file `name` as a read leaves them.
    fn read_part_file(k: &mut Kernel, name: &str) -> Vec<Brep> {
        use crate::topology::database_io::FileType;
        use crate::topology::loopuse::notify_ref;
        use crate::topology::topology::NotifyRecords;
        let mut records = NotifyRecords::new();
        let mut attributes = AttributeStore::default();
        let key_of = |_: usize, e: EntityRef| notify_ref(e);
        let mut env = crate::topology::part_file::PartEnv {
            attributes: &mut attributes,
            key_of: &key_of,
            records: &mut records,
            next_key: 1 << 50,
        };
        crate::topology::part_file::read_part_from_file(
            k,
            test_file(name),
            FileType::Ascii,
            &mut env,
        )
        .unwrap()
        .breps
    }

    /// The bound [`trim_distance_bound`] proves on how far edge use `eu`'s own trim's image
    /// runs from its edge, closed on the distance (`accept` 0), plus the net's own bound;
    /// `None` without a trim, infinite when it is not enclosed.
    ///
    /// [`trim_distance_bound`]: crate::query::curve_surface_gap::polynomial_pieces::trim_distance_bound
    fn proved_distance(k: &Kernel, b: &Brep, eu: EdgeuseId) -> Option<f64> {
        use crate::query::curve_surface_gap::polynomial_pieces::trim_distance_bound;
        let trim = eu1::uv_trim_curve_pointer(b, eu).unwrap()?;
        let e = eu1::edge(b, eu).unwrap().unwrap();
        let f = eu1::face(b, eu).unwrap().unwrap();
        let s = face2::surface(b, f).unwrap().unwrap();
        let c = edge::curve(b, e).unwrap().unwrap();
        let tol = edge::tolerance(b, e).unwrap();
        let i = edge::interval(b, e).unwrap();
        let own = trim.natural_interval();
        let net = s.procedural_definition().map_or(0.0, |d| d.bound());
        Some(match (nurb_form(c).unwrap(), nurb_form(trim).unwrap()) {
            (Some(c), Some(w)) => trim_distance_bound(
                k,
                &c,
                [i.min(), i.max()],
                &w,
                [own.min(), own.max()],
                s,
                tol / 1000.0,
                0.0,
            )
            .unwrap()
            .map_or(f64::INFINITY, |g| g + net),
            _ => f64::INFINITY,
        })
    }

    /// The largest distance, over `n + 1` points of edge use `eu`'s own trim's image, to the
    /// nearest of 4097 points of its edge refined by golden-section search: a check that
    /// can disprove a bound (it is below the true distance up to the search), never prove
    /// one.
    fn sampled_distance(k: &Kernel, b: &Brep, eu: EdgeuseId, n: u32) -> f64 {
        let trim = eu1::uv_trim_curve_pointer(b, eu).unwrap().unwrap();
        let e = eu1::edge(b, eu).unwrap().unwrap();
        let f = eu1::face(b, eu).unwrap().unwrap();
        let s = face2::surface(b, f).unwrap().unwrap();
        let c = edge::curve(b, e).unwrap().unwrap();
        let i = edge::interval(b, e).unwrap();
        let own = trim.natural_interval();
        let at = |t: f64, p: Point3| c.evaluate_point(k, t).unwrap().distance(p);
        let mut worst = 0.0_f64;
        for j in 0..=n {
            let w = trim
                .evaluate_point(k, own.evaluate(f64::from(j) / f64::from(n)))
                .unwrap();
            let p = s.evaluate_point(k, Point2::new(w.x, w.y)).unwrap();
            let grid = 4096;
            let (mut best, mut at_best) = (f64::INFINITY, 0);
            for g in 0..=grid {
                let d = at(i.evaluate(f64::from(g) / f64::from(grid)), p);
                if d < best {
                    (best, at_best) = (d, g);
                }
            }
            let (mut lo, mut hi) = (
                i.evaluate(f64::from(at_best.max(1) - 1) / f64::from(grid)),
                i.evaluate(f64::from((at_best + 1).min(grid)) / f64::from(grid)),
            );
            for _ in 0..80 {
                let m1 = lo + (hi - lo) * 0.381_966;
                let m2 = hi - (hi - lo) * 0.381_966;
                if at(m1, p) < at(m2, p) {
                    hi = m2;
                } else {
                    lo = m1;
                }
            }
            worst = worst.max(best.min(at(0.5 * (lo + hi), p)));
        }
        worst
    }

    /// Every UV trim curve a read keeps lies within its edge's tolerance of the edge, the
    /// tolerance raised where the cover proved a trim farther. `Defeature/LShape_I.smb`'s
    /// trims of edge uses 242 and 246 lie on their edges (4.5e-14 off) with another
    /// parameterisation (1.1e-5 apart at equal parameters, over the tolerance of 1e-5):
    /// their edges keep that tolerance. Each proved bound is checked against a dense sample
    /// of the distance, which could disprove it.
    #[test]
    fn every_kept_trim_is_within_its_edge_tolerance() {
        let mut k = Kernel::default();
        let b = read_brep_file(&mut k, "Defeature/LShape_I.smb");
        let mut kept = 0;
        let mut failures = Vec::new();
        for eu in edgeuses(&b, None).unwrap() {
            let Some(bound) = proved_distance(&k, &b, eu) else {
                continue;
            };
            kept += 1;
            let e = eu1::edge(&b, eu).unwrap().unwrap();
            let tol = edge::tolerance(&b, e).unwrap();
            let sampled = sampled_distance(&k, &b, eu, 64);
            if !(bound <= tol && sampled <= bound) {
                failures.push(format!(
                    "eu {}: bound {bound:e} sampled {sampled:e} tolerance {tol:e}",
                    eu.index()
                ));
            }
        }
        assert!(kept > 0 && failures.is_empty(), "{kept}: {failures:#?}");
        for (eu, e) in [(242, 32), (246, 60)] {
            let eu = EdgeuseId::from_index(eu);
            let e = EdgeId::from_index(e);
            assert_eq!(eu1::edge(&b, eu).unwrap(), Some(e));
            assert_eq!(edge::tolerance(&b, e).unwrap(), 1e-5);
            assert!(sampled_distance(&k, &b, eu, 64) < 1e-12);
        }
    }

    /// `Solids/fillet_ts.smb`: the trim of edge use 58 leaves edge 29 by about 2.63e-5 between
    /// its ends (sampled), above the edge's tolerance in the file (1.86e-5), and the cover
    /// raises the tolerance to the proved distance, which the dense sample stays under. (The
    /// face keeps the file's B-spline surface, an exact copy of its analytic surface (WR-450,
    /// #18923), so the trim is measured on the surface it was written on; when the analytic
    /// surface replaced it, the same trim sat 2.14e-2 off.) Edge 27's
    /// trim lies on its edge with another parameterisation (3.1e-2 apart at equal
    /// parameters): its tolerance stays 1e-5.
    #[test]
    fn a_trim_off_its_edge_raises_the_tolerance_to_its_distance() {
        let mut k = Kernel::default();
        let b = read_brep_file(&mut k, "Solids/fillet_ts.smb");
        let (eu, e) = (EdgeuseId::from_index(58), EdgeId::from_index(29));
        assert_eq!(eu1::edge(&b, eu).unwrap(), Some(e));
        let tol = edge::tolerance(&b, e).unwrap();
        let sampled = sampled_distance(&k, &b, eu, 1024);
        let (before, after) = b.trim_cover_raises().edges[&e];
        assert_eq!(after.to_bits(), tol.to_bits());
        assert!(
            before < sampled && sampled <= tol,
            "{before:e} {sampled:e} {tol:e}"
        );
        assert!(tol <= sampled * 1.01, "{sampled:e} {tol:e}");
        let bound = proved_distance(&k, &b, eu).unwrap();
        assert!(
            sampled <= bound && bound <= tol,
            "{sampled:e} {bound:e} {tol:e}"
        );
        let (eu, e) = (EdgeuseId::from_index(54), EdgeId::from_index(27));
        assert_eq!(eu1::edge(&b, eu).unwrap(), Some(e));
        assert_eq!(edge::tolerance(&b, e).unwrap(), 1e-5);
        assert!(sampled_distance(&k, &b, eu, 256) < 1e-12);
    }

    /// `ss_plane_sph1.smp`'s sheet on the sphere about (10, 2, 2) of radius 2: a part file's
    /// read covers its kept trims as a B-rep file's does. Every kept trim is within its
    /// edge's tolerance ([`proved_distance`], checked by a dense sample).
    ///
    /// The face's area, enclosed, is then that of the region the edges' own 3D curves bound,
    /// `EDGES_AREA`, up to a strip along the loop as wide as the widest tolerance (with the
    /// curves' 1e-7 off the sphere added). The loop is no longer than `8 pi`: the cut circle
    /// on the sphere of radius 2 (at most a great circle, `4 pi`) and the seam, a meridian
    /// (at most `2 pi`), traversed twice.
    ///
    /// `EDGES_AREA` (25.144566844852648) was computed outside the kernel (review r1 of
    /// tangency-labs/solidcraft#19295): each edge's 3D curve (within 1e-7 of the sphere about
    /// (10, 2, 2) of radius 2) projected radially onto the sphere, and the region the
    /// projected loop bounds integrated by quadrature in the sphere's angles.
    #[test]
    fn the_plane_sphere_sheet_area_is_bounded_by_its_edges() {
        const EDGES_AREA: f64 = 25.144566844852648;
        let mut k = Kernel::default();
        let mut breps = read_part_file(&mut k, "ss_plane_sph1.smp");
        let b = breps.first_mut().unwrap();
        // (the sheet's sphere keeps the file's NURB, so its kept trims are the file's on
        // their own surface: each is within its edge's tolerance as read, proved below, and
        // the cover raises nothing)
        assert!(b.trim_cover_raises().edges.is_empty());
        let mut widest = 0.0_f64;
        let (mut failures, mut kept) = (Vec::new(), 0);
        for eu in edgeuses(b, None).unwrap() {
            let Some(bound) = proved_distance(&k, b, eu) else {
                continue;
            };
            kept += 1;
            let e = eu1::edge(b, eu).unwrap().unwrap();
            let tol = edge::tolerance(b, e).unwrap();
            let sampled = sampled_distance(&k, b, eu, 256);
            if !(bound <= tol && sampled <= bound) {
                failures.push(format!("eu {}: {bound:e} {sampled:e} {tol:e}", eu.index()));
            }
        }
        // (the sheet's eight edges each have one trimmed use: four B-spline trims, four lines)
        assert!(kept == 8 && failures.is_empty(), "{kept}: {failures:#?}");
        for (e, _) in b.edges().iter() {
            widest = widest.max(edge::tolerance(b, e).unwrap());
        }
        let faces: Vec<FaceId> = b.faces().iter().map(|(f, _)| f).collect();
        let area = crate::mass::enclosure::enclose_face_area_relative(&k, b, &faces, 1e-9).unwrap();
        let strip = 8.0 * PI * (widest + 1e-7);
        assert!(
            area.lo - strip <= EDGES_AREA && EDGES_AREA <= area.hi + strip,
            "[{}, {}] strip {strip:e}",
            area.lo,
            area.hi
        );
    }

    /// `Fillet/corner_box.smb` edge 13: the healer raised it to cover its edge/face gap,
    /// and the kept-trim cover raises it again (its trims run 3.2e-5 from it, sampled),
    /// recording the healer's value. The tolerance geometry is fitted at along the edge is
    /// the one the healer's tolerance gives, so the cover's raise does not loosen a fit;
    /// once the edge's tolerance moves off the raised value, the record no longer applies.
    #[test]
    fn a_cover_raise_does_not_loosen_the_fit() {
        use crate::topology::edgeuse::p3::fit_tolerance;
        let mut k = Kernel::default();
        let mut b = read_brep_file(&mut k, "Fillet/corner_box.smb");
        let e = p1::edges(&b, None).unwrap()[13];
        let raises = b.trim_cover_raises();
        let &(before, after) = raises.edges.get(&e).unwrap_or_else(|| panic!("{raises:?}"));
        assert_eq!(edge::tolerance(&b, e).unwrap(), after);
        assert!(before > 1.7e-5 && after > 3e-5, "{before:e} {after:e}");
        let sampled = edgeuses(&b, None)
            .unwrap()
            .into_iter()
            .filter(|&eu| eu1::edge(&b, eu).unwrap() == Some(e))
            .filter(|&eu| eu1::uv_trim_curve_pointer(&b, eu).unwrap().is_some())
            .map(|eu| sampled_distance(&k, &b, eu, 1024))
            .fold(0.0, f64::max);
        assert!(sampled > before && sampled <= after, "{sampled:e}");
        let fit = fit_tolerance(&k, &mut b, e).unwrap();
        // a copy carries the record, and fits along the copied edge as the source does
        let mut records = crate::topology::topology::NotifyRecords::new();
        let mut attrs = AttributeStore::default();
        let key_of = crate::topology::loopuse::notify_ref;
        let mut env = NotifyEnv {
            records: &mut records,
            attributes: &mut attrs,
            context: None,
            key_of: &key_of,
        };
        let mut copy =
            crate::topology::brep::p3::api_brep_copy(&mut k, &mut env, Some(&b), &key_of).unwrap();
        assert_eq!(
            copy.trim_cover_raises().edges.len(),
            b.trim_cover_raises().edges.len()
        );
        assert_eq!(
            copy.trim_cover_raises().vertices.len(),
            b.trim_cover_raises().vertices.len()
        );
        let copied: Vec<EdgeId> = copy
            .trim_cover_raises()
            .edges
            .iter()
            .filter(|(_, &r)| r == (before, after))
            .map(|(&c, _)| c)
            .collect();
        assert_eq!(copied.len(), 1, "{:?}", copy.trim_cover_raises());
        assert_eq!(fit_tolerance(&k, &mut copy, copied[0]).unwrap(), fit);
        b.edge_mut(e).unwrap().tolerance = before;
        assert_eq!(fit, fit_tolerance(&k, &mut b, e).unwrap());
        assert!(fit < before);
        b.edge_mut(e).unwrap().tolerance = after * 2.0;
        assert_eq!(fit_tolerance(&k, &mut b, e).unwrap(), after * 2.0);
    }

    /// A cancelled kernel stops the cover with the cancelled status, and it raises no
    /// tolerance: `Solids/fillet_ts.smb`'s edge 29, which the cover raises on a read, keeps
    /// its tolerance from the file.
    #[test]
    fn a_cancelled_cover_raises_nothing() {
        let mut k = Kernel::default();
        let mut b = read_brep_file(&mut k, "Solids/fillet_ts.smb");
        let e = EdgeId::from_index(29);
        let &(before, after) = b.trim_cover_raises().edges.get(&e).unwrap();
        assert!(after > before, "{before:e} {after:e}");
        b.edge_mut(e).unwrap().tolerance = before;
        let tolerances = |b: &Brep| -> Vec<u64> {
            let edges = p1::edges(b, None).unwrap().into_iter();
            let edges = edges.map(|e| edge::tolerance(b, e).unwrap().to_bits());
            let vertices = b.vertices().iter().map(|(_, r)| r.tolerance.to_bits());
            edges.chain(vertices).collect()
        };
        let held = tolerances(&b);
        let token = crate::kernel::CancelToken::default();
        token.cancel();
        let cancelled = Kernel {
            cancel: Some(token),
            ..Kernel::default()
        };
        let stopped = cover_kept_uv_trim_curves(&cancelled, &mut b, true);
        assert!(
            matches!(&stopped, Err(err) if err.is_cancelled()),
            "{stopped:?}"
        );
        assert_eq!(tolerances(&b), held);
        // (not cancelled, the same cover raises the edge again)
        cover_kept_uv_trim_curves(&k, &mut b, true).unwrap();
        assert_eq!(edge::tolerance(&b, e).unwrap(), after);
    }
