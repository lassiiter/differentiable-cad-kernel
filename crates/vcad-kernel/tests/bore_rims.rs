use vcad_kernel::vcad_kernel_fillet::{BlendKey, BlendSection, EdgeQuery};
use vcad_kernel::vcad_kernel_math::{Point3, Vec3};
use vcad_kernel::Solid;

fn drilled(rounded: bool) -> Solid {
    let mut stock = Solid::cube(20., 15., 10.);
    if rounded {
        stock = stock
            .edge_blend(
                &EdgeQuery::Direction {
                    axis: Vec3::z(),
                    tol_deg: 1.,
                },
                &[BlendKey {
                    t: 0.,
                    section: BlendSection {
                        size: 1.5,
                        shape: 1.,
                    },
                }],
            )
            .unwrap();
    }
    stock.difference(&Solid::cylinder(2., 12., 0).translate(8., 7., -1.))
}

#[test]
fn nearest_planar_segment_must_beat_the_bounded_arcs() {
    use vcad_kernel::vcad_kernel_fillet::find_edge_near;
    for rounded in [false, true] {
        let plate = drilled(rounded);
        let b = plate.as_brep().unwrap();
        for z in [0., 10.] {
            // Downward rays meet the y=0 edge and the bore at equal
            // distance when rho - 2 = 7 - rho*cos(angle). Include rays
            // between samples, where a chord would lose to the flat.
            for angle in [0., std::f64::consts::PI / 100., -0.237, 0.532] {
                let rho = 9. / (1. + angle.cos());
                for delta in [-1e-6, 0., 1e-6] {
                    let p = Point3::new(
                        8. + (rho + delta) * angle.sin(),
                        7. - (rho + delta) * angle.cos(),
                        z + 0.12,
                    );
                    let selected = find_edge_near(b, p);
                    if delta <= 0. {
                        assert!(selected.is_none(), "{rounded} {z} {angle} {delta}");
                    } else {
                        let (id, _) = selected.unwrap();
                        let t = &b.topology;
                        let he = t.edges[id].half_edge;
                        for v in [t.half_edges[he].origin, t.half_edge_dest(he)] {
                            let q = t.vertices[v].point;
                            assert!((q.z - z).abs() < 1e-10 && q.y.abs() < 1e-10);
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn a_rounded_corner_ends_at_its_tangency_points() {
    use vcad_kernel::vcad_kernel_fillet::find_edge_near;
    let plate = drilled(true);
    let b = plate.as_brep().unwrap();
    // The unused continuation of the quarter arc passes through (3,1.5).
    // Its nearest physical edge is the straight segment along y=0.
    assert!(find_edge_near(b, Point3::new(3., 1.5, 10.)).is_some());
    let q = 1.5 - 1.5 / 2f64.sqrt();
    assert!(find_edge_near(b, Point3::new(q, q, 10.)).is_none());
    assert!(find_edge_near(b, Point3::new(1.5, 0., 5.)).is_none());
}

#[test]
fn checked_blend_splices_one_closed_analytic_band() {
    for rounded in [false, true] {
        let plate = drilled(rounded);
        for shape in [0., 1.] {
            let (out, report) = plate.edge_blend_reported(
                &EdgeQuery::Near {
                    point: Point3::new(10., 7., 10.),
                },
                &[BlendKey {
                    t: 0.,
                    section: BlendSection { size: 1., shape },
                }],
            );
            let solid = out.unwrap();
            assert_eq!((report.requested, report.applied), (1, 1));
            let b = solid.as_brep().unwrap();
            let t = &b.topology;
            let [cap, wall, band] = t.bore_finish.unwrap();
            assert_eq!(t.rounded_bore, None);
            use vcad_kernel::vcad_kernel_geom::SurfaceKind;
            let kind = |i: usize| b.geometry.surfaces[i].surface_type();
            assert_eq!(kind(cap), SurfaceKind::Plane);
            assert_eq!(kind(wall), SurfaceKind::Cylinder);
            assert_eq!(
                kind(band),
                if shape == 0. {
                    SurfaceKind::Cone
                } else {
                    SurfaceKind::Torus
                }
            );
            assert_eq!(
                t.faces.len(),
                plate.as_brep().unwrap().topology.faces.len() + 1
            );
            assert_eq!(t.half_edges.len(), 2 * t.edges.len());
            for (v, vertex) in &t.vertices {
                assert_eq!(t.half_edges[vertex.half_edge.unwrap()].origin, v);
            }
            for (h, edge) in &t.half_edges {
                let twin = &t.half_edges[edge.twin.unwrap()];
                assert_eq!(twin.twin, Some(h));
                assert_eq!(twin.origin, t.half_edge_dest(h));
                assert_eq!(edge.edge, twin.edge);
                let primary = t.edges[edge.edge.unwrap()].half_edge;
                assert!(primary == h || primary == edge.twin.unwrap());
            }
        }
    }
}

#[test]
fn second_parallel_cut_keeps_the_finished_bore_sampling() {
    use vcad_kernel::vcad_kernel_geom::SurfaceKind;
    use vcad_kernel::vcad_kernel_tessellate::{tessellate_brep_by_face, TessellationParams};
    let params = TessellationParams {
        circle_segments: 48,
        ..Default::default()
    };
    for rounded in [false, true] {
        let finished = drilled(rounded)
            .edge_blend(
                &EdgeQuery::Near {
                    point: Point3::new(10., 7., 10.),
                },
                &[BlendKey {
                    t: 0.,
                    section: BlendSection {
                        size: 0.5,
                        shape: 1.,
                    },
                }],
            )
            .unwrap();
        let second = finished.difference(&Solid::cylinder(1.5, 12., 0).translate(15., 7., -1.));
        let samples = |s: &Solid| {
            let b = s.as_brep().unwrap();
            let t = &b.topology;
            let (_, _, mesh) = tessellate_brep_by_face(b, &params)
                .into_iter()
                .find(|(_, k, _)| *k == SurfaceKind::Torus)
                .unwrap();
            println!(
                "rounded {rounded}, finish {:?}, extra {:?}, torus triangles {}",
                t.bore_finish,
                t.additional_rounded_bores,
                mesh.indices.len() / 3
            );
            mesh.indices.len() / 3
        };
        assert_eq!(samples(&finished), samples(&second));
    }
}

#[test]
fn exterior_strip_preserves_inner_coedges_and_vertex_ownership() {
    for rounded in [false, true] {
        check_exterior(rounded)
    }
}

fn check_exterior(rounded: bool) {
    let part = drilled(rounded);
    let old = &part.as_brep().unwrap().topology;
    for p in [
        Point3::new(10., 0., 10.),
        Point3::new(20., 7., 0.),
        Point3::new(10., 15., 0.),
        Point3::new(0., 7., 10.),
    ] {
        for shape in [0., 1.] {
            let result = part
                .edge_blend(
                    &EdgeQuery::Near { point: p },
                    &[BlendKey {
                        t: 0.,
                        section: BlendSection { size: 1., shape },
                    }],
                )
                .unwrap();
            let t = &result.as_brep().unwrap().topology;
            assert_eq!(t.rounded_bore, old.rounded_bore);
            assert_eq!(t.exterior_blend.is_some(), !rounded);
            assert_eq!(t.drilled_chain.is_some(), rounded);
            let (faces, vertices, edges) = if rounded { (8, 8, 16) } else { (1, 2, 3) };
            assert_eq!(t.faces.len(), old.faces.len() + faces);
            assert_eq!(t.vertices.len(), old.vertices.len() + vertices);
            assert_eq!(t.edges.len(), old.edges.len() + edges);
            for (id, f) in &old.faces {
                assert_eq!(t.faces[id].surface_index, f.surface_index);
                assert_eq!(t.faces[id].inner_loops, f.inner_loops);
                for &ring in &f.inner_loops {
                    for h in old.loop_half_edges(ring) {
                        let he = &old.half_edges[h];
                        assert_eq!(t.half_edges[h].edge, he.edge);
                        assert_eq!(t.half_edges[h].twin, he.twin);
                        assert_eq!(t.half_edges[h].origin, he.origin);
                        assert_eq!(t.vertices[he.origin].point, old.vertices[he.origin].point);
                    }
                }
            }
            for (v, vertex) in &t.vertices {
                assert_eq!(t.half_edges[vertex.half_edge.unwrap()].origin, v);
            }
            for (h, e) in &t.half_edges {
                let twin = &t.half_edges[e.twin.unwrap()];
                assert_eq!(twin.twin, Some(h));
                assert_eq!(twin.origin, t.half_edge_dest(h));
                assert_eq!(twin.edge, e.edge);
                assert_eq!(t.half_edges[e.next.unwrap()].prev, Some(h));
                assert_eq!(t.half_edges[e.next.unwrap()].loop_id, e.loop_id);
            }
        }
    }
}

#[test]
fn independent_finishes_keep_both_supports_and_paired_coedges() {
    for rounded in [false, true] {
        let stock = drilled(rounded);
        for rim_first in [false, true] {
            for shape in [0., 1.] {
                let mut part = stock.clone();
                for rim in [rim_first, !rim_first] {
                    let point = if rim {
                        Point3::new(10., 7., 10.)
                    } else {
                        Point3::new(10., 0., 10.)
                    };
                    part = part
                        .edge_blend(
                            &EdgeQuery::Near { point },
                            &[BlendKey {
                                t: 0.,
                                section: BlendSection {
                                    size: if rim { 0.375 } else { 0.5 },
                                    shape: if rim { shape } else { 1. - shape },
                                },
                            }],
                        )
                        .unwrap();
                }
                let t = &part.as_brep().unwrap().topology;
                let [cap, wall, band] = t.bore_finish.unwrap();
                let (outer_cap, first, count) = if rounded {
                    let chain = t.drilled_chain.unwrap();
                    (chain.cap, chain.base, 8)
                } else {
                    let [a, _, strip] = t.exterior_blend.unwrap();
                    (a, strip, 1)
                };
                assert_eq!(cap, outer_cap);
                assert_eq!(Some(wall), stock.as_brep().unwrap().topology.rounded_bore);
                assert!(!(first..first + count).contains(&band));
                assert_eq!(t.half_edges.len(), 2 * t.edges.len());
                for (v, vertex) in &t.vertices {
                    assert_eq!(t.half_edges[vertex.half_edge.unwrap()].origin, v);
                }
                for (h, e) in &t.half_edges {
                    let twin = &t.half_edges[e.twin.unwrap()];
                    assert_eq!(twin.twin, Some(h));
                    assert_eq!(twin.origin, t.half_edge_dest(h));
                    assert_eq!(twin.edge, e.edge);
                    assert_eq!(t.half_edges[e.next.unwrap()].prev, Some(h));
                }
            }
        }
    }
}

#[test]
fn selecting_one_pattern_rim_keeps_every_independent_wall() {
    let holes = [(5., 5., 1.5), (15., 5., 1.25), (10., 10., 1.)];
    for reverse in [false, true] {
        let mut stock = Solid::cube(20., 15., 10.);
        for k in 0..holes.len() {
            let (x, y, r) = holes[if reverse { holes.len() - 1 - k } else { k }];
            stock = stock.difference(&Solid::cylinder(r, 12., 0).translate(x, y, -1.));
        }
        let before = stock.as_brep().unwrap();
        let t = &before.topology;
        let walls: Vec<_> = t.rounded_bore.iter().chain(&t.additional_rounded_bores).copied().collect();
        assert_eq!(walls.len(), holes.len());
        for (j, &(x, y, r)) in holes.iter().enumerate() {
            for shape in [0., 1.] {
                let part = stock
                    .edge_blend(
                        &EdgeQuery::Near { point: Point3::new(x + r, y, 10.) },
                        &[BlendKey { t: 0., section: BlendSection { size: 0.35, shape } }],
                    )
                    .unwrap();
                let t = &part.as_brep().unwrap().topology;
                let [_, chosen, _] = t.bore_finish.unwrap();
                assert_eq!(chosen, walls[if reverse { holes.len() - 1 - j } else { j }]);
                assert_eq!(t.additional_rounded_bores,
                    walls.iter().copied().filter(|&wall| wall != chosen).collect::<Vec<_>>());
                assert_eq!(t.faces.values().filter(|f| f.inner_loops.len() == 3).count(), 2);
                assert_eq!(t.half_edges.len(), t.edges.len() * 2);
                for (id, edge) in &t.half_edges {
                    let twin = &t.half_edges[edge.twin.unwrap()];
                    assert_eq!(twin.twin, Some(id));
                    assert_eq!(twin.origin, t.half_edge_dest(id));
                    assert_eq!(twin.edge, edge.edge);
                }
            }
        }
    }
}

#[test]
fn corner_extensions_do_not_cut_the_drill_wall() {
    let plate = Solid::cube(12., 12., 10.)
        .edge_blend(
            &EdgeQuery::Direction {
                axis: Vec3::z(),
                tol_deg: 1.,
            },
            &[BlendKey {
                t: 0.,
                section: BlendSection { size: 1.5, shape: 1. },
            }],
        )
        .unwrap();
    let mut drilled = plate;
    for (i, (x, y)) in [(3., 3.), (9., 3.), (3., 9.), (9., 9.)].into_iter().enumerate() {
        drilled = drilled
            .try_difference(&Solid::cylinder(1.25, 12., 0).translate(x, y, -1.))
            .unwrap();
        let t = &drilled.as_brep().unwrap().topology;
        assert!(t.rounded_bore.is_some());
        assert_eq!(t.additional_rounded_bores.len(), i);
        assert_eq!(t.faces.len(), 11 + i);
        for (id, edge) in &t.half_edges {
            let other = &t.half_edges[edge.twin.unwrap()];
            assert_eq!(other.twin, Some(id));
            assert_eq!(other.origin, t.half_edge_dest(id));
        }
    }
}

#[test]
fn disk_near_quarter() {
    let plate = Solid::cube(12., 12., 10.)
        .edge_blend(
            &EdgeQuery::Direction {
                axis: Vec3::z(),
                tol_deg: 1.,
            },
            &[BlendKey {
                t: 0.,
                section: BlendSection { size: 3., shape: 1. },
            }],
        )
        .unwrap();
    for gap in [0.1, 0.001, 0.00001] {
        let d = 3. - (2. - gap) / 2_f64.sqrt();
        let drilled = plate.try_difference(&Solid::cylinder(1., 12., 0).translate(d, d, -1.)).unwrap();
        let t = &drilled.as_brep().unwrap().topology;
        assert!(t.rounded_bore.is_some());
        assert_eq!(t.faces.len(), 11);
    }
}

#[test]
fn independent_finishes_survive_splices_until_topology_changes() {
    let mut part = Solid::cube(16., 16., 10.);
    let holes = [(4., 4.), (12., 4.), (4., 12.), (12., 12.)];
    for (x, y) in holes {
        part = part.difference(&Solid::cylinder(1., 12., 0).translate(x, y, -1.));
    }
    let t = &part.as_brep().unwrap().topology;
    let walls: Vec<_> = t.rounded_bore.iter().chain(&t.additional_rounded_bores).copied().collect();
    let mut history = Vec::new();
    for i in [2, 0, 3, 1] {
        let (x, y) = holes[i];
        let (z, shape) = if i % 2 == 0 { (10., 1.) } else { (0., 0.) };
        part = part
            .edge_blend(
                &EdgeQuery::Near { point: Point3::new(x + 1., y, z) },
                &[BlendKey { t: 0., section: BlendSection { size: 0.3, shape } }],
            )
            .unwrap();
        let t = &part.as_brep().unwrap().topology;
        let finish = t.bore_finish.unwrap();
        assert_eq!(finish[1], walls[i]);
        history.push(finish);
        assert_eq!(t.bore_finishes().collect::<Vec<_>>(), history);
        assert_eq!(t.additional_rounded_bores.len(), holes.len() - 1);
        for (id, edge) in &t.half_edges {
            let twin = &t.half_edges[edge.twin.unwrap()];
            assert_eq!(twin.twin, Some(id));
            assert_eq!(twin.origin, t.half_edge_dest(id));
            assert_eq!(twin.edge, edge.edge);
        }
    }
    let mut edited = part.as_brep().unwrap().topology.clone();
    let v = edited.vertices.keys().next().unwrap();
    edited.add_half_edge(v);
    assert_eq!(edited.bore_finishes().count(), 0);
}

#[test]
fn stepped_walls_share_the_floor_but_do_not_grant_through_rim_selection() {
    let blank = Solid::cube(20., 15., 10.);
    let head = Solid::cylinder(2.75, 4., 0).translate(5., 6., 7.);
    let stem = Solid::cylinder(1.5, 12., 0).translate(5., 6., -1.);
    let blind = blank.try_difference(&head).unwrap();
    assert_eq!(blind.as_brep().unwrap().topology.plate_segments.len(), 1);
    for body in [
        blind.try_difference(&stem).unwrap(),
        blank.try_difference(&stem).unwrap().try_difference(&head).unwrap(),
    ] {
        let mut t = body.as_brep().unwrap().topology.clone();
        assert!(t.rounded_bore.is_none() && t.additional_rounded_bores.is_empty());
        assert_eq!(t.plate_segments.len(), 2);
        let ([a, lo, hi], [b, bottom, top]) = (t.plate_segments[0], t.plate_segments[1]);
        assert_ne!(a, b);
        assert!(lo == top || hi == bottom);
        let shoulder = if lo == top { lo } else { hi };
        let floor = t.faces.values().find(|f| f.surface_index == shoulder).unwrap();
        assert_eq!(floor.inner_loops.len(), 1);
        let v = t.vertices.keys().next().unwrap();
        t.add_half_edge(v);
        assert!(t.plate_segments.is_empty());
    }
}
