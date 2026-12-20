//! Check the ordinary mesh independently of the frozen capture.
#[test]
fn split_arc_keeps_both_ends_in_the_display_mesh() {
    check_opening(21., 3, None);
}

#[test]
fn crossing_different_arcs_drops_the_exterior_junction() {
    for angle in [37., 58., 69.] {
        check_opening(angle, 2, None);
    }
}

#[test]
fn chord_crossing_uses_only_the_active_side_of_the_circle() {
    for upper in [false, true] {
        check_opening(21., 2, Some(upper));
        check_opening(58., 1, Some(upper));
    }
}

#[test]
fn shallow_gap_retains_both_generators_in_the_display_mesh() {
    check_profile(21., 3, None, Some(-5e-7));
}

#[test]
fn thin_stock_keeps_both_inner_loops_and_the_closest_generator() {
    check_profile(21., 3, None, Some(5e-7));
    check_profile(73., 2, None, Some(5e-7));
}

#[test]
fn oblique_clearance_can_flip_a_cap_without_flattening_it() {
    use vcad_kernel::{
        vcad_kernel_math::{Point2, Point3},
        vcad_kernel_sketch::{SketchProfile, SketchSegment::*},
        MeshPrecisionError, Solid,
    };
    use vcad_kernel_math::Vec3;
    let a = Point2::new(1.7, 0.);
    let b = Point2::new(-1.7, 0.);
    let angle = 73_f64.to_radians();
    let mid = Point2::new(1.7 * angle.cos(), 1.7 * angle.sin());
    let center = Point2::new(0., 0.);
    let profile = SketchProfile::new(
        Point3::new(0., 0., 0.),
        Vec3::x(),
        Vec3::y(),
        vec![
            Arc {
                start: a,
                end: mid,
                center,
                ccw: true,
            },
            Arc {
                start: mid,
                end: b,
                center,
                ccw: true,
            },
            Line { start: b, end: a },
        ],
    )
    .unwrap();
    let tool = Solid::extrude(profile, Vec3::z() * 12.)
        .unwrap()
        .rotate(0., 0., -31.)
        .translate(10.3 - 5e-7, 5., -1.);
    let part = Solid::cube(12., 10., 10.)
        .try_difference(&tool)
        .unwrap()
        .translate(-1036., 0., 0.)
        .rotate(0., 0., 37.);
    assert!(matches!(
        part.try_to_mesh(48),
        Err(MeshPrecisionError::ChangedOrientation(_))
    ));
}

fn check_opening(degrees: f64, expected_walls: usize, chord: Option<bool>) {
    check_profile(degrees, expected_walls, chord, None);
}

fn check_profile(degrees: f64, expected_walls: usize, chord: Option<bool>, clearance: Option<f64>) {
    use vcad_kernel::{
        vcad_kernel_math::{Point2, Point3},
        vcad_kernel_sketch::{SketchProfile, SketchSegment::*},
        Solid,
    };
    use vcad_kernel_math::Vec3;
    let p = Point2::new;
    let radius = 0.85;
    let phi = 73_f64.to_radians();
    let mid = p(radius * phi.cos(), radius * phi.sin());
    for rev in [false, true] {
        let r = if rev { -radius } else { radius };
        let segments = vec![
            Arc {
                start: p(r, 0.),
                end: mid,
                center: p(0., 0.),
                ccw: !rev,
            },
            Arc {
                start: mid,
                end: p(-r, 0.),
                center: p(0., 0.),
                ccw: !rev,
            },
            Line {
                start: p(-r, 0.),
                end: p(r, 0.),
            },
        ];
        let profile =
            SketchProfile::new(Point3::new(0., 0., 0.), Vec3::x(), Vec3::y(), segments).unwrap();

        let alpha = degrees.to_radians();
        for left in [false, true] {
            let d = if let Some(gap) = clearance {
                radius + gap
            } else {
                radius * alpha.cos() + if chord.is_some() { -5e-6 } else { 5e-6 }
            };
            let x = if left { d } else { 6. - d };
            let turn = if chord == Some(true) {
                degrees - 180.
            } else {
                -degrees
            };
            let tool = Solid::extrude(profile.clone(), Vec3::z() * 6.)
                .unwrap()
                .rotate(0., 0., if left { 180. + turn } else { turn })
                .translate(x, 2.565, -0.5);
            let stock = Solid::cube(6., 5., 5.);
            if clearance.is_some_and(|gap| gap < 0.) && !left {
                // Losing one rail's provenance forces the general path.
                // A cap that spans the narrow gap must still be rejected.
                use vcad_kernel::vcad_kernel_booleans::{
                    boolean_op_reported_exact, BooleanError, BooleanOp, ValidityError,
                };
                let mut partial = tool.as_brep().unwrap().clone();
                let arc = partial
                    .topology
                    .faces
                    .values_mut()
                    .find(|f| f.sketch_arc_steps.is_some())
                    .unwrap();
                arc.sketch_arc_steps = None;
                let result = boolean_op_reported_exact(
                    stock.as_brep().unwrap(),
                    &partial,
                    BooleanOp::Difference,
                    48,
                );
                assert!(matches!(
                    result,
                    Err(BooleanError::InvalidResult(ValidityError::OpenBoundary))
                ));
            }
            let part = stock.try_difference(&tool).unwrap();
            let t = &part.as_brep().unwrap().topology;
            let sign = if left { -1. } else { 1. };
            let mut crossings = Vec::new();
            if let Some(upper) = chord {
                let side = if upper { sign } else { -sign };
                let reach = (radius * radius - d * d).sqrt();
                for z in [0., 5.] {
                    let point = |y| Point3::new(x + sign * d, 2.565 + side * y, z);
                    for q in [point(d * alpha.tan()), point(-reach)] {
                        assert_eq!(
                            t.vertices
                                .values()
                                .filter(|v| (v.point - q).norm() < 1e-9)
                                .count(),
                            1
                        );
                        crossings.push(q);
                    }
                    assert!(
                        t.vertices
                            .values()
                            .all(|v| (v.point - point(reach)).norm() > 1e-9),
                        "the continuation of the circle is exterior"
                    );
                }
            }
            assert!(t.split_arc_opening);
            let walls: Vec<_> = t
                .faces
                .values()
                .filter(|f| f.sketch_arc_steps.is_some())
                .map(|f| f.surface_index)
                .collect();
            assert_eq!(walls.len(), expected_walls);
            assert_eq!(
                walls
                    .into_iter()
                    .collect::<std::collections::HashSet<_>>()
                    .len(),
                expected_walls.min(2)
            );
            for (id, edge) in &t.half_edges {
                let twin = edge.twin.unwrap();
                assert_eq!(t.half_edges[twin].twin, Some(id));
                assert_eq!(t.half_edges[twin].origin, t.half_edge_dest(id));
            }
            let mesh = part.to_mesh(48);
            if d > radius {
                use vcad_kernel::MeshPrecisionError::FlatTriangle;
                let checked = part.try_to_mesh(48).unwrap();
                assert_eq!(checked.vertices, mesh.vertices);
                assert_eq!(checked.indices, mesh.indices);
                // Both sides of the thin strip round to the same x after translation.
                let far = part.clone().translate(1024., 0., 0.);
                for result in [
                    far.try_to_mesh(48),
                    far.try_to_mesh_with_chord(48, 0.001),
                    far.try_to_preview_mesh(48, 0.001),
                ] {
                    assert!(matches!(result, Err(FlatTriangle(_))));
                }
            }
            let mut directed = std::collections::HashSet::new();
            for tri in mesh.indices.chunks_exact(3) {
                for j in 0..3 {
                    assert!(directed.insert((tri[j], tri[(j + 1) % 3])));
                }
            }
            assert!(directed
                .iter()
                .all(|&(a, b)| a != b && directed.contains(&(b, a))));
            if d > radius {
                let caps: Vec<_> = t
                    .faces
                    .values()
                    .filter(|f| !f.inner_loops.is_empty())
                    .collect();
                assert_eq!(caps.len(), 2);
                for cap in caps {
                    assert_eq!(cap.inner_loops.len(), 1);
                    assert_eq!(t.loop_len(cap.outer_loop), 4);
                    assert!(t.loop_len(cap.inner_loops[0]) >= 4);
                }
                for z in [0., 5.] {
                    let q = Point3::new(x + sign * radius, 2.565, z);
                    assert!(t.vertices.values().any(|v| (v.point - q).norm() < 1e-9));
                    crossings.push(q);
                }
            } else if chord.is_none() {
                for z in [0., 5.] {
                    let beta = (d / radius).acos();
                    for angle in [alpha, beta, -beta] {
                        crossings.push(Point3::new(
                            x + sign * radius * angle.cos(),
                            2.565 - sign * radius * angle.sin(),
                            z,
                        ));
                    }
                }
            }
            for pt in crossings {
                assert!(mesh.vertices.chunks_exact(3).any(|p| {
                    (Point3::new(p[0] as f64, p[1] as f64, p[2] as f64) - pt).norm() < 5e-7
                }));
            }
            let mut changed = t.clone();
            changed.add_half_edge(t.vertices.keys().next().unwrap());
            assert!(!changed.split_arc_opening);
        }
    }
}
