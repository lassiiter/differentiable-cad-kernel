use vcad_kernel_booleans::{boolean_op_reported_exact, BooleanOp, BooleanResult};
use vcad_kernel_math::Transform;
use vcad_kernel_primitives::{make_cylinder, BRepSolid};

fn drill(i: usize, blind: bool) -> BRepSolid {
    let (r, y, end) = [
        (1.25, 0.25, 0.5),
        (1., -0.3, -0.7),
        (0.875, 0., 0.4),
        (1.125, 0.15, 0.8),
    ][i];
    let mut b = make_cylinder(r, 7. + if blind && i % 2 == 1 { end } else { 7. }, 48);
    let pose = Transform::rotation_z((37. * i as f64).to_radians())
        .then(&Transform::translation(0., y, 2. + 4. * i as f64))
        .then(&Transform::rotation_y(std::f64::consts::FRAC_PI_2))
        .then(&Transform::rotation_z(19_f64.to_radians()))
        .then(&Transform::translation(0., 0., -7.));
    for v in b.topology.vertices.values_mut() {
        v.point = pose.apply_point(&v.point);
    }
    for s in &mut b.geometry.surfaces {
        *s = s.transform(&pose);
    }
    b
}

// On tool 3 the 19 degree material seam is about 0.001 mm
// from a regular sample. These must remain distinct at either
// end of a through hole and at the entrance of a blind pocket.
#[test]
fn later_drills_keep_short_edges_and_reciprocal_trims() {
    for blind in [false, true] {
        for order in [[0, 1, 2, 3], [0, 1, 3, 2], [0, 2, 1, 3], [0, 2, 3, 1]] {
            let mut stock = make_cylinder(5., 16., 48);
            let mut holes = 0;
            let mut expect_short = 0;
            for (stage, i) in order.into_iter().enumerate() {
                let (BooleanResult::BRep(b), report) =
                    boolean_op_reported_exact(&stock, &drill(i, blind), BooleanOp::Difference, 48)
                        .unwrap();
                assert!(!report.degraded_p());
                let t = &b.topology;
                assert_eq!(t.drill_pairs().count(), stage + 1, "{order:?} step {i}");
                if !blind || i % 2 == 0 {
                    holes += 1;
                }
                if i == 3 {
                    expect_short = if blind { 1 } else { 2 };
                }
                let mut short = 0;
                for (id, face) in &t.faces {
                    assert!(face.inner_loops.is_empty());
                    for h in t.loop_half_edges(face.outer_loop) {
                        let edge = &t.half_edges[h];
                        let other = &t.half_edges[edge
                            .twin
                            .unwrap_or_else(|| panic!("unpaired {order:?} {i} {id:?} {h:?}"))];
                        assert_eq!(other.twin, Some(h));
                        assert!(edge.edge.is_some() && edge.edge == other.edge);
                        assert_eq!(other.origin, t.half_edge_dest(h));
                        let length =
                            (t.vertices[edge.origin].point - t.vertices[other.origin].point).norm();
                        if length < 0.0015 {
                            assert!(length > 0.001);
                            short += 1;
                        }
                    }
                }
                assert_eq!(short, 2 * expect_short, "{order:?} step {i}");
                assert_eq!(
                    t.vertices.len() + t.faces.len() + 2 * holes,
                    t.edges.len() + 2
                );
                stock = *b;
            }
        }
    }
}
