use std::collections::BTreeMap;
use vcad_kernel_booleans::{boolean_op_reported_exact, BooleanOp, BooleanResult};
use vcad_kernel_math::Transform;
use vcad_kernel_primitives::{make_cylinder, BRepSolid};

fn drill(i: usize, d: f64, angle: f64) -> BRepSolid {
    let mut b = make_cylinder([1.25, 1.][i], 14., 48);
    let pose = Transform::rotation_z((angle * i as f64).to_radians())
        .then(&Transform::translation(0., 0., 8. + (i as f64 - 0.5) * d))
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

#[test]
fn paired_inner_trim() {
    for (angle, d) in [
        (90., 0.),
        (90., 0.24),
        (90., 0.26),
        (90., 1.),
        (90., 2.24),
        (60., 0.24),
        (60., 1.),
        (89.999, 0.24),
        (89.999, 1.),
        (90.001, 0.24),
        (90.001, 1.),
        (120., 0.24),
        (120., 1.),
    ] {
        for order in [[0, 1], [1, 0]] {
            eprintln!("angle={angle} d={d} order={order:?}");
            let mut stock = make_cylinder(5., 16., 48);
            for i in order {
                let (BooleanResult::BRep(b), report) = boolean_op_reported_exact(
                    &stock,
                    &drill(i, d, angle),
                    BooleanOp::Difference,
                    48,
                )
                .unwrap();
                assert!(!report.degraded_p());
                stock = *b;
            }
            let t = &stock.topology;
            assert!(t.crossing_drills().is_some(), "{d} {order:?}");
            let mut pairs = BTreeMap::new();
            for (h, e) in &t.half_edges {
                let peer = e
                    .twin
                    .unwrap_or_else(|| panic!("missing twin {d} {order:?} {h:?}"));
                let other = &t.half_edges[peer];
                assert_eq!(other.twin, Some(h));
                assert_eq!(other.origin, t.half_edge_dest(h));
                assert!(e.edge.is_some() && e.edge == other.edge);
                let surface = |he| {
                    t.faces[t.loops[t.half_edges[he].loop_id.unwrap()].face.unwrap()].surface_index
                };
                let pair = (surface(h), surface(peer));
                if pair.0 < pair.1 {
                    *pairs.entry(pair).or_insert(0) += 1;
                }
            }
            let [a, b] = t.crossing_drills().unwrap();
            assert!(pairs[&(a.min(b), a.max(b))] >= 128);
            assert_eq!(t.vertices.len() + t.faces.len() + 4, t.edges.len());
        }
    }
}
