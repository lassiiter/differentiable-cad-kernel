//! Broad-phase cylinder padding must not imprint the opposite stock cap.
use vcad_kernel_booleans::{boolean_op, BooleanOp};
use vcad_kernel_math::Transform;
use vcad_kernel_primitives::{make_cube, make_cylinder, BRepSolid};

fn cylinder(radius: f64, height: f64, bottom: f64) -> BRepSolid {
    let mut s = make_cylinder(radius, height, 64);
    let tr = Transform::translation(45., 43., bottom);
    for v in s.topology.vertices.values_mut() {
        v.point = tr.apply_point(&v.point);
    }
    for surface in &mut s.geometry.surfaces {
        *surface = surface.transform(&tr);
    }
    s
}

#[test]
fn hollow_neck_leaves_one_bottom_face_and_keeps_a_real_through_cut() {
    let base = make_cube(90., 86., 91.);
    let boss = cylinder(37., 16., 89.);
    let stock = boolean_op(&base, &boss, BooleanOp::Union, 64)
        .unwrap().into_brep().unwrap();
    for bottom in [5., 0.5, -1.] {
        let result = boolean_op(&stock, &cylinder(34., 110., bottom), BooleanOp::Difference, 64)
            .unwrap().into_brep().unwrap();
        let t = &result.topology;
        let floors: Vec<_> = t.faces.values().filter(|f| {
            t.loop_half_edges(f.outer_loop).all(|h| {
                t.vertices[t.half_edges[h].origin].point.z.abs() < 1e-8
            })
        }).collect();
        assert_eq!(floors.len(), 1, "bottom {bottom}");
        assert_eq!(t.loop_len(floors[0].outer_loop), 4);
        assert_eq!(floors[0].inner_loops.len(), usize::from(bottom < 0.));
        assert_eq!(t.faces.len(), if bottom < 0. { 9 } else { 10 });
    }
}
