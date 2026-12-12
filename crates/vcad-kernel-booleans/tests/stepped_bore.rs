//! Check the kernel topology before STEP reconstruction or mesh welding.
use vcad_kernel_booleans::{boolean_op, BooleanOp};
use vcad_kernel_math::Transform;
use vcad_kernel_primitives::{make_cube, make_cylinder};
use vcad_kernel_tessellate::{frozen::capture_plan, TessellationParams};

#[test]
fn annular_floors_keep_reciprocal_twins() {
    let mut failures = Vec::new();
    for bottom in [false, true] {
        for order in [[0, 1], [1, 0]] {
            let mut stock = make_cube(48., 32., 12.);
            let cutters = [(4., 16., -2.), (8., 8., if bottom { -3. } else { 7. })];
            for i in order {
                let (r, h, z) = cutters[i];
                let mut tool = make_cylinder(r, h, 64);
                let tr = Transform::translation(17., 18., z);
                for v in tool.topology.vertices.values_mut() {
                    v.point = tr.apply_point(&v.point);
                }
                for s in &mut tool.geometry.surfaces {
                    *s = s.transform(&tr);
                }
                stock = boolean_op(&stock, &tool, BooleanOp::Difference, 64)
                    .unwrap()
                    .into_brep()
                    .unwrap();
            }
            let t = &stock.topology;
            assert_eq!(t.faces.len(), 9);
            let bad = t
                .half_edges
                .iter()
                .filter(|&(id, h)| {
                    let Some(peer) = h.twin else { return true };
                    t.half_edges[peer].twin != Some(id)
                        || t.half_edges[peer].origin != t.half_edge_dest(id)
                        || t.half_edge_dest(peer) != h.origin
                        || h.edge.is_none()
                        || h.edge != t.half_edges[peer].edge
                })
                .count();
            println!(
                "bottom={bottom} order={order:?} bad={bad}/{}",
                t.half_edges.len()
            );
            if bad != 0 {
                failures.push((bottom, order, bad));
            }
            for n in [79, 128, 192, 257] {
                let mut params = TessellationParams::from_segments(n);
                params.height_segments = 2;
                let plan = capture_plan(&stock, &params).unwrap();
                let mut directed = std::collections::BTreeSet::new();
                for &[a, b, c] in &plan.triangles {
                    for edge in [(a, b), (b, c), (c, a)] {
                        assert!(directed.insert(edge));
                    }
                }
                assert!(directed.iter().all(|&(a, b)| directed.contains(&(b, a))));
                assert_eq!(plan.triangles.len(), 2 * plan.nodes.len());
            }
        }
    }
    assert!(failures.is_empty(), "{failures:?}");
}
