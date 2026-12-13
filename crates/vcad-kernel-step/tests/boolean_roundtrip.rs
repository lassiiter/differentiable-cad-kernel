//! Regression: STEP writer must accept BReps produced by boolean operations.
//!
//! Before this test, the writer rejected every Difference result with
//! `Invalid topology: half-edge has no parent edge`, because the sewing
//! step left some half-edges without a parent edge link. Mecheval's
//! step_roundtrip check failed on every cube-minus-cylinder shape it
//! evaluated.

use vcad_kernel_booleans::{boolean_op, BooleanOp};
use vcad_kernel_primitives::{make_cube, make_cylinder};
use vcad_kernel_step::{read_step_from_buffer, write_step_to_buffer};

#[test]
fn write_step_after_difference() {
    let cube = make_cube(20.0, 20.0, 20.0);
    let cyl = make_cylinder(5.0, 30.0, 32);
    let result =
        boolean_op(&cube, &cyl, BooleanOp::Difference, 32).expect("boolean should succeed");
    let brep = result.as_brep().expect("Difference should yield BRep");

    let buffer = write_step_to_buffer(brep).expect("STEP write should succeed");
    assert!(!buffer.is_empty());
}

#[test]
fn write_step_after_difference_round_trips() {
    // The writer used to reject every Difference output with
    // `InvalidTopology`; ensure not just that write succeeds but that the
    // result parses back into at least one solid.
    let cube = make_cube(20.0, 20.0, 20.0);
    let cyl = make_cylinder(5.0, 30.0, 32);
    let result =
        boolean_op(&cube, &cyl, BooleanOp::Difference, 32).expect("boolean should succeed");
    let brep = result.as_brep().expect("Difference should yield BRep");

    let buffer = write_step_to_buffer(brep).expect("STEP write should succeed");
    let solids = read_step_from_buffer(&buffer).expect("STEP read should succeed");
    assert!(
        !solids.is_empty(),
        "expected at least one solid round-tripped"
    );
}

#[test]
fn checked_export_orients_the_cut_wall_of_a_corner_bore() {
    let cube = make_cube(20., 20., 20.);
    let tool = make_cylinder(5., 30., 32);
    let result = boolean_op(&cube, &tool, BooleanOp::Difference, 32).unwrap();
    let mut cut = result.as_brep().unwrap().clone();
    let checked = vcad_kernel_step::write_step_to_buffer_checked(&cut).unwrap();
    let original = std::str::from_utf8(&checked).unwrap();
    assert!(!original.lines().any(|line| {
        line.contains("FACE_OUTER_BOUND(") && line.ends_with(".F.);")
    }));

    // Recreate an unsewn wall with the original surface traversal.
    // The current Boolean already repairs it. The writer still needs
    // to handle older solids whose trims have not been paired.
    let t = &mut cut.topology;
    let wall = t.faces.values().find(|f| {
        cut.geometry.surfaces[f.surface_index].surface_type()
            == vcad_kernel_geom::SurfaceKind::Cylinder
    }).unwrap();
    let ring = wall.outer_loop;
    let uses: Vec<_> = t.loop_half_edges(ring).map(|id| (id, t.half_edge_dest(id))).collect();
    for (id, dest) in uses {
        let e = &mut t.half_edges[id];
        let peer = e.twin.take().unwrap();
        let edge = e.edge.take().unwrap();
        t.edges.remove(edge);
        e.origin = dest;
        std::mem::swap(&mut e.next, &mut e.prev);
        t.vertices[dest].half_edge = Some(id);
        t.half_edges[peer].twin = None;
        t.half_edges[peer].edge = None;
    }
    let bytes = vcad_kernel_step::write_step_to_buffer_checked(&cut).unwrap();
    let text = std::str::from_utf8(&bytes).unwrap();
    let flipped = text.lines().filter(|line| {
        line.contains("FACE_OUTER_BOUND(") && line.ends_with(".F.);")
    });
    assert_eq!(flipped.count(), 1);
    assert_eq!(read_step_from_buffer(&bytes).unwrap().len(), 1);
}

#[test]
fn write_step_after_union_overlap() {
    let a = make_cube(20.0, 20.0, 20.0);
    let mut b = make_cube(20.0, 20.0, 20.0);
    for (_, v) in &mut b.topology.vertices {
        v.point.x += 10.0;
    }
    let result = boolean_op(&a, &b, BooleanOp::Union, 32).expect("boolean should succeed");
    let brep = result.as_brep().expect("Union should yield BRep");

    let buffer = write_step_to_buffer(brep).expect("STEP write should succeed");
    assert!(!buffer.is_empty());
}
