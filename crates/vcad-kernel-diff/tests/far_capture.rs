//! A display vertex can round to the same f32 as all seven other corners.
use vcad_kernel::Solid;
use vcad_kernel_tessellate::{
    frozen::{capture_plan, evaluate_plan, NodeRecipe},
    TessellationParams,
};

#[test]
fn distant_planar_capture_preserves_shared_corners() {
    for angle in [0., 37.] {
        let solid = Solid::cube(4., 3., 2.)
            .rotate(0., 0., angle)
            .translate(1e9, -2e9, 3e9);
        let brep = solid.as_brep().unwrap();
        let plan = capture_plan(brep, &TessellationParams::default()).unwrap();
        assert_eq!(plan.nodes.len(), 8);
        assert!(plan
            .nodes
            .iter()
            .all(|n| matches!(n, NodeRecipe::TopoVertex { .. })));
        let mesh = evaluate_plan(brep, &plan).unwrap();
        assert_eq!(mesh.triangles.len(), 12);
        assert_eq!(mesh.open_edge_count(), 0);
        assert!((mesh.volume() - 24.).abs() < 3e-6);
    }
}
