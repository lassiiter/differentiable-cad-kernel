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

#[test]
fn translated_hole_keeps_its_inward_winding_and_sample_count() {
    use vcad_kernel_math::{Point2, Point3, Vec3};
    use vcad_kernel_sketch::{SketchProfile, SketchSegment};
    let outer = SketchProfile::rectangle(Point3::origin(), Vec3::x(), Vec3::y(), 14.25, 11.);
    let a = Point2::new(4.25, 6.5);
    let b = Point2::new(1.75, 6.5);
    let hole = [(a, b), (b, a)]
        .map(|(start, end)| SketchSegment::Arc {
            start,
            end,
            center: Point2::new(3., 6.5),
            ccw: false,
        })
        .to_vec();
    let block = Solid::extrude_with_holes(outer, &[hole], Vec3::new(0., 0., 4.5))
        .unwrap()
        .rotate(0., 0., 31.);
    let params = TessellationParams {
        circle_segments: 96,
        height_segments: 2,
        ..Default::default()
    };
    let hole_area = 48. * 1.25_f64.powi(2) * (std::f64::consts::TAU / 96.).sin();
    let mut counts = Vec::new();
    for t in [0., 1e5, 1e7, 1e9] {
        let solid = block.translate(t, -2. * t, 3. * t);
        let b = solid.as_brep().unwrap();
        let plan = capture_plan(b, &params).unwrap();
        let mesh = evaluate_plan(b, &plan).unwrap();
        assert_eq!(mesh.open_edge_count(), 0);
        assert!((mesh.volume() - 4.5 * (14.25 * 11. - hole_area)).abs() < 1e-5);
        counts.push((mesh.positions.len(), mesh.triangles.len()));
    }
    assert!(counts.iter().all(|c| c == &counts[0]));
}
