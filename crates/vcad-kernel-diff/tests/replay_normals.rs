//! Slot order changes when the moving meridian sweeps past 90 degrees.
use vcad_kernel::Solid;
use vcad_kernel_diff::{evaluate_corner_normals, evaluate_corner_normals_at};
use vcad_kernel_math::{Point3, Vec3};
use vcad_kernel_sketch::SketchProfile;
use vcad_kernel_tessellate::{
    frozen::{capture_plan, evaluate_plan},
    TessellationParams,
};

#[test]
fn clipped_normals_use_rebuilt_faces_in_capture_order() {
    let build = |sweep| {
        let profile =
            SketchProfile::rectangle(Point3::new(7., 0., 0.), Vec3::x(), Vec3::z(), 5., 14.);
        let stock = Solid::revolve(profile, Point3::origin(), Vec3::z(), sweep).unwrap();
        let tool = Solid::cylinder(0.9, 18., 32).translate(0.30000000000000054, 9.5, -1.);
        stock.difference(&tool).as_brep().unwrap().clone()
    };
    let original = build(90.);
    let mut params = TessellationParams::from_segments(192);
    params.height_segments = 2;
    let plan = capture_plan(&original, &params).unwrap();
    let normals = evaluate_corner_normals(&original, &plan).unwrap();
    for h in [-1e-4_f64, 1e-4] {
        let b = build(90. + h);
        let replay = evaluate_plan(&b, &plan).unwrap();
        let moved = evaluate_corner_normals_at(&b, &plan, &replay.positions).unwrap();
        let mut end_count = 0;
        for (i, &(node, _)) in plan.corners.iter().enumerate() {
            let p = plan.base_positions[node as usize];
            let baseline = normals[i];
            // The nearest trim intersection with x=0 belongs to the
            // meridian, cylinder and cap. Only the meridian has -X normal.
            if p.x.abs() < 1e-8 && (baseline + Vec3::x()).norm() < 1e-8 {
                let (s, c) = h.to_radians().sin_cos();
                assert!((moved[i] - Vec3::new(-c, -s, 0.)).norm() < 1e-10);
                end_count += 1;
            }
            assert!((moved[i] - baseline).norm() < 1e-3);
        }
        assert!(end_count >= 8);
    }
}

#[test]
fn reversed_blind_cut_recovers_split_faces() {
    let build = |a| {
        let profile =
            SketchProfile::rectangle(Point3::new(7., 0., 14.), Vec3::x(), -Vec3::z(), a - 7., 14.);
        let stock = Solid::revolve(profile, Point3::origin(), Vec3::z(), 227.5).unwrap();
        let tool =
            Solid::cylinder(0.9, 18., 32).translate(-6.639290173391811, -6.801457637411479, 5.);
        stock.difference(&tool).as_brep().unwrap().clone()
    };
    let b = build(12.);
    let moved = build(12.0001);
    let mut params = TessellationParams::from_segments(192);
    params.height_segments = 2;
    let plan = capture_plan(&b, &params).unwrap();
    let mesh = evaluate_plan(&moved, &plan).unwrap();
    let normals = evaluate_corner_normals(&b, &plan).unwrap();
    let updated = evaluate_corner_normals_at(&moved, &plan, &mesh.positions).unwrap();
    for (x, y) in normals.iter().zip(updated) {
        assert!((*x - y).norm() < 1e-8);
    }
}
