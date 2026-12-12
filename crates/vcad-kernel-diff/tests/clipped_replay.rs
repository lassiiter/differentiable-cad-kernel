//! Clipped stock strips no longer have a stable vertex traversal order.
use vcad_kernel::Solid;
use vcad_kernel_math::{Point3, Vec3};
use vcad_kernel_sketch::SketchProfile;
use vcad_kernel_tessellate::{
    frozen::{canonical_index, capture_plan, evaluate_plan},
    TessellationParams,
};

#[test]
fn last_meridian_replays_after_station_permutation() {
    let build = |sweep| {
        let profile =
            SketchProfile::rectangle(Point3::new(7., 0., 0.), Vec3::x(), Vec3::z(), 5., 14.);
        let stock = Solid::revolve(profile, Point3::origin(), Vec3::z(), sweep).unwrap();
        let tool = Solid::cylinder(0.9, 18., 32).translate(0.30000000000000054, 9.5, -1.);
        stock.difference(&tool).as_brep().unwrap().clone()
    };
    let base = build(90.);
    let mut params = TessellationParams::from_segments(192);
    params.height_segments = 2;
    let plan = capture_plan(&base, &params).unwrap();
    for h in [-0.0001, 0.0001, -0.00005, 0.00005] {
        let b = build(90. + h);
        let ci = canonical_index(&b);
        let fresh = capture_plan(&b, &params).unwrap();
        assert_eq!(fresh.nodes.len(), plan.nodes.len());
        let mut max = 0_f64;
        let mut index = 0;
        for (i, s) in plan.nodes.iter().enumerate() {
            if let Ok((vid, p, _)) = s.vertex_sample(&b, &ci) {
                let d = (p - plan.base_positions[i]).norm();
                if b.topology
                    .partial_turn
                    .as_ref()
                    .unwrap()
                    .stations
                    .contains_key(&vid)
                    && d > max
                {
                    max = d;
                    index = i;
                }
            }
        }
        let p = plan.base_positions[index];
        let nearest = fresh
            .base_positions
            .iter()
            .map(|&q| (q - p).norm())
            .fold(f64::INFINITY, f64::min);
        println!("h={h} slot_node={index} distance={max} nearest={nearest} anchor={p:?}");
        let replay = evaluate_plan(&b, &plan).unwrap();
        let mut matched = std::collections::BTreeSet::new();
        for (i, &q) in replay.positions.iter().enumerate() {
            let j = fresh
                .base_positions
                .iter()
                .position(|&v| (v - q).norm() < 1e-8)
                .unwrap_or_else(|| panic!("node {i} missing at {h}"));
            assert!(matched.insert(j));
        }
    }
}
