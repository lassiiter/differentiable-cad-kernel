//! Boolean wall crossings must not leave a partly sampled rim.
use vcad_kernel::Solid;
use vcad_kernel_geom::SurfaceKind;
use vcad_kernel_tessellate::{
    frozen::{capture_plan, evaluate_plan},
    TessellationParams,
};

#[test]
fn ports_have_twins_and_leave_unreachable_walls_whole() {
    let stock = [
        Solid::cube(32., 24., 18.).translate(-16., -12., 0.),
        Solid::cylinder(16., 18., 32),
    ];
    for (i, s) in stock.iter().enumerate() {
        let hollow = s.shell(2.25).unwrap();
        for (j, tool) in [
            Solid::cube(6.5, 5., 7.25).translate(0.75, -2.5, 13.75),
            Solid::cylinder(3.25, 7.25, 32).translate(4., 0., 13.75),
        ]
        .iter()
        .enumerate()
        {
            for (k, part) in [
                hollow.difference(tool),
                hollow.union(tool),
                hollow.intersection(tool),
            ]
            .iter()
            .enumerate()
            {
                let b = part.as_brep().expect("analytic port");
                let t = &b.topology;
                for (id, edge) in &t.half_edges {
                    let twin = &t.half_edges[edge.twin.expect("unpaired port trim")];
                    assert_eq!(twin.twin, Some(id));
                    assert_eq!(twin.origin, t.half_edge_dest(id));
                }
                if i == 1 && j == 0 {
                    let count = t
                        .faces
                        .values()
                        .filter(|f| {
                            b.geometry.surfaces[f.surface_index].surface_type()
                                == SurfaceKind::Cylinder
                        })
                        .count();
                    assert_eq!(
                        count,
                        if k == 2 { 0 } else { 2 },
                        "a tool inside both radii must not partition the walls"
                    );
                }
                let plan = capture_plan(b, &TessellationParams::from_segments(192)).unwrap();
                assert_eq!(evaluate_plan(b, &plan).unwrap().open_edge_count(), 0);
                assert!(!plan.triangles.is_empty());
            }
        }
    }
}

#[test]
fn partial_width_notch_has_no_remote_generators_or_flat_triangles() {
    let stock = Solid::cylinder(16., 18., 32);
    let tool = Solid::cube(12., 5., 22.).translate(10., -2.5, -2.);
    let hollow = stock.shell(2.25).unwrap();
    for (i, s) in [stock, hollow].into_iter().enumerate() {
        let cut = s.difference(&tool);
        assert!(cut.degradations().is_empty());
        let b = cut.as_brep().unwrap();
        let t = &b.topology;
        for (id, edge) in &t.half_edges {
            let twin = &t.half_edges[edge.twin.expect("unpaired slot trim")];
            assert_eq!(twin.twin, Some(id));
            assert_eq!(twin.origin, t.half_edge_dest(id));
            assert_eq!(twin.edge, edge.edge);
            assert!(edge.edge.is_some());
        }
        assert_eq!(2 * t.edges.len(), t.half_edges.len());
        if i == 1 {
            // All inner rail columns except the two end generators
            // must retain their requested midpoint on the cavity.
            let mut params = TessellationParams::from_segments(192);
            params.height_segments = 2;
            let plan = capture_plan(b, &params).unwrap();
            let count = |z: f64| {
                plan.base_positions
                    .iter()
                    .filter(|p| (p.x.hypot(p.y) - 13.75).abs() < 1e-8 && (p.z - z).abs() < 1e-8)
                    .count()
            };
            assert!(count(9.) > 0);
            assert_eq!(count(9.) + 2, count(2.25));
        }
        for n in [128, 192] {
            let plan = capture_plan(b, &TessellationParams::from_segments(n)).unwrap();
            assert_eq!(evaluate_plan(b, &plan).unwrap().open_edge_count(), 0);
            let mut contacts = 0;
            for p in &plan.base_positions {
                if (p.x - 10.).abs() < 1e-8 {
                    assert!(p.y.abs() <= 2.5 + 1e-8, "generator beyond the tool: {p:?}");
                    contacts += 1;
                }
            }
            assert!(contacts >= 4);
            for tri in &plan.triangles {
                let [a, b, c] = tri.map(|i| plan.base_positions[i as usize]);
                assert!(
                    (b - a).cross(c - a).norm() > 2e-12,
                    "degenerate triangle: {a:?} {b:?} {c:?}"
                );
            }
        }
    }
}
