//! Boolean wall crossings must not leave a partly sampled rim.
use vcad_kernel::Solid;
use vcad_kernel_geom::SurfaceKind;
use vcad_kernel_tessellate::{
    frozen::{capture_plan, evaluate_plan},
    TessellationParams,
};

#[test]
fn exposed_bores_pair_the_cut_rims_before_tessellation() {
    let stock = Solid::cube(26.3, 19.7, 17.2);
    for (x, y) in [(0., 0.), (0., 9.85), (13.15, 0.), (-2.7, 9.85)] {
        for z in [-2., 8.6] {
            let cutter = Solid::cylinder(5.4, 21.2, 32).translate(x, y, z);
            let part = stock.difference(&cutter);
            assert!(part.degradations().is_empty());
            let b = part.as_brep().unwrap();
            let t = &b.topology;
            assert_eq!(2 * t.edges.len(), t.half_edges.len());
            for (id, edge) in &t.half_edges {
                let twin = &t.half_edges[edge.twin.expect("unpaired bore trim")];
                assert_eq!(twin.twin, Some(id));
                assert_eq!(twin.origin, t.half_edge_dest(id));
                assert_eq!(twin.edge, edge.edge);
                assert!(edge.edge.is_some());
            }
            let mut counts = Vec::new();
            for n in [96, 384] {
                let mut params = TessellationParams::from_segments(n);
                params.height_segments = 2;
                let plan = capture_plan(b, &params).unwrap();
                let mesh = evaluate_plan(b, &plan).unwrap();
                assert_eq!(mesh.open_edge_count(), 0);
                counts.push(plan.base_positions.len());
            }
            assert!(counts[1] > counts[0], "no refinement at {x}, {y}, {z}");
        }
    }
}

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

#[test]
fn finite_slot_rims_form_closed_vertex_stars() {
    use std::collections::HashSet;
    let stock = Solid::cylinder(16., 18., 32);
    let hollow = stock.shell(2.25).unwrap();
    for (blank, cavity) in [(stock, false), (hollow, true)] {
        for (z, span, window) in [(-2., 9., false), (11., 9., false), (5.5, 7., true)] {
            let tool = Solid::cube(12., 5., span).translate(10., -2.5, z);
            let cut = blank.difference(&tool);
            assert!(cut.degradations().is_empty());
            let t = &cut.as_brep().unwrap().topology;
            let mut seen = HashSet::new();
            for (v, p) in &t.vertices {
                let start = p.half_edge.expect("isolated vertex");
                let mut h = start;
                loop {
                    assert!(seen.insert(h));
                    let e = &t.half_edges[h];
                    assert_eq!(e.origin, v);
                    let twin = &t.half_edges[e.twin.expect("unpaired side opening")];
                    assert_eq!(twin.origin, t.half_edge_dest(h));
                    assert_eq!(twin.twin, Some(h));
                    assert_eq!(twin.edge, e.edge);
                    assert!(e.edge.is_some());
                    h = twin.next.unwrap();
                    if h == start {
                        break;
                    }
                }
            }
            assert_eq!(seen.len(), t.half_edges.len());
            assert_eq!(seen.len(), 2 * t.edges.len());
            // One opening connects the cavity to the exterior. It
            // leaves a genus-zero boundary, just like a blind recess.
            let holes: usize = t.faces.values().map(|f| f.inner_loops.len()).sum();
            assert_eq!(
                t.vertices.len() + t.faces.len(),
                t.edges.len() + holes + 2,
                "cavity={cavity} window={window}"
            );
        }
    }
}
