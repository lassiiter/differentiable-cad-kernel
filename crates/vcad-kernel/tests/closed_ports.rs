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
