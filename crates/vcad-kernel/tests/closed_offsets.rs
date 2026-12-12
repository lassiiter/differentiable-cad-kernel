//! A closed shell has the original trims on both material boundaries.
use vcad_kernel::Solid;
use vcad_kernel_math::{Point2, Point3, Vec3};
use vcad_kernel_sketch::{extrude_with_holes, SketchProfile, SketchSegment};
use vcad_kernel_tessellate::{frozen::capture_plan, TessellationParams};

#[test]
fn shell_preserves_holes_and_seam_pairings() {
    let base =
        SketchProfile::rectangle(Point3::new(-16., -12., 0.), Vec3::x(), Vec3::y(), 32., 24.);
    // The hole is specified in the rectangle's local sketch coordinates.
    let arcs = [-8., 8.].map(|dx| SketchSegment::Arc {
        start: Point2::new(16. + dx, 12.),
        end: Point2::new(16. - dx, 12.),
        center: Point2::new(16., 12.),
        ccw: false,
    });
    let extrusion = extrude_with_holes(&base, &[arcs.to_vec()], Vec3::z() * 14.).unwrap();
    let drilled = Solid::cube(32., 24., 14.)
        .translate(-16., -12., 0.)
        .difference(&Solid::cylinder(8., 16., 32).translate(0., 0., -1.));
    for stock in [Solid::from_brep(extrusion), drilled] {
        let part = stock.shell(1.25).unwrap();
        let b = part.as_brep().unwrap();
        let t = &b.topology;
        assert_eq!(
            t.faces.values().map(|f| f.inner_loops.len()).sum::<usize>(),
            4
        );
        for (i, h) in &t.half_edges {
            let other = &t.half_edges[h.twin.expect("unpaired shell trim")];
            assert_eq!(other.twin, Some(i));
            assert_eq!(other.origin, t.half_edge_dest(i));
        }
        let plan = capture_plan(b, &TessellationParams::from_segments(192)).unwrap();
        let volume: f64 = plan
            .triangles
            .iter()
            .map(|tri| {
                let [a, b, c] = tri.map(|i| plan.base_positions[i as usize] - Point3::origin());
                a.dot(b.cross(c)) / 6.
            })
            .sum();
        let outer = (32. * 24. - std::f64::consts::PI * 64.) * 14.;
        let inner = (29.5 * 21.5 - std::f64::consts::PI * 9.25 * 9.25) * 11.5;
        assert!((volume / (outer - inner) - 1.).abs() < 1e-4);
    }
}
