//! Distinguish the raw Boolean shell, the fillet report and the rebuilt topology.
use vcad_kernel::vcad_kernel_math::{Point2, Point3, Vec3};
use vcad_kernel::vcad_kernel_sketch::{extrude_with_holes, SketchProfile, SketchSegment};
use vcad_kernel::Solid;

fn main() {
    let base = SketchProfile::rectangle(Point3::origin(), Vec3::x(), Vec3::y(), 48., 32.);
    let plate = Solid::cube(48., 32., 12.);
    let mut cut = plate;
    let mut holes = Vec::new();
    for (x, y, w, l) in [(12., 14., 10., 8.), (30., 8., 8., 12.)] {
        cut = cut
            .try_difference(&Solid::cube(w, l, 16.).translate(x, y, -2.))
            .unwrap();
        let q = [(x, y), (x + w, y), (x + w, y + l), (x, y + l)].map(|(a, b)| Point2::new(a, b));
        holes.push(
            (0..4)
                .map(|i| SketchSegment::Line {
                    start: q[i],
                    end: q[(i + 1) % 4],
                })
                .collect(),
        );
        let sketch = Solid::from_brep(extrude_with_holes(&base, &holes, Vec3::z() * 12.).unwrap());
        for (kind, raw) in [("sketch", &sketch), ("boolean", &cut)] {
            let count = holes.len();
            let before = &raw.as_brep().unwrap().topology;
            let open = before
                .half_edges
                .values()
                .filter(|e| e.twin.is_none())
                .count();
            let (result, report) = raw.fillet_reported(1.);
            let rounded = result.unwrap();
            let after = &rounded.as_brep().unwrap().topology;
            let unmatched = after
                .half_edges
                .iter()
                .filter(|(h, e)| {
                    !e.twin.is_some_and(|j| {
                        after.half_edges[j].twin == Some(*h) && after.half_edge_dest(j) == e.origin
                    })
                })
                .count();
            let euler = after.vertices.len() as i64 - after.edges.len() as i64
                + after
                    .faces
                    .values()
                    .map(|f| 1 - f.inner_loops.len() as i64)
                    .sum::<i64>();
            println!(
                "{kind} {count} {} {open} {} {} {} {unmatched} {euler} {}",
                before.edges.len(),
                report.requested,
                report.applied,
                after.faces.len(),
                rounded.signed_volume()
            );
        }
    }
}
