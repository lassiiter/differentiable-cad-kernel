//! Enclosed tangent cuts inherit the two rails of each sketch wall.
use vcad_kernel::{
    vcad_kernel_math::{Point2, Point3, Vec3},
    vcad_kernel_sketch::{SketchProfile, SketchSegment::*},
    Solid,
};

fn rounded_rectangle(height: f64) -> Solid {
    let mut segments = Vec::new();
    let p = Point2::new;
    for (a, b, c, d) in [
        (p(-3., -2.), p(3., -2.), p(3., -1.), p(4., -1.)),
        (p(4., -1.), p(4., 1.), p(3., 1.), p(3., 2.)),
        (p(3., 2.), p(-3., 2.), p(-3., 1.), p(-4., 1.)),
        (p(-4., 1.), p(-4., -1.), p(-3., -1.), p(-3., -2.)),
    ] {
        segments.push(Line { start: a, end: b });
        segments.push(Arc {
            start: b,
            end: d,
            center: c,
            ccw: true,
        });
    }
    let profile =
        SketchProfile::new(Point3::new(0., 0., 0.), Vec3::x(), Vec3::y(), segments).unwrap();
    Solid::extrude(profile, Vec3::z() * height).unwrap()
}

#[test]
fn rounded_rectangle_preserves_closed_rails_in_a_rotated_block() {
    for angle in [0., -0.00001, 0.00001, 37.] {
        let stock = Solid::cube(20., 15., 10.).rotate(13., 23., 4.);
        let tool = rounded_rectangle(12.)
            .rotate(0., 0., angle)
            .translate(10., 7.5, -1.)
            .rotate(13., 23., 4.);
        let part = stock.try_difference(&tool).unwrap();
        let t = &part.as_brep().unwrap().topology;
        assert!(t.split_arc_opening);
        assert_eq!(t.faces.len(), 14);
        assert_eq!(
            t.faces
                .values()
                .filter(|f| f.inner_loops.len() == 1)
                .count(),
            2
        );
        assert_eq!(
            t.faces
                .values()
                .filter(|f| f.sketch_arc_steps.is_some())
                .count(),
            4
        );
        for (id, he) in &t.half_edges {
            let other = &t.half_edges[he.twin.unwrap()];
            assert_eq!(other.twin, Some(id));
            assert_eq!(other.origin, t.half_edge_dest(id));
        }
        let mesh = part.try_to_mesh(48).unwrap();
        let mut directed = std::collections::HashSet::new();
        for tri in mesh.indices.chunks_exact(3) {
            for j in 0..3 {
                assert!(directed.insert((tri[j], tri[(j + 1) % 3])));
            }
        }
        assert!(directed
            .iter()
            .all(|&(a, b)| a != b && directed.contains(&(b, a))));
    }
}

#[test]
fn blind_and_side_clipped_pockets_are_excluded() {
    let stock = Solid::cube(20., 15., 10.);
    for (x, h) in [(10., 6.), (17., 12.)] {
        let tool = rounded_rectangle(h).translate(x, 7.5, -1.);
        if let Ok(part) = stock.try_difference(&tool) {
            assert!(!part.as_brep().unwrap().topology.split_arc_opening);
        }
    }
}
