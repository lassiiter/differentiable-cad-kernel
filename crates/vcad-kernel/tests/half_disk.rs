//! Intersections of the diameter wall and the round wall must survive
//! welding to a cap subdivided by chords of the supporting circle.
use vcad_kernel::vcad_kernel_math::{Point2, Point3, Vec3};
use vcad_kernel::vcad_kernel_sketch::{SketchProfile, SketchSegment};
use vcad_kernel::Solid;

#[test]
fn half_disk_keeps_both_diameter_ends_on_each_cap() {
    for split in [39_f64, 90., 123.] {
        let r = 1.7;
        let (y, x) = split.to_radians().sin_cos();
        let a = Point2::new(r, 0.);
        let b = Point2::new(r * x, r * y);
        let c = Point2::new(-r, 0.);
        let arc = |start, end| SketchSegment::Arc {
            start,
            end,
            center: Point2::new(0., 0.),
            ccw: true,
        };
        let profile = SketchProfile::new(
            Point3::new(0., 0., 0.),
            Vec3::x(),
            Vec3::y(),
            vec![
                arc(a, b),
                arc(b, c),
                SketchSegment::Line { start: c, end: a },
            ],
        )
        .unwrap();
        let angle = -21_f64;
        let tool = Solid::extrude(profile, Vec3::z() * 12.)
            .unwrap()
            .rotate(0., 0., angle)
            .translate(6., 5., -1.);
        let stock = Solid::cube(12., 10., 10.).difference(&tool);
        let brep = stock.as_brep().unwrap();
        let t = &brep.topology;
        let (s, c) = angle.to_radians().sin_cos();
        let mut corners = Vec::new();
        let mut walls = 0;
        for id in t.solid_faces(brep.solid_id) {
            let face = &t.faces[id];
            if brep.geometry.surfaces[face.surface_index]
                .as_any()
                .is::<vcad_kernel_geom::CylinderSurface>()
            {
                walls += 1;
                for v in t.loop_vertices(face.outer_loop) {
                    let p = t.vertices[v].point;
                    let (x, y) = (p.x - 6., p.y - 5.);
                    assert!((x.hypot(y) - r).abs() < 1e-8, "split {split}: {p:?}");
                    if (y * c - x * s).abs() < 1e-8 {
                        corners.push((x * c + y * s, p.z));
                    }
                }
            }
        }
        assert_eq!(walls, 2);
        assert_eq!(corners.len(), 4);
        for x in [-r, r] {
            for z in [0., 10.] {
                assert!(corners
                    .iter()
                    .any(|&(a, b)| (a - x).abs() < 1e-8 && (b - z).abs() < 1e-8));
            }
        }
    }
}
