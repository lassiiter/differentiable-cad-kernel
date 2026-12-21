//! Enclosed tangent cuts inherit the two rails of each sketch wall.
use solidgrad::{
    solidgrad_math::{Point2, Point3, Vec3},
    solidgrad_sketch::{SketchProfile, SketchSegment::*},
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
fn blind_pockets_are_excluded() {
    let stock = Solid::cube(20., 15., 10.);
    let tool = rounded_rectangle(6.).translate(10., 7.5, -1.);
    if let Ok(part) = stock.try_difference(&tool) {
        assert!(!part.as_brep().unwrap().topology.split_arc_opening);
    }
}

#[test]
fn both_ends_of_an_opening_can_land_on_line_arc_junctions() {
    let stock = Solid::cube(20., 15., 10.);
    // At x=17 the top and bottom lines end exactly at x=20.
    let tool = rounded_rectangle(12.).translate(17., 7.5, -1.);
    let ordinary = stock.try_difference(&tool).unwrap();
    let mut history = None;
    let (part, _) = stock
        .try_difference_with_slot(&tool, |_, record| {
            history = Some(record.unwrap());
        })
        .unwrap();
    let history = history.unwrap();
    assert!(history.at_support_change());
    assert_eq!(history.discarded_walls().len(), 3);
    assert_eq!(history.trims().len(), 10);
    for solid in [ordinary, part] {
        let t = &solid.as_brep().unwrap().topology;
        assert!(t.split_arc_opening);
        assert_eq!(t.faces.len(), 12);
        assert_eq!(
            t.faces
                .values()
                .filter(|f| f.sketch_arc_steps.is_some())
                .count(),
            2
        );
        for (id, edge) in &t.half_edges {
            let other = &t.half_edges[edge.twin.unwrap()];
            assert_eq!(other.twin, Some(id));
            assert_eq!(other.origin, t.half_edge_dest(id));
        }
        let mut mouth = t
            .vertices
            .values()
            .filter_map(|v| {
                let p = v.point;
                ((p.x - 20.).abs() < 1e-10 && p.y > 0. && p.y < 15.).then_some(p.y)
            })
            .collect::<Vec<_>>();
        mouth.sort_by(f64::total_cmp);
        assert_eq!(mouth, [5.5, 5.5, 9.5, 9.5]);
        assert!(solid.try_to_mesh(48).is_ok());
    }
}

#[test]
fn tilted_stock_distinguishes_rounded_wall_clearance_from_contact() {
    let stock = Solid::cube(20., 15., 10.).rotate(13., 23., 4.);
    // The maximum x of the rotated arc lies between sketch stations.
    let angle = 19_f64.to_radians();
    let extent = 3. * angle.cos() + angle.sin() + 1.;
    for gap in [1.2e-6, 5e-7, 2e-8, 5e-9, 0., -1e-8] {
        let tool = rounded_rectangle(12.)
            .rotate(0., 0., 19.)
            .translate(20. - extent - gap, 7.5, -1.)
            .rotate(13., 23., 4.);
        let part = stock.try_difference(&tool);
        if gap > 1e-8 {
            let part = part.unwrap();
            let brep = part.as_brep().unwrap();
            assert!(brep.topology.split_arc_opening);
            assert_eq!(brep.topology.faces.len(), 14);
            assert!(brep.topology.half_edges.values().all(|e| e.twin.is_some()));
        } else {
            assert!(part.is_err(), "accepted near-contact gap {gap}");
        }
    }
}

#[test]
fn through_cut_can_remove_two_corners_and_the_wall_between_them() {
    let stock = Solid::cube(20., 15., 10.).rotate(13., 23., 4.);
    let tool = rounded_rectangle(12.)
        .translate(18., 7.5, -1.)
        .rotate(13., 23., 4.);
    let part = stock.try_difference(&tool).unwrap();
    let b = part.as_brep().unwrap();
    let t = &b.topology;
    assert!(t.split_arc_opening);
    // Seven stock faces including two strips on the exit plane.
    // Both clipped straight rails, the left side and its two corners survive.
    assert_eq!(t.faces.len(), 12);
    assert_eq!(
        t.faces
            .values()
            .filter(|f| f.sketch_arc_steps.is_some())
            .count(),
        2
    );
    assert!(t.half_edges.values().all(|e| e.twin.is_some()));
    assert!(part.try_to_mesh(48).is_ok());
}
