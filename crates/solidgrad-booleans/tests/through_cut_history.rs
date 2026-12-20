//! Test relationships rather than fixed arena indices or traversal order.

use solidgrad_booleans::{
    boolean_op_reported_exact,
    history::{difference_exact, HistoryError, Space},
    BooleanOp,
};
use solidgrad_geom::SurfaceKind;
use solidgrad_math::Transform;
use solidgrad_primitives::{make_cube, make_cylinder, BRepSolid};
use solidgrad_topo::Orientation;
use std::collections::HashSet;

fn cutter(x: f64, r: f64, segments: u32) -> BRepSolid {
    let mut tool = make_cylinder(r, 8., segments);
    let pose = Transform::translation(x, 5., -1.);
    for v in tool.topology.vertices.values_mut() {
        v.point = pose.apply_point(&v.point);
    }
    for s in &mut tool.geometry.surfaces {
        *s = s.transform(&pose);
    }
    tool
}

#[test]
fn follow_stock_disks_and_tool_bands_through_edit_and_repair() {
    let stock = make_cube(10., 10., 6.);
    let mut previous = None;
    for (x, r, segments) in [(5., 2., 24), (4.5, 1.75, 32), (6., 1.25, 64)] {
        let tool = cutter(x, r, segments);
        let cut = difference_exact(&stock, &tool, segments).unwrap();
        let (plain, report) =
            boolean_op_reported_exact(&stock, &tool, BooleanOp::Difference, segments).unwrap();
        assert_eq!(cut.report.fidelity, report.fidelity);
        let a = plain.to_mesh(segments);
        let b = cut.result.to_mesh(segments);
        assert_eq!(a.vertices, b.vertices);
        assert_eq!(a.indices, b.indices);
        assert_eq!(a.normals, b.normals);
        assert_eq!(a.face_ids, b.face_ids);

        let history = cut.history.unwrap();
        let out = cut.result.as_brep().unwrap();
        let fragments = history.fragments();
        assert_eq!(fragments.len(), 8 + 5);
        let mut retained = HashSet::new();
        let mut disks = Vec::new();
        let mut wall = None;
        for f in fragments {
            let input = match f.source.space() {
                Space::Stock => &stock,
                Space::Tool => &tool,
                _ => panic!("wrong source arena"),
            };
            let from = &input.topology.faces[f.source.key()];
            let Some(dst) = f.output else {
                if f.source.space() == Space::Stock {
                    disks.push(f);
                }
                continue;
            };
            assert_eq!(dst.space(), Space::Output);
            assert!(retained.insert(dst));
            assert_eq!(history.origin(dst).unwrap().part, f.part);
            assert!(history.origin(f.part).is_none());
            let face = &out.topology.faces[dst.key()];
            assert_eq!(face.orientation != from.orientation, f.reversed);
            if f.source.space() == Space::Tool {
                assert!(wall.replace(f).is_none());
                assert_eq!(face.orientation, Orientation::Reversed);
                assert_eq!(
                    out.geometry.surfaces[face.surface_index].surface_type(),
                    SurfaceKind::Cylinder
                );
                assert_eq!(out.topology.rounded_bore, Some(face.surface_index));
            }
        }
        assert_eq!(retained.len(), 7);
        assert_eq!(disks.len(), 2);
        for disk in &disks {
            let cap = fragments
                .iter()
                .find(|f| f.source == disk.source && f.output.is_some())
                .unwrap();
            assert_eq!(
                out.topology.faces[cap.output.unwrap().key()]
                    .inner_loops
                    .len(),
                1
            );
        }
        let wall = wall.unwrap();
        assert_eq!(
            fragments.iter().filter(|f| f.source == wall.source).count(),
            3
        );
        if segments == 24 {
            let disk = disks
                .iter()
                .find(|d| d.part.key() == wall.part.key())
                .expect("A0 collision");
            assert_ne!(disk.part, wall.part);
            assert_eq!(disk.part.space(), Space::SplitStock);
            assert_eq!(wall.part.space(), Space::SplitTool);
        }
        if let Some(old) = previous {
            assert!(history.origin(old).is_none());
        }
        previous = wall.output;
    }
}

#[test]
fn second_cut_tracks_only_the_new_reversal() {
    let stock = make_cube(20., 10., 6.);
    let first = difference_exact(&stock, &cutter(4., 1.5, 24), 24).unwrap();
    let prev = first.history.unwrap();
    let wall = prev
        .fragments()
        .iter()
        .find(|f| f.reversed)
        .unwrap()
        .output
        .unwrap();
    let second =
        difference_exact(first.result.as_brep().unwrap(), &cutter(16., 1.5, 24), 24).unwrap();
    let h = second.history.unwrap();
    let t = &second.result.as_brep().unwrap().topology;
    let prior = h
        .fragments()
        .iter()
        .find(|f| f.source.space() == Space::Stock && f.source.key() == wall.key())
        .unwrap();
    assert!(!prior.reversed);
    assert_ne!(wall, prior.source);
    assert_eq!(
        Some(t.faces[prior.output.unwrap().key()].surface_index),
        t.rounded_bore
    );
    let new = h.fragments().iter().find(|f| f.reversed).unwrap();
    assert_eq!(new.source.space(), Space::Tool);
    for rim in h.rims() {
        assert_eq!(Some(rim.wall), new.output);
        assert!((rim.circle.center.x - 16.).abs() < 1e-12);
        assert!(prev.origin(rim.cap).is_none());
    }
    assert_eq!(
        t.additional_rounded_bores,
        [t.faces[new.output.unwrap().key()].surface_index]
    );
}

#[test]
fn a_disjoint_tool_cannot_inherit_a_previous_cut_record() {
    let stock = make_cube(10., 10., 6.);
    let first = difference_exact(&stock, &cutter(5., 2., 24), 24).unwrap();
    let unchanged =
        difference_exact(first.result.as_brep().unwrap(), &cutter(20., 2., 24), 24).unwrap();
    assert_eq!(unchanged.report.faces, first.report.faces);
    assert!(matches!(
        unchanged.history,
        Err(HistoryError::UnsupportedCut)
    ));
}

#[test]
fn touching_a_previous_bore_preserves_exact_mode_refusal() {
    let plate = make_cube(20., 10., 6.);
    let first = difference_exact(&plate, &cutter(5., 2., 24), 24).unwrap();
    let stock = first.result.as_brep().unwrap();
    let tangent = cutter(9., 2., 24);
    let expected =
        boolean_op_reported_exact(stock, &tangent, BooleanOp::Difference, 24).unwrap_err();
    assert_eq!(difference_exact(stock, &tangent, 24).unwrap_err(), expected);
}

#[test]
fn wall_and_cap_origins_survive_a_common_rigid_pose() {
    for angle in [0.13, -0.42, 1.1] {
        let pose = Transform::rotation_y(angle)
            .then(&Transform::rotation_z(0.37))
            .then(&Transform::translation(-7., 11., 3.));
        let mut stock = make_cube(10., 10., 6.);
        let mut tool = cutter(4.5, 1.75, 48);
        for solid in [&mut stock, &mut tool] {
            for v in solid.topology.vertices.values_mut() {
                v.point = pose.apply_point(&v.point);
            }
            for s in &mut solid.geometry.surfaces {
                *s = s.transform(&pose);
            }
        }
        let cut = difference_exact(&stock, &tool, 48).unwrap();
        let h = cut.history.unwrap();
        let body = cut.result.as_brep().unwrap();
        let t = &body.topology;
        let wall = h.fragments().iter().find(|f| f.reversed).unwrap();
        for (rim, z) in h.rims().iter().zip([0., 6.]) {
            let center = pose.apply_point(&solidgrad_math::Point3::new(4.5, 5., z));
            assert!((rim.circle.center - center).norm() < 1e-10);
            assert!((rim.axial - z - 1.).abs() < 1e-10);
            assert_eq!(Some(rim.wall), wall.output);
        }
        let wall_loop = t.faces[wall.output.unwrap().key()].outer_loop;
        let mut cap_heights = Vec::new();
        for f in h
            .fragments()
            .iter()
            .filter(|f| f.source.space() == Space::Stock)
        {
            let Some(id) = f.output else { continue };
            let cap = &t.faces[id.key()];
            for &ring in &cap.inner_loops {
                let plane =
                    &stock.geometry.surfaces[stock.topology.faces[f.source.key()].surface_index];
                let plane = plane
                    .as_any()
                    .downcast_ref::<solidgrad_geom::Plane>()
                    .unwrap();
                let axis = pose.apply_point(&solidgrad_math::Point3::new(4.5, 5., 1.))
                    - pose.apply_point(&solidgrad_math::Point3::new(4.5, 5., 0.));
                let bottom = pose.apply_point(&solidgrad_math::Point3::new(4.5, 5., 0.));
                cap_heights.push((plane.origin - bottom).dot(axis));
                for edge in t.loop_half_edges(ring) {
                    let twin = t.half_edges[edge].twin.unwrap();
                    assert_eq!(t.half_edges[twin].loop_id, Some(wall_loop));
                    let point = t.vertices[t.half_edges[edge].origin].point;
                    assert!((point - plane.origin).dot(plane.normal_dir.as_ref()).abs() < 1e-8);
                    assert!(((point - bottom).cross(axis).norm() - 1.75).abs() < 1e-8);
                }
            }
        }
        cap_heights.sort_by(f64::total_cmp);
        assert_eq!(cap_heights.len(), 2);
        assert!(cap_heights[0].abs() < 1e-8 && (cap_heights[1] - 6.).abs() < 1e-8);
    }
}

fn posed_tool(angle: f64, overhang: f64) -> BRepSolid {
    let mut tool = make_cylinder(2., 8., 24);
    let pose = Transform::translation(5., 5., -overhang).then(&Transform::rotation_z(angle));
    for v in tool.topology.vertices.values_mut() {
        v.point = pose.apply_point(&v.point);
    }
    for s in &mut tool.geometry.surfaces {
        *s = s.transform(&pose);
    }
    tool
}

#[test]
fn cap_grid_and_inserted_seam_have_distinct_motion() {
    use solidgrad_booleans::history::StationKind::*;
    use solidgrad_math::{Point3, Vec3};
    let plate = make_cube(10., 10., 6.);
    let sample = |angle: f64| {
        let cut = difference_exact(&plate, &posed_tool(angle, 1.), 24).unwrap();
        let history = cut.history.unwrap();
        let t = &cut.result.as_brep().unwrap().topology;
        let mut points = Vec::new();
        for (rim, height) in history.rims().iter().zip([0., 6.]) {
            assert_eq!(
                history.origin(rim.cap).unwrap().source.space(),
                Space::Stock
            );
            assert_eq!(
                history.origin(rim.wall).unwrap().source.space(),
                Space::Tool
            );
            assert_eq!(rim.tool_range, [0., 8.]);
            assert_eq!(rim.axial, 1. + height);
            assert_eq!(rim.weld_tolerance, 1e-6);
            assert_eq!(rim.circle.center, Point3::new(5., 5., height));
            assert!((rim.circle.radius - 2.).abs() <= 2. * f64::EPSILON);
            let mut grid = Vec::new();
            let mut seam = None;
            let mut ids = HashSet::new();
            for s in rim.stations() {
                assert!(ids.insert(s.vertex));
                let p = t.vertices[s.vertex].point;
                let edge = &t.half_edges[s.cap_edge];
                assert_eq!(edge.origin, s.vertex);
                assert_eq!(edge.twin, Some(s.wall_edge));
                assert_eq!(t.half_edge_dest(s.wall_edge), s.vertex);
                assert_eq!(
                    t.half_edges[s.wall_edge].loop_id,
                    Some(t.faces[rim.wall.key()].outer_loop)
                );
                if s.kind != Seam {
                    grid.push(p);
                }
                if s.kind != Grid {
                    assert!(seam.replace(p).is_none());
                    assert_eq!(s.kind, if angle == 0. { GridAndSeam } else { Seam });
                }
            }
            let p = seam.unwrap();
            let expected = Point3::new(5. + 2. * angle.cos(), 5. + 2. * angle.sin(), height);
            assert!((p - expected).norm() < 1e-10);
            assert_eq!(grid.len(), 100);
            points.push((grid, p));
        }
        points
    };
    let aligned = sample(0.);
    let h = 1e-5;
    for angle in [0.017, -0.21, 0.42, -0.0002, 0.0002] {
        let plus = sample(angle + h);
        let minus = sample(angle - h);
        let tangent = Vec3::new(-2. * angle.sin(), 2. * angle.cos(), 0.);
        for k in 0..2 {
            for other in [&plus[k].0, &minus[k].0] {
                for (a, b) in aligned[k].0.iter().zip(other) {
                    assert!((*a - *b).norm() < 1e-10);
                }
            }
            let velocity = (plus[k].1 - minus[k].1) / (2. * h);
            assert!((velocity - tangent).norm() < 1e-8);
        }
    }
}

#[test]
fn either_side_of_the_seam_keeps_the_bore_analytic() {
    use solidgrad_booleans::history::StationKind;
    let plate = make_cube(10., 10., 6.);
    // Radius 2. The first offset is inside the 1e-6 fine weld. The next
    // three are distinct but inside the coarse repair radius.
    for spin in [1e-7, 5.5e-7, 1e-5, 7e-4, 8e-4] {
        for angle in [-spin, spin] {
            let tool = posed_tool(angle, 1.);
            let (plain, ordinary) =
                boolean_op_reported_exact(&plate, &tool, BooleanOp::Difference, 24).unwrap();
            let cut = difference_exact(&plate, &tool, 24).unwrap();
            assert_eq!(cut.report.fidelity, ordinary.fidelity);
            assert!(!ordinary.degraded_p(), "spin {angle}");
            assert_eq!((ordinary.open_edges, ordinary.overused_edges), (0, 0));
            assert_eq!(ordinary.faces, 7);
            let mesh = plain.to_mesh(24);
            let t = &plain.as_brep().unwrap().topology;
            assert_eq!(t.half_edges.len(), 2 * t.edges.len());
            for (id, e) in &t.half_edges {
                let twin = &t.half_edges[e.twin.unwrap()];
                assert_eq!(twin.twin, Some(id));
                assert_eq!(twin.origin, t.half_edge_dest(id));
            }
            let volume = solidgrad_booleans::mesh_signed_volume(&mesh);
            // The 100-gon inscribed in the r=2 circle underestimates the
            // removed volume by <0.05 mm³. One extra seam reduces that error.
            let exact = 600. - 24. * std::f64::consts::PI;
            assert!((volume - exact).abs() < 0.05, "{angle} {volume}");
            if spin == 1e-7 {
                assert!(matches!(cut.history, Err(HistoryError::AmbiguousRim)));
                continue;
            }
            let history = cut.history.unwrap_or_else(|e| panic!("{angle} {e:?}"));
            for rim in history.rims() {
                let stations = rim.stations();
                assert_eq!(stations.len(), 101);
                assert_eq!(
                    stations
                        .iter()
                        .filter(|s| s.kind == StationKind::Grid)
                        .count(),
                    100
                );
                let seam = stations
                    .iter()
                    .find(|s| s.kind == StationKind::Seam)
                    .unwrap();
                let p = cut.result.as_brep().unwrap().topology.vertices[seam.vertex].point;
                assert!((p.y - (5. + 2. * angle.sin())).abs() < 1e-10);
            }
        }
    }
}

#[test]
fn inserting_a_near_seam_keeps_the_previous_bore_intact() {
    let stock = make_cube(20., 10., 6.);
    let first = difference_exact(&stock, &cutter(15., 1.5, 24), 24).unwrap();
    let body = first.result.as_brep().unwrap();
    for angle in [-0.0003, 0.0003] {
        let second = difference_exact(body, &posed_tool(angle, 1.), 24).unwrap();
        assert_eq!(second.report.faces, 8);
        let history = second.history.unwrap();
        let t = &second.result.as_brep().unwrap().topology;
        for rim in history.rims() {
            assert_eq!(rim.stations().len(), 101);
            assert_eq!(t.faces[rim.cap.key()].inner_loops.len(), 2);
        }
        assert_eq!(t.additional_rounded_bores.len(), 1);
    }
}

#[test]
fn a_degraded_near_end_cut_has_no_analytic_history() {
    let plate = make_cube(10., 10., 6.);
    let cut = difference_exact(&plate, &posed_tool(0., 1e-5), 24).unwrap();
    assert!(cut.report.degraded_p());
    assert!(matches!(cut.history, Err(HistoryError::InvalidResult)));
}

#[test]
fn coincident_tool_end_and_stock_cap_are_an_ambiguous_branch() {
    let plate = make_cube(10., 10., 6.);
    // Moving the tool out of the plate leaves the stock plane in charge.
    // Moving it in produces a blind floor driven by the tool instead.
    for overhang in [0., 5e-8, 7e-7, 2., 2. - 7e-7] {
        let cut = difference_exact(&plate, &posed_tool(0., overhang), 24).unwrap();
        assert!(!cut.report.degraded_p());
        assert!(matches!(cut.history, Err(HistoryError::AmbiguousRim)));
    }
    for overhang in [0.02, 1.98] {
        let cut = difference_exact(&plate, &posed_tool(0., overhang), 24).unwrap();
        let history = cut.history.unwrap();
        for (rim, height) in history.rims().iter().zip([0., 6.]) {
            assert!((rim.axial - height - overhang).abs() < 1e-12);
            assert!((rim.circle.center.z - height).abs() < 1e-12);
        }
    }
}
