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
