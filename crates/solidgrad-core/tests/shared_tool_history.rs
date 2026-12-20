//! Shared operands must retain both instance and primitive identity.
use solidgrad::solidgrad_booleans::history::{HistoryError, Space, StationKind};
use solidgrad_core::{Expr, NodeOp, Program, ProgramSpec};
use std::collections::HashSet;

const SHARED: &str = include_str!("fixtures/shared_tool.json");

fn spec() -> ProgramSpec {
    serde_json::from_str(SHARED).unwrap()
}

#[test]
fn repeated_edits_and_swapped_tools_keep_the_actual_parents() {
    for order in [[1, 2], [2, 1]] {
        let mut graph = spec();
        graph.nodes[4] = NodeOp::Difference { a: 3, b: order[0] };
        graph.nodes[5] = NodeOp::Difference { a: 4, b: order[1] };
        let program = Program::from_spec(graph).unwrap();
        let mut stale = None;
        for theta in [[1.5, 4.], [1.5, 4.], [1.25, 16.], [1.7, 5.1], [1.5, 4.]] {
            let build = program.build_with_history(&theta).unwrap();
            let first = build.cut(4).unwrap();
            let second = build.cut(5).unwrap();
            let mut links = HashSet::new();
            for f in second.fragments() {
                let input = build.input(5, f.source).unwrap();
                if f.source.space() == Space::Stock {
                    assert_eq!((input.operand, input.base), (4, 4));
                    let previous = input.previous.unwrap();
                    assert_eq!(previous.key(), f.source.key());
                    assert!(first.origin(previous).is_some());
                    assert!(second.origin(previous).is_none());
                    links.insert(previous);
                }
            }
            assert_eq!(links.len(), 7);
            assert_eq!(
                links,
                first.fragments().iter().filter_map(|f| f.output).collect()
            );
            let rims = build.rims(5).unwrap();
            assert_eq!(rims.len(), 4);
            let t = &build.solids()[5].as_brep().unwrap().topology;
            let mut vertices = HashSet::new();
            for (i, rim) in rims.iter().enumerate() {
                let at = 4 + i / 2;
                assert_eq!(rim.created_at, at);
                let op = build.cut(at).unwrap();
                let tool = op.origin(rim.original.wall).unwrap().source;
                let link = build.input(at, tool).unwrap();
                assert_eq!(
                    (link.operand, link.base, link.previous),
                    (order[i / 2], 0, None)
                );
                let x = if link.operand == 1 {
                    theta[1]
                } else {
                    20. - theta[1]
                };
                assert!((rim.original.circle.center.x - x).abs() < 1e-12);
                assert!((rim.original.circle.radius - theta[0]).abs() < 1e-12);
                assert!(build.input(9 - at, tool).is_err());
                assert!(build.input(at, rim.original.wall).is_err());
                assert_eq!(second.origin(rim.wall).unwrap().reversed, at == 5);
                assert!(second.origin(rim.cap).is_some());
                let src = &build.solids()[at].as_brep().unwrap().topology;
                assert_eq!(rim.stations.len(), rim.original.stations().len());
                for (p, q) in rim.original.stations().iter().zip(&rim.stations) {
                    assert!(vertices.insert(q.vertex));
                    assert_eq!(src.vertices[p.vertex].point, t.vertices[q.vertex].point);
                    assert_eq!(q.kind, p.kind);
                    let cap = &t.half_edges[q.cap_edge];
                    let wall = &t.half_edges[q.wall_edge];
                    assert_eq!(cap.origin, q.vertex);
                    assert_eq!(cap.twin, Some(q.wall_edge));
                    assert_eq!(wall.twin, Some(q.cap_edge));
                    assert_eq!(wall.loop_id, Some(t.faces[rim.wall.key()].outer_loop));
                    assert!(t.faces[rim.cap.key()]
                        .inner_loops
                        .contains(&cap.loop_id.unwrap()));
                }
            }
            let source = second.origin(rims[0].wall).unwrap().source;
            let edge = rims[0].original.stations()[0].wall_edge;
            if let Some(old) = stale {
                assert_eq!(build.input(5, old), Err(HistoryError::IncompleteLineage));
                assert!(second.copied_wall_edge(old, edge).is_none());
            }
            assert!(second
                .copied_wall_edge(rims[0].original.wall, edge)
                .is_none());
            stale = Some(source);

            let plain = program.build_all_solids(&theta).unwrap();
            for at in [4, 5] {
                let a = &plain[at];
                let b = &build.solids()[at];
                assert_eq!(a.fidelity(), b.fidelity());
                assert_eq!(a.names().unwrap().faces, b.names().unwrap().faces);
                let (m, n) = (a.to_mesh(32), b.to_mesh(32));
                assert_eq!(m.vertices, n.vertices);
                assert_eq!(m.normals, n.normals);
                assert_eq!(m.indices, n.indices);
                assert_eq!(m.face_ids, n.face_ids);
            }
        }
    }
}

#[test]
fn earlier_inserted_seam_survives_resplitting_both_caps() {
    let c = Expr::constant;
    for angle in [-0.02, 0.02] {
        let mut graph = spec();
        graph.nodes.insert(
            1,
            NodeOp::Rotate {
                target: 0,
                x_deg: c(0.),
                y_deg: c(0.),
                z_deg: c(angle),
            },
        );
        let NodeOp::Translate { target, .. } = &mut graph.nodes[2] else {
            unreachable!()
        };
        *target = 1;
        graph.nodes[5] = NodeOp::Difference { a: 4, b: 2 };
        graph.nodes[6] = NodeOp::Difference { a: 5, b: 3 };
        graph.output = 6;
        let program = Program::from_spec(graph).unwrap();
        let build = program.build_with_history(&[1.5, 4.]).unwrap();
        let rims = build.rims(6).unwrap();
        for rim in &rims {
            let seam = if rim.created_at == 5 {
                StationKind::Seam
            } else {
                StationKind::GridAndSeam
            };
            let special: Vec<_> = rim
                .stations
                .iter()
                .map(|p| p.kind)
                .filter(|k| *k != StationKind::Grid)
                .collect();
            assert_eq!(special, [seam]);
            let cut = build.cut(rim.created_at).unwrap();
            let source = cut.origin(rim.original.wall).unwrap().source;
            assert_eq!(build.input(rim.created_at, source).unwrap().base, 0);
        }
    }
}

#[test]
fn coincident_supports_on_separate_branches_have_opposite_motions() {
    // Drill two independent copies at x and 20-x. Move one plate clear
    // before combining them, so both operands really are evaluated at x=10.
    let c = Expr::constant;
    let mut graph = spec();
    graph.nodes[5] = NodeOp::Difference { a: 3, b: 2 };
    graph.nodes.push(NodeOp::Translate {
        target: 5,
        x: c(0.),
        y: c(0.),
        z: c(12.),
    });
    graph.nodes.push(NodeOp::Union { a: 4, b: 6 });
    graph.output = 7;
    let program = Program::from_spec(graph).unwrap();
    let theta = [1.5, 10.];
    let build = program.build_with_history(&theta).unwrap();
    let mut centers = Vec::new();
    for (at, sign) in [(4, 1.), (5, -1.)] {
        let cut = build.cut(at).unwrap();
        let wall = cut.rims()[0].wall;
        centers.push(cut.rims()[0].circle.center);
        let source = cut.origin(wall).unwrap().source;
        let link = build.input(at, source).unwrap();
        assert!(build.input(9 - at, source).is_err());
        assert_eq!(link.base, 0);
        let NodeOp::Translate { x, .. } = &program.spec().nodes[link.operand] else {
            unreachable!()
        };
        assert_eq!(x.eval_dual(&theta, 1).unwrap().unwrap().dual, sign);
    }
    assert_eq!(centers[0], centers[1]);
    assert!(build.rims(7).is_err());
}

#[test]
fn preserve_errors_and_refuse_missing_history() {
    let program = Program::from_json(SHARED).unwrap();
    let theta = [1.5, 8.5]; // tangent bores
    let plain = program.build_solid(&theta).err().unwrap();
    let recorded = program.build_with_history(&theta).err().unwrap();
    assert_eq!(plain.to_string(), recorded.to_string());

    let mut graph = spec();
    let NodeOp::Translate { x, .. } = &mut graph.nodes[2] else {
        unreachable!()
    };
    *x = Expr::constant(30.);
    let program = Program::from_spec(graph).unwrap();
    let build = program.build_with_history(&[1.5, 4.]).unwrap();
    assert!(build.cut(4).is_ok());
    assert_eq!(build.rims(5).unwrap_err(), HistoryError::UnsupportedCut);
}

#[test]
fn a_third_cut_maps_both_surviving_wall_cycles() {
    let c = Expr::constant;
    let mut graph = spec();
    graph.nodes.push(NodeOp::Translate {
        target: 0,
        x: c(10.),
        y: c(5.),
        z: c(-1.),
    });
    graph.nodes.push(NodeOp::Difference { a: 5, b: 6 });
    graph.output = 7;
    let program = Program::from_spec(graph).unwrap();
    let build = program.build_with_history(&[1.5, 4.]).unwrap();
    let rims = build.rims(7).unwrap();
    assert_eq!(rims.len(), 6);
    let t = &build.solids()[7].as_brep().unwrap().topology;
    let mut walls = HashSet::new();
    for rim in rims {
        walls.insert(rim.wall);
        let src = &build.solids()[rim.created_at].as_brep().unwrap().topology;
        for (old, new) in rim.original.stations().iter().zip(&rim.stations) {
            assert_eq!(src.vertices[old.vertex].point, t.vertices[new.vertex].point);
            assert_eq!(
                t.half_edges[new.wall_edge].loop_id,
                Some(t.faces[rim.wall.key()].outer_loop)
            );
        }
    }
    assert_eq!(walls.len(), 3);
}
