//! Check both sides of each recorded link, including rigid placements
//! before the cut, split circular supports and repeated builds.
use solidgrad::solidgrad_booleans::history::{HistoryError, Space};
use solidgrad_core::{Capture, Expr, NodeOp, Program, ProgramSpec, SegmentSpec};
use std::collections::HashSet;
use std::sync::Arc;

fn spec(split: bool) -> ProgramSpec {
    let mut s: ProgramSpec =
        serde_json::from_str(include_str!("fixtures/slot_inertia.json")).unwrap();
    if split {
        let NodeOp::Extrude { profile, .. } = &mut s.nodes[0] else {
            unreachable!()
        };
        for i in [3, 1] {
            let SegmentSpec::Arc {
                start,
                end,
                center,
                ccw,
            } = profile.segments.remove(i)
            else {
                unreachable!()
            };
            let a = Box::new(center[0].clone());
            let b = Box::new(Expr::param(0));
            let x = if i == 1 {
                Expr::Add { a, b }
            } else {
                Expr::Sub { a, b }
            };
            let mid = [x, Expr::constant(0.)];
            profile.segments.insert(
                i,
                SegmentSpec::Arc {
                    start: mid.clone(),
                    end,
                    center: center.clone(),
                    ccw,
                },
            );
            profile.segments.insert(
                i,
                SegmentSpec::Arc {
                    start,
                    end: mid,
                    center,
                    ccw,
                },
            );
        }
    }
    s
}

#[test]
fn placed_slot_keys_survive_assembly_but_never_cross_builds() {
    for split in [false, true] {
        let mut s = spec(split);
        s.nodes.pop();
        for target in [3, 2] {
            s.nodes.push(NodeOp::RotateAxis {
                target,
                axis: [1., 0., 0.].map(Expr::constant),
                origin: [0., 0., 0.].map(Expr::constant),
                angle_deg: Expr::constant(17.),
            });
        }
        s.nodes.push(NodeOp::Difference { a: 4, b: 5 });
        s.output = 6;
        let p = Program::from_spec(s).unwrap();
        let mut old = None;
        for theta in [[1., 6., 0., 0.], [1.3, 5.7, 25., 0.32], [1., 6., 0., 0.]] {
            let build = p.build_with_history(&theta).unwrap();
            let slot = build.slot(6).unwrap();
            assert!(matches!(build.cut(6), Err(HistoryError::UnsupportedCut)));
            let out = &build.solids()[6].as_brep().unwrap().topology;
            let mut owners = HashSet::new();
            let mut outputs = HashSet::new();
            for f in slot.faces() {
                assert!(owners.insert(f.source));
                assert!(outputs.insert(f.output.key()));
                assert_eq!(slot.origin(f.output), Some(f.source));
                assert_eq!(slot.origin(f.source), None);
                assert_eq!(
                    build.input(6, f.output),
                    Err(HistoryError::IncompleteLineage)
                );
                let from = build.input(6, f.source).unwrap();
                let tool = f.source.space() == Space::Tool;
                assert_eq!(
                    (from.operand, from.base),
                    if tool { (5, 0) } else { (4, 3) }
                );
                let src =
                    &build.solids()[from.base].as_brep().unwrap().topology.faces[f.source.key()];
                let dst = &out.faces[f.output.key()];
                assert_eq!(src.orientation != dst.orientation, tool);
                assert_eq!(src.sketch_arc_steps, dst.sketch_arc_steps);
                assert_eq!(
                    dst.inner_loops.len(),
                    usize::from(slot.caps().contains(&f.output))
                );
            }
            assert_eq!(outputs.len(), out.faces.len());
            assert_eq!(owners.len(), if split { 12 } else { 10 });
            for cap in slot.caps() {
                assert_eq!(slot.origin(cap).unwrap().space(), Space::Stock);
            }
            if let Some((source, output)) = old {
                assert_eq!(build.input(6, source), Err(HistoryError::IncompleteLineage));
                assert_eq!(slot.origin(output), None);
            }
            old = Some((slot.faces()[0].source, slot.faces()[0].output));
        }
    }
}

#[test]
fn shared_stock_and_tool_parameter_agrees_with_fresh_captures() {
    let mut s = spec(true);
    let NodeOp::Cube { sx, .. } = &mut s.nodes[3] else {
        unreachable!()
    };
    *sx = Expr::Add {
        a: Box::new(Expr::constant(19.)),
        b: Box::new(Expr::param(0)),
    };
    let p = Arc::new(Program::from_spec(s).unwrap());
    let capture = |r, grad| {
        Capture::new_with_options(p.clone(), vec![r, 6., 17., 0.2], 48, 2, None, grad).unwrap()
    };
    let grad = capture(1., true);
    let value = capture(1., false);
    assert_eq!(grad.positions(), value.positions());
    assert_eq!(grad.triangles(), value.triangles());
    assert_eq!(
        grad.plate_inertia().unwrap(),
        value.plate_inertia().unwrap()
    );
    assert!(value.plate_inertia_jacobian().is_err());
    assert!(value.plate_inertia_pullback([0.; 6]).is_err());
    let weights = [0.3, -0.7, 0.4, -0.2, 0.8, -0.5];
    let g = grad.plate_inertia_pullback(weights).unwrap();
    let edited = capture(1.1, true);
    assert_ne!(edited.plate_inertia_pullback(weights).unwrap(), g);
    assert_eq!(grad.plate_inertia_pullback(weights).unwrap(), g);
    for (row, rate) in grad.plate_inertia_jacobian().unwrap().iter().zip(g) {
        let reference: f64 = row.iter().zip(weights).map(|(a, b)| a * b).sum();
        assert!((rate - reference).abs() < 1e-9 * reference.abs().max(1.));
    }
    let h = 1e-4;
    let lo = capture(1. - h, false).plate_inertia().unwrap();
    let hi = capture(1. + h, false).plate_inertia().unwrap();
    for (j, d) in grad.plate_inertia_jacobian().unwrap()[0].iter().enumerate() {
        let fd = (hi[j] - lo[j]) / (2. * h);
        assert!((fd - d).abs() < 1e-6 * d.abs().max(1.), "{j}: {fd} vs {d}");
    }
}

#[test]
fn disjoint_and_near_tangent_do_not_inherit_a_successful_record() {
    let p = Program::from_spec(spec(false)).unwrap();
    assert!(p
        .build_with_history(&[1., 6., 0., 0.])
        .unwrap()
        .slot(4)
        .is_ok());
    let disjoint = p.build_with_history(&[1., 6., 0., 20.]).unwrap();
    assert!(matches!(
        disjoint.slot(4),
        Err(HistoryError::UnsupportedCut)
    ));
    assert!(p.build_with_history(&[1., 6., 0., 6. - 1e-9]).is_err());
}

#[test]
fn transverse_openings_retain_disjoint_stock_and_tool_intervals() {
    use std::collections::HashMap;
    for split in [false, true] {
        let p = Program::from_spec(spec(split)).unwrap();
        for penetration in [0.0001, 0.1] {
            for sign in [1., -1.] {
                let theta = [1., 6., 0., sign * (6. + penetration)];
                let build = p.build_with_history(&theta).unwrap();
                let record = build.slot(4).unwrap();
                let out = &build.solids()[4].as_brep().unwrap().topology;
                assert!(out.split_arc_opening);
                assert!(out.faces.values().all(|f| f.inner_loops.is_empty()));
                assert_eq!(record.faces().len(), out.faces.len());
                assert_eq!(record.trims().len() + 2, out.faces.len());
                assert_eq!(out.faces.len(), if split { 13 } else { 12 });
                for (id, h) in &out.half_edges {
                    let twin = &out.half_edges[h.twin.unwrap()];
                    assert_eq!(twin.twin, Some(id));
                    assert_eq!(twin.origin, out.half_edge_dest(id));
                }
                let mut parents = HashMap::new();
                let mut outputs = HashSet::new();
                for trim in record.trims() {
                    let [a, b] = trim.interval;
                    let face = trim.face;
                    assert_eq!(a < b, face.source.space() == Space::Stock);
                    assert_eq!(record.origin(face.output), Some(face.source));
                    assert!(outputs.insert(face.output));
                    build.input(4, face.source).unwrap();
                    parents
                        .entry(face.source)
                        .or_insert_with(Vec::new)
                        .push([a.min(b), a.max(b)]);
                }
                let half = (penetration * (2. - penetration)).sqrt();
                let mut duplicated = HashSet::new();
                for (parent, mut spans) in parents {
                    if spans.len() == 1 {
                        continue;
                    }
                    assert_eq!(spans.len(), 2);
                    assert!(duplicated.insert(parent.space()));
                    spans.sort_by(|a, b| a[0].total_cmp(&b[0]));
                    assert_eq!(spans[0][0], 0.);
                    assert_eq!(spans[1][1], 1.);
                    let gap = spans[1][0] - spans[0][1];
                    let expected = if parent.space() == Space::Stock {
                        2. * half / 15.
                    } else {
                        2. * half.atan2(1. - penetration) / std::f64::consts::PI
                    };
                    assert!((gap - expected).abs() < 1e-11);
                }
                assert!(duplicated.contains(&Space::Stock));
                assert_eq!(duplicated.contains(&Space::Tool), !split);
            }
        }
    }
}

#[test]
fn redundant_arc_junctions_partition_the_retained_angle_without_a_sliver_face() {
    let p = Arc::new(Program::from_spec(spec(true)).unwrap());
    for d in [0.9_f64, 0.9999] {
        for sign in [-1., 1.] {
            let mut captures = Vec::new();
            for gap in [-2e-6, -5e-7, 0., 5e-7, 2e-6] {
                let angle = sign * (d - gap).acos().to_degrees();
                let theta = [1., 6., angle, 10. - d - 3. * (d - gap)];
                let build = p.build_with_history(&theta).unwrap();
                let record = build.slot(4).unwrap();
                let pair = record.joined_arcs().unwrap();
                assert_ne!(pair[0], pair[1]);
                let pieces: Vec<_> = record
                    .trims()
                    .iter()
                    .filter(|t| pair.contains(&t.face.source))
                    .collect();
                assert_eq!(pieces.len(), if gap > 0. { 3 } else { 2 });
                let mut outputs = HashSet::new();
                let mut angle = 0.;
                for t in pieces {
                    build.input(4, t.face.source).unwrap();
                    outputs.insert(t.face.output);
                    let [hi, lo] = t.interval;
                    assert!(hi > lo && hi <= 1. && lo >= 0.);
                    angle += (hi - lo) * std::f64::consts::FRAC_PI_2;
                }
                assert_eq!(outputs.len(), 2);
                assert!((angle - (std::f64::consts::PI - 2. * d.acos())).abs() < 1e-11);
                let h = Capture::new(p.clone(), theta.to_vec(), 48, 2, None).unwrap();
                assert!(
                    (h.plate_moments_jacobian().unwrap()[3][0] - 20. * (1. - d * d).sqrt()).abs()
                        < 1e-10
                );
                captures.push(h);
            }
            assert!(captures.iter().all(|h| captures[0].same_mesh_layout(h)));
        }
    }
}

#[test]
fn wider_station_motion_needs_history_and_matching_connectivity() {
    let theta = |gap: f64| {
        let a = (0.9999 - gap).acos();
        vec![1., 6., a.to_degrees(), 10. - 0.9999 - 3. * a.cos()]
    };
    let close = |a: &[[f64; 3]], b: &[[f64; 3]]| {
        assert_eq!(a.len(), b.len());
        assert!(a
            .iter()
            .flatten()
            .zip(b.iter().flatten())
            .all(|(x, y)| (x - y).abs() < 1e-10));
    };
    for split in [true, false] {
        let p = Arc::new(Program::from_spec(spec(split)).unwrap());
        let moved = theta(-2e-5);
        let fresh = |t: Vec<f64>, n| Capture::new(p.clone(), t, n, 2, None).unwrap();
        let base = fresh(theta(0.), 48);
        let other = fresh(moved.clone(), 48);
        assert!(base.same_mesh_layout(&other));
        let plain = Capture::new_with_options(p.clone(), theta(0.), 48, 2, None, false).unwrap();
        assert!(plain.evaluate_frozen_at(&moved).is_err());
        assert!(plain.evaluate_frozen_normals_at(&moved).is_err());

        // This higher resolution flips triangles even though the
        // B-rep and individual angular sample instructions agree.
        let dense = fresh(theta(0.), 128);
        let dense_edit = fresh(moved.clone(), 128);
        assert_eq!(dense.signature(), dense_edit.signature());
        assert!(!dense.same_mesh_layout(&dense_edit));
        for err in [
            dense.evaluate_frozen_at(&moved),
            dense.evaluate_frozen_normals_at(&moved),
        ] {
            assert!(err.unwrap_err().to_string().contains("recapture the mesh"));
        }
        close(
            &dense_edit.evaluate_frozen_at(&moved).unwrap(),
            dense_edit.positions(),
        );
        if split {
            let changed = theta(2e-5);
            assert_ne!(base.signature(), fresh(changed.clone(), 48).signature());
            assert!(matches!(
                base.evaluate_frozen_at(&changed),
                Err(solidgrad_core::CoreError::TopologyChanged { .. })
            ));
        }
        // Rejecting an edit leaves the capture usable in either direction.
        close(&base.evaluate_frozen_at(&moved).unwrap(), other.positions());
        close(
            &base.evaluate_frozen_normals_at(&moved).unwrap(),
            other.corner_normals(),
        );
        close(
            &other.evaluate_frozen_at(&theta(0.)).unwrap(),
            base.positions(),
        );
        close(
            &other.evaluate_frozen_normals_at(&theta(0.)).unwrap(),
            base.corner_normals(),
        );
    }
}

#[test]
fn clipped_lines_keep_source_coordinates_and_missing_walls_have_provenance() {
    for split in [false, true] {
        let p = Arc::new(Program::from_spec(spec(split)).unwrap());
        let turn = 15_f64.to_radians();
        let theta = |k: f64| vec![1., 6., 15., 10. - k * turn.sin() - 3. * turn.cos()];
        let mut discarded = None;
        for (k, lines) in [(-1.25, 2), (0.5, 1)] {
            let t = theta(k);
            let build = p.build_with_history(&t).unwrap();
            let record = build.slot(4).unwrap();
            assert_eq!(
                record.discarded_walls().len(),
                lines - 1 + usize::from(split)
            );
            if let Some(old) = discarded {
                assert!(build.input(4, old).is_err());
            }
            for &face in record.discarded_walls() {
                assert_eq!(face.space(), Space::Tool);
                assert!(!record.faces().iter().any(|f| f.source == face));
                let src = build.input(4, face).unwrap();
                assert_eq!(src.base, 0);
                discarded = Some(face);
            }
            let mut clipped = 0;
            for trim in record.trims() {
                let key = trim.face.source;
                if key.space() != Space::Tool {
                    continue;
                }
                let operand = build.input(4, key).unwrap().operand;
                let tool = build.solids()[operand].as_brep().unwrap();
                let face = &tool.topology.faces[key.key()];
                if face.sketch_arc_steps.is_some() || trim.interval == [1., 0.] {
                    continue;
                }
                // The bottom line runs from -3 to 3, the top in reverse.
                let bottom = face.surface_index == 0;
                let v = if bottom { -1. } else { 1. };
                let u = (10. - t[3] + v * turn.sin()) / turn.cos();
                let expected = if bottom {
                    [(u + 3.) / 6., 0.]
                } else {
                    [1., (3. - u) / 6.]
                };
                for (a, b) in trim.interval.into_iter().zip(expected) {
                    assert!((a - b).abs() < 1e-12);
                }
                clipped += 1;
            }
            assert_eq!(clipped, lines);
        }
        let h = Capture::new(p, theta(0.5), 48, 2, None).unwrap();
        for k in [1.25, -1.25] {
            assert!(h.evaluate_frozen_at(&theta(k)).is_err());
            assert!(h.evaluate_frozen_normals_at(&theta(k)).is_err());
        }
        h.evaluate_frozen_at(&theta(0.5)).unwrap();
    }
}

#[test]
fn transverse_endpoint_uses_one_incident_wall_and_blocks_mesh_edits() {
    for split in [false, true] {
        let p = Arc::new(Program::from_spec(spec(split)).unwrap());
        for angle in [15_f64, -35.] {
            let turn = angle.to_radians();
            for k in [-1., 1.] {
                let t = vec![1., 6., angle, 10. - k * turn.sin().abs() - 3. * turn.cos()];
                let build = p.build_with_history(&t).unwrap();
                let history = build.slot(4).unwrap();
                assert!(history.at_support_change());
                assert_eq!(
                    history.discarded_walls().len(),
                    usize::from(split) + usize::from(k < 0.)
                );
                for &source in history.discarded_walls() {
                    build.input(4, source).unwrap();
                    assert!(!history
                        .trims()
                        .iter()
                        .any(|trim| trim.face.source == source));
                }
                for trim in history.trims() {
                    assert!((trim.interval[0] - trim.interval[1]).abs() > 1e-6);
                }
                for retain in [false, true] {
                    let capture =
                        |v| Capture::new_with_options(p.clone(), v, 48, 2, None, retain).unwrap();
                    let h = capture(t.clone());
                    assert!(h.check_mesh_motion().is_err());
                    assert!(h.forward_velocities(3, 1e-6).is_err());
                    assert!(h
                        .backward(&vec![[0.; 3]; h.positions().len()], 1e-6)
                        .is_err());
                    for delta in [-0.0002, 0.0002] {
                        let mut moved = t.clone();
                        moved[3] += delta;
                        let neighbor = capture(moved.clone());
                        neighbor.check_mesh_motion().unwrap();
                        for evaluate in [
                            Capture::evaluate_frozen_at,
                            Capture::evaluate_frozen_normals_at,
                        ] {
                            for trial in [evaluate(&h, &moved), evaluate(&neighbor, &t)] {
                                assert!(trial
                                    .unwrap_err()
                                    .to_string()
                                    .contains("slot support change"));
                            }
                            evaluate(&h, &t).unwrap();
                            evaluate(&neighbor, &moved).unwrap();
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn uncertain_short_strips_do_not_inherit_exact_junction_motion() {
    let turn = 15_f64.to_radians();
    let p = Arc::new(Program::from_spec(spec(false)).unwrap());
    for gap in [-1e-8, -1e-10] {
        let t = vec![1., 6., 15., 10. + turn.sin() - 3. * turn.cos() + gap];
        let b = p.build_with_history(&t).unwrap();
        assert_eq!(b.slot(4).unwrap_err(), HistoryError::IncompleteLineage);
        for retain in [false, true] {
            let h = Capture::new_with_options(p.clone(), t.clone(), 48, 2, None, retain).unwrap();
            assert!(h.export_step_bytes().is_ok());
            assert!(h
                .check_mesh_motion()
                .unwrap_err()
                .to_string()
                .contains("uncertified slot"));
            assert!(h.forward_velocities(3, 1e-6).is_err());
            assert!(h
                .backward(&vec![[0.; 3]; h.positions().len()], 1e-6)
                .is_err());
        }
    }
}

#[test]
fn transverse_offsets_keep_only_the_resolved_arc_and_replay_its_motion() {
    let a = 15_f64.to_radians();
    for split in [false, true] {
        let p = Arc::new(Program::from_spec(spec(split)).unwrap());
        for k in [1., -1.] {
            let shift = 10. - k * a.sin() - 3. * a.cos();
            let theta = |dx| vec![1., 6., 15., shift + dx];
            for dx in [-5e-7, 5e-7, 1e-10] {
                let b = p.build_with_history(&theta(dx)).unwrap();
                let slot = b.slot(4).unwrap();
                assert!(!slot.at_support_change());
                let topology = &b.solids()[4].as_brep().unwrap().topology;
                let mut short = 0;
                for trim in slot.trims() {
                    let [start, end] = trim.interval;
                    if (start - end).abs() < 1e-6 {
                        assert_eq!(trim.face.source.space(), Space::Tool);
                        let face = &topology.faces[trim.face.output.key()];
                        assert_eq!(face.sketch_arc_steps, Some(1));
                        let sweep = std::f64::consts::PI / if split { 2. } else { 1. };
                        let expected = (k * a.sin()).acos() - (k * a.sin() - dx).acos();
                        assert!(((start - end) * sweep - expected).abs() < 1e-13);
                        short += 1;
                    }
                }
                assert_eq!(short, usize::from(dx < 0.));

                let capture = |d| Capture::new(p.clone(), theta(d), 48, 2, None).unwrap();
                let h = capture(dx);
                h.check_mesh_motion().unwrap();
                h.plate_inertia_jacobian().unwrap();
                h.export_step_bytes().unwrap();
                let v = h.forward_velocities(3, 1e-6).unwrap();
                let step = 1e-7 * dx.signum();
                let moved = capture(dx + step);
                assert!(h.same_mesh_layout(&moved));
                let replay = h.evaluate_frozen_at(&theta(dx + step)).unwrap();
                for (((q, y), x), rate) in replay
                    .iter()
                    .zip(moved.positions())
                    .zip(h.positions())
                    .zip(v)
                {
                    for j in 0..3 {
                        assert!((q[j] - y[j]).abs() < 1e-10);
                        assert!(((y[j] - x[j]) / step - rate[j]).abs() < 1e-6);
                    }
                }
                assert!(h.evaluate_frozen_at(&theta(-dx.signum() * 5e-7)).is_err());
            }
        }
    }
}

#[test]
fn short_arc_replay_rejects_a_cap_diagonal_switch_even_for_a_small_edit() {
    let a = 15_f64.to_radians();
    let shift = 10. - a.sin() - 3. * a.cos();
    let theta = |delta| vec![1., 6., 15., shift + delta];
    let p = Arc::new(Program::from_spec(spec(false)).unwrap());
    for retain in [false, true] {
        let capture = |t| Capture::new_with_options(p.clone(), t, 48, 2, None, retain).unwrap();
        let h = capture(theta(-2e-6));
        let t = theta(-1.6e-6);
        let moved = capture(t.clone());
        assert!(!h.same_mesh_layout(&moved));
        for evaluate in [
            Capture::evaluate_frozen_at,
            Capture::evaluate_frozen_normals_at,
        ] {
            assert!(evaluate(&h, &t)
                .unwrap_err()
                .to_string()
                .contains("short slot mesh layout"));
            evaluate(&h, &theta(-2e-6)).unwrap();
        }
    }
}

#[test]
fn exact_slot_requires_sewn_edges_even_when_the_mesh_looks_closed() {
    let angle = 15_f64.to_radians();
    // At the larger origin the result had open triangles. At the
    // smaller one the triangle report was clean despite missing twins.
    for (origin, k, offset) in [
        (100_000., 1., -1e-7),
        (100_000., 1., -9e-8),
        (50_000., -1., -1e-7),
    ] {
        let mut s = spec(false);
        let NodeOp::Translate { x, .. } = &mut s.nodes[2] else {
            unreachable!()
        };
        *x = Expr::Add {
            a: Box::new(Expr::constant(origin + 10.)),
            b: Box::new(Expr::param(3)),
        };
        s.nodes[4] = NodeOp::Translate {
            target: 3,
            x: Expr::constant(origin),
            y: Expr::constant(0.),
            z: Expr::constant(0.),
        };
        s.nodes.push(NodeOp::Difference { a: 4, b: 2 });
        s.output = 5;
        let p = Arc::new(Program::from_spec(s).unwrap());
        let shift = 10. - k * angle.sin() - 3. * angle.cos();
        let theta = |dx| vec![1., 6., 15., shift + dx];
        let t = theta(offset);
        for err in [
            p.build_solid(&t).err(),
            p.build_with_history(&t).err(),
            p.export_step_bytes(&t).err(),
            Capture::new_with_options(p.clone(), t.clone(), 48, 2, None, false).err(),
            Capture::new(p.clone(), t, 128, 2, None).err(),
        ] {
            assert!(err.unwrap().to_string().contains("open boundary"));
        }
        let resolved = theta(-5e-7);
        let h = Capture::new(p.clone(), resolved, 48, 2, None).unwrap();
        h.check_mesh_motion().unwrap();
        h.export_step_bytes().unwrap();
    }
}

#[test]
fn small_slot_at_large_offset_keeps_native_trims_and_motion() {
    let angle = 15_f64.to_radians();
    for split in [false, true] {
        let mut s = spec(split);
        let NodeOp::Extrude { direction, .. } = &mut s.nodes[0] else {
            unreachable!()
        };
        *direction = [0., 0., 0.012].map(Expr::constant);
        s.nodes[2] = NodeOp::Translate {
            target: 1,
            x: Expr::Add {
                a: Box::new(Expr::constant(100_000.01)),
                b: Box::new(Expr::param(3)),
            },
            y: Expr::constant(0.0075),
            z: Expr::constant(-0.001),
        };
        s.nodes[3] = NodeOp::Cube {
            sx: Expr::constant(0.02),
            sy: Expr::constant(0.015),
            sz: Expr::constant(0.01),
        };
        s.nodes[4] = NodeOp::Translate {
            target: 3,
            x: Expr::constant(100_000.),
            y: Expr::constant(0.),
            z: Expr::constant(0.),
        };
        s.nodes.push(NodeOp::Difference { a: 4, b: 2 });
        s.output = 5;
        let p = Arc::new(Program::from_spec(s).unwrap());
        let shift = 0.001 * (10. - angle.sin() - 3. * angle.cos());
        let theta = |dx| vec![0.001, 0.006, 15., shift + dx];
        for dx in [-5e-7, 5e-7] {
            let t = theta(dx);
            let build = p.build_with_history(&t).unwrap();
            let slot = build.slot(5).unwrap();
            assert!(!slot.at_support_change());
            assert!(!slot.trims().is_empty());
            let direct = p.export_step_bytes(&t).unwrap();
            for retain in [false, true] {
                let h =
                    Capture::new_with_options(p.clone(), t.clone(), 48, 2, None, retain).unwrap();
                h.check_mesh_motion().unwrap();
                assert_eq!(h.export_step_bytes().unwrap(), direct);
                h.forward_velocities(3, 1e-8).unwrap();
                if split && retain {
                    // The shared generator on the uncut semicircle is
                    // four radii left of the tool pivot in sketch space.
                    let (sn, cs) = angle.sin_cos();
                    let x = 100_000.01 + t[3] - 0.004 * cs;
                    let y = 0.0075 - 0.004 * sn;
                    let v = h.forward_velocities(2, 1e-6).unwrap();
                    let mut load = vec![[0.; 3]; h.positions().len()];
                    let mut caps = [false; 2];
                    let mut expected = 0.;
                    for (i, &[u, w, z]) in h.positions().iter().enumerate() {
                        if (u - x).abs() < 1e-10 && (w - y).abs() < 1e-10 {
                            let top = usize::from(z > 0.005);
                            assert!(!caps[top]);
                            caps[top] = true;
                            let rate = -0.004 * cs * 1_f64.to_radians();
                            assert!((v[i][1] - rate).abs() < 1e-10);
                            load[i][1] = [1., -0.25][top];
                            expected += rate * load[i][1];
                        }
                    }
                    assert_eq!(caps, [true, true]);
                    let (g, _) = h.backward(&load, 1e-6).unwrap();
                    assert!((g[2] - expected).abs() < 1e-11);
                }
            }
        }
        // Still below the disjoint endpoint limit for the short strip.
        assert!(p.build_with_history(&theta(-1e-7)).is_err());
    }
}

#[test]
fn translated_stock_receives_the_opposite_of_the_placed_tool_force() {
    for stock_first in [false, true] {
        let mut s = spec(stock_first);
        s.num_params = 9;
        s.param_names.clear();
        s.nodes.pop();
        let shift = |target, x, y, z| NodeOp::Translate { target, x, y, z };
        let zero = || Expr::constant(0.);
        s.nodes
            .push(shift(3, Expr::param(4), zero(), Expr::param(5)));
        s.nodes.push(shift(4, zero(), Expr::param(6), zero()));
        s.nodes
            .push(shift(2, Expr::param(4), Expr::param(7), zero()));
        if stock_first {
            s.nodes[..6].rotate_left(3);
            for (i, op) in s.nodes.iter_mut().enumerate() {
                if let NodeOp::Translate { target, .. } | NodeOp::Rotate { target, .. } = op {
                    *target = i - 1;
                }
            }
        }
        s.nodes.push(NodeOp::Difference {
            a: if stock_first { 2 } else { 5 },
            b: 6,
        });
        s.nodes.push(shift(7, zero(), Expr::param(8), zero()));
        s.output = 8;
        let p = Program::from_spec(s).unwrap();
        let theta = vec![1., 6., 29., 0.7, 3., 0.1, -0.4, 0.3, 5.];
        let cap = Capture::new(p.into(), theta, 48, 2, None).unwrap();
        let weights = [0.3, -0.7, 0.4, -0.2, 0.8, -0.5];
        let g = cap.plate_inertia_pullback(weights).unwrap();
        assert!(g[6].abs() > 1.);
        assert_eq!(g[6], -g[7]);
        assert_eq!([g[4], g[5], g[8]], [0.; 3]);
        for (row, v) in cap.plate_inertia_jacobian().unwrap().iter().zip(g) {
            let expected: f64 = row.iter().zip(weights).map(|(x, w)| x * w).sum();
            assert!((v - expected).abs() < 1e-9 * expected.abs().max(1.));
        }
    }
}

#[test]
fn centroidal_inertia_ignores_only_the_final_translations() {
    let mut s = spec(false);
    let NodeOp::Extrude { direction, .. } = &mut s.nodes[0] else {
        unreachable!()
    };
    *direction = [0., 0., 0.012].map(Expr::constant);
    s.nodes[2] = NodeOp::Translate {
        target: 1,
        x: Expr::Add {
            a: Box::new(Expr::constant(0.01)),
            b: Box::new(Expr::param(3)),
        },
        y: Expr::constant(0.0075),
        z: Expr::constant(-0.001),
    };
    s.nodes[3] = NodeOp::Cube {
        sx: Expr::constant(0.02),
        sy: Expr::constant(0.015),
        sz: Expr::constant(0.01),
    };
    let a = 15_f64.to_radians();
    let shift = 0.001 * (10. - a.sin() - 3. * a.cos()) + 5e-7;
    let capture = |spec: &ProgramSpec, retain| {
        let p = Program::from_spec(spec.clone()).unwrap();
        let theta = vec![0.001, 0.006, 15., shift];
        Capture::new_with_options(p.into(), theta, 48, 2, None, retain).unwrap()
    };
    let local = capture(&s, true);
    // Reuse the tool rotation and shift parameters in the final pose.
    // Their shape contributions must survive even when the shift is large.
    for x in [Expr::constant(100_000.), Expr::param(2), Expr::param(3)] {
        s.nodes.push(NodeOp::Translate {
            target: s.output,
            x,
            y: Expr::constant(0.),
            z: Expr::constant(0.),
        });
        s.output += 1;
    }
    let placed = capture(&s, true);
    let value = capture(&s, false);
    let w = [0.3, -0.7, 0.4, -0.2, 0.8, -0.5];
    assert!(placed.positions()[0][0] > 100_000.);
    assert_eq!(
        placed.plate_inertia().unwrap(),
        local.plate_inertia().unwrap()
    );
    assert_eq!(
        value.plate_inertia().unwrap(),
        local.plate_inertia().unwrap()
    );
    assert_eq!(
        placed.plate_inertia_jacobian().unwrap(),
        local.plate_inertia_jacobian().unwrap()
    );
    assert_eq!(
        placed.plate_inertia_pullback(w).unwrap(),
        local.plate_inertia_pullback(w).unwrap()
    );
    assert!(value.plate_inertia_pullback(w).is_err());
}

#[test]
fn tilted_slot_keeps_shared_rim_stations_after_translation() {
    let mut s = spec(false);
    s.nodes.push(NodeOp::Rotate {
        target: 4,
        x_deg: Expr::constant(17.),
        y_deg: Expr::constant(0.),
        z_deg: Expr::constant(0.),
    });
    s.output = 5;
    let theta = vec![1., 6., 29., 0.7];
    let local = Arc::new(Program::from_spec(s.clone()).unwrap());
    for [x, y, z] in [[70e6, 0., 0.], [50e6, -80e6, -30e6]] {
        let mut shifted = s.clone();
        shifted.nodes.push(NodeOp::Translate {
            target: 5,
            x: Expr::constant(x),
            y: Expr::constant(y),
            z: Expr::constant(z),
        });
        shifted.output = 6;
        let placed = Arc::new(Program::from_spec(shifted).unwrap());
        for n in [48, 128] {
            let capture = |p| Capture::new(p, theta.clone(), n, 2, None).unwrap();
            let a = capture(local.clone());
            let b = capture(placed.clone());
            let mut edges = HashSet::new();
            for &[u, v, w] in b.triangles() {
                for (i, j) in [(u, v), (v, w), (w, u)] {
                    assert!(i != j && edges.insert((i, j)));
                }
            }
            let open = edges
                .iter()
                .filter(|&&(i, j)| !edges.contains(&(j, i)))
                .count();
            assert_eq!(open, 0, "segments={n}, x={x}");
            assert_eq!(b.positions().len() + b.triangles().len(), edges.len() / 2);
            assert_eq!(a.plate_inertia().unwrap(), b.plate_inertia().unwrap());
            assert_eq!(
                a.plate_inertia_jacobian().unwrap(),
                b.plate_inertia_jacobian().unwrap()
            );
        }
    }
}

#[test]
fn distant_sketch_rims_follow_the_full_tool_spin() {
    let (sin, cos) = 17_f64.to_radians().sin_cos();
    for target in [2, 4] {
        let mut s = spec(false);
        s.nodes.push(NodeOp::Rotate {
            target,
            x_deg: Expr::constant(17.),
            y_deg: Expr::constant(0.),
            z_deg: Expr::constant(0.),
        });
        s.nodes.push(NodeOp::Translate {
            target: 5,
            x: Expr::constant(50e6),
            y: Expr::constant(-80e6),
            z: Expr::constant(-30e6),
        });
        s.output = 6;
        let program = Arc::new(Program::from_spec(s).unwrap());
        for n in [48, 128] {
            let h = Capture::new(program.clone(), vec![1., 6., 29., 0.7], n, 2, None).unwrap();
            let velocity = h.forward_velocities(2, 1e-6).unwrap();
            // The angle rotates the tool around its center before tilting.
            // Every point on the internal opening stays inside radius 4.
            for (&[x, y, z], v) in h.positions().iter().zip(velocity) {
                let dx = x - 50e6 - 10.7;
                let dy = (y + 80e6) * cos + (z + 30e6) * sin - 7.5;
                let expected = if dx.hypot(dy) < 5. {
                    [-dy, cos * dx, sin * dx].map(f64::to_radians)
                } else {
                    [0.; 3]
                };
                for (actual, wanted) in v.into_iter().zip(expected) {
                    assert!(
                        (actual - wanted).abs() < 1e-6,
                        "{target}, {n}: {v:?} vs {expected:?}"
                    );
                }
            }
        }
    }
}

#[test]
fn tilted_slot_and_prism_keep_fresh_mesh_layouts_across_small_angle_edits() {
    let poses = [
        (44.509_f64, None, [0., -11_281_934.6, 0.]),
        (65.242_f64, None, [47_584_697.8, -79_077_748.0, -30_075_857.0]),
        (
            17.0_f64,
            Some(([0.43, -0.71, 0.55], 112.4)),
            [-32_100_000.0, 61_400_000.0, -18_900_000.0],
        ),
    ];
    let theta = vec![1., 6., 29., 0.7];
    for target in [2, 4] {
        for &(tilt_x, oblique, shift) in &poses {
            let mut local_spec = spec(false);
            local_spec.nodes.push(NodeOp::Rotate {
                target,
                x_deg: Expr::constant(tilt_x),
                y_deg: Expr::constant(0.),
                z_deg: Expr::constant(0.),
            });
            local_spec.output = 5;
            if let Some((axis, angle_deg)) = oblique {
                local_spec.nodes.push(NodeOp::RotateAxis {
                    target: local_spec.output,
                    axis: axis.map(Expr::constant),
                    origin: [0.; 3].map(Expr::constant),
                    angle_deg: Expr::constant(angle_deg),
                });
                local_spec.output += 1;
            }
            let mut placed_spec = local_spec.clone();
            placed_spec.nodes.push(NodeOp::Translate {
                target: placed_spec.output,
                x: Expr::constant(shift[0]),
                y: Expr::constant(shift[1]),
                z: Expr::constant(shift[2]),
            });
            placed_spec.output += 1;
            placed_spec.nodes.push(NodeOp::Translate {
                target: placed_spec.output,
                x: Expr::param(2),
                y: Expr::constant(0.),
                z: Expr::param(0),
            });
            placed_spec.output += 1;
            let local_prog = Arc::new(Program::from_spec(local_spec).unwrap());
            let placed_prog = Arc::new(Program::from_spec(placed_spec).unwrap());
            for (n, hs) in [(48, 2), (128, 2), (48, 1)] {
                let loc = Capture::new(local_prog.clone(), theta.clone(), n, hs, None).unwrap();
                let base = Capture::new(placed_prog.clone(), theta.clone(), n, hs, None).unwrap();
                assert_eq!(base.triangles(), loc.triangles());
                assert_eq!(base.attr_triangles(), loc.attr_triangles());
                assert_eq!(base.triangle_faces(), loc.triangle_faces());
                base.check_mesh_motion().unwrap();
                // Verify watertight closure and Euler characteristic (0 cut, 2 prism).
                let mut edges = HashSet::new();
                for &[u, v, w] in base.triangles() {
                    for (i, j) in [(u, v), (v, w), (w, u)] {
                        assert!(i != j && edges.insert((i, j)));
                    }
                }
                assert!(edges.iter().all(|&(i, j)| edges.contains(&(j, i))));
                let euler = base.positions().len() as isize - (edges.len() / 2) as isize
                    + base.triangles().len() as isize;
                assert_eq!(euler, if target == 4 { 0 } else { 2 });
                // Small fresh edits retain exact layout at every step size.
                for delta in [-1e-3, -1e-4, -1e-5, 1e-5, 1e-4, 1e-3] {
                    let mut q = theta.clone();
                    q[2] += delta;
                    let edited = Capture::new(placed_prog.clone(), q, n, hs, None).unwrap();
                    assert!(
                        base.same_mesh_layout(&edited),
                        "layout switched for target={target}, tilt={tilt_x}, n={n}, hs={hs}, delta={delta}"
                    );
                }
                // Strict frozen replay correspondence guard remains intact.
                for big in [0.01, 0.1] {
                    let mut q = theta.clone();
                    q[2] += big;
                    assert!(
                        base.evaluate_frozen_at(&q).is_err(),
                        "expected frozen correspondence refusal at delta={big}"
                    );
                }
            }
        }
    }
}

#[test]
fn distant_operand_first_slots_build_and_differentiate_with_guards() {
    let angle_deg = 15.0_f64;
    let a_rad = angle_deg.to_radians();
    let shift_for = |k: f64, delta: f64| 10.0 - k * a_rad.sin() - 3.0 * a_rad.cos() + delta;

    let build_spec = |split: bool, tilt: Option<[f64; 3]>, shift: [f64; 3]| {
        let mut s = spec(split);
        let NodeOp::Difference { mut a, mut b } = s.nodes.pop().unwrap() else {
            unreachable!()
        };
        if let Some([rx, ry, rz]) = tilt {
            s.nodes.push(NodeOp::Rotate {
                target: a,
                x_deg: Expr::constant(rx),
                y_deg: Expr::constant(ry),
                z_deg: Expr::constant(rz),
            });
            a = s.nodes.len() - 1;
            s.nodes.push(NodeOp::Rotate {
                target: b,
                x_deg: Expr::constant(rx),
                y_deg: Expr::constant(ry),
                z_deg: Expr::constant(rz),
            });
            b = s.nodes.len() - 1;
        }
        if shift.iter().any(|&v| v != 0.0) {
            s.nodes.push(NodeOp::Translate {
                target: a,
                x: Expr::constant(shift[0]),
                y: Expr::constant(shift[1]),
                z: Expr::constant(shift[2]),
            });
            a = s.nodes.len() - 1;
            s.nodes.push(NodeOp::Translate {
                target: b,
                x: Expr::constant(shift[0]),
                y: Expr::constant(shift[1]),
                z: Expr::constant(shift[2]),
            });
            b = s.nodes.len() - 1;
        }
        s.nodes.push(NodeOp::Difference { a, b });
        s.output = s.nodes.len() - 1;
        s
    };

    let check_closed = |cap: &Capture, expected_euler: isize| {
        let mut edges = HashSet::new();
        for &[u, v, w] in cap.triangles() {
            for (i, j) in [(u, v), (v, w), (w, u)] {
                assert!(i != j && edges.insert((i, j)));
            }
        }
        assert!(edges.iter().all(|&(i, j)| edges.contains(&(j, i))));
        let euler = cap.positions().len() as isize - (edges.len() / 2) as isize
            + cap.triangles().len() as isize;
        assert_eq!(euler, expected_euler);
    };

    // 1. Axis-aligned operand-first distant cuts at 1e6, 1e7, 1e8 mm (unsplit + split,
    // including the ±2e-6 mm clearance cases and ±5e-4 mm inertia controls).
    let local_unsplit = Arc::new(Program::from_spec(build_spec(false, None, [0.; 3])).unwrap());
    let weights = [1.0, -0.7, 0.4, 0.3, -0.5, 0.2];
    for &(split, dx, delta) in &[
        (false, 1e8, -2e-6),
        (false, 1e8, 2e-6),
        (true, 1e6, -5e-4),
        (true, 1e7, 5e-4),
        (true, 1e8, -5e-4),
        (false, 1e8, 5e-4),
    ] {
        let theta = vec![1.0, 6.0, angle_deg, shift_for(1.0, delta)];
        let loc = Capture::new(local_unsplit.clone(), theta.clone(), 48, 2, None).unwrap();
        let prog = Arc::new(Program::from_spec(build_spec(split, None, [dx, 0.0, 0.0])).unwrap());
        let build = prog.build_with_history(&theta).unwrap();
        assert!(build.slot(prog.spec().output).is_ok());

        for n in [48, 128] {
            let cap = Capture::new(prog.clone(), theta.clone(), n, 2, None).unwrap();
            check_closed(&cap, 2);
            cap.check_mesh_motion().unwrap();
            let stats = cap.analytical_seeding_stats(1e-6).unwrap();
            assert_eq!(stats.local_probe_steps, 0);
            assert_eq!(stats.full_fallback_params, 0);
            let vol = cap.plate_moments().unwrap()[0];
            let loc_vol = loc.plate_moments().unwrap()[0];
            assert!((vol - loc_vol).abs() / loc_vol < 1e-9);
        }
        let cap48 = Capture::new(prog, theta, 48, 2, None).unwrap();
        let jac = cap48.plate_inertia_jacobian().unwrap();
        let pb = cap48.plate_inertia_pullback(weights).unwrap();
        assert_eq!(jac.len(), 4);
        assert_eq!(pb.len(), 4);
        assert!(pb.iter().all(|v| v.is_finite()));
    }

    // 2. 3D-tilted distant operand-first split-arc cuts (enclosed & notch):
    // verify construction, closed meshes, plate moments/inertia, and full angular velocity parity.
    for &(notch, shift) in &[
        (false, [0.0, 7.48e7, 0.0]),
        (true, [0.0, -5.48e7, 0.0]),
        (true, [6.2e7, 0.0, 0.0]),
    ] {
        let tilt = [21.5, -17.0, 11.0];
        let theta = if notch {
            vec![1.1, 5.4, 23.0, 20.35 - 10.0 - (2.7 * 23.0_f64.to_radians().cos() + 1.1)]
        } else {
            vec![1.1, 5.4, 23.0, 0.4]
        };
        let p_loc = Arc::new(Program::from_spec(build_spec(true, Some(tilt), [0.; 3])).unwrap());
        let p_far = Arc::new(Program::from_spec(build_spec(true, Some(tilt), shift)).unwrap());
        let h_loc = Capture::new(p_loc, theta.clone(), 48, 2, None).unwrap();
        let h_far = Capture::new(p_far, theta, 48, 2, None).unwrap();
        check_closed(&h_far, if notch { 2 } else { 0 });
        h_far.check_mesh_motion().unwrap();
        let stats = h_far.analytical_seeding_stats(1e-6).unwrap();
        assert_eq!(stats.local_probe_steps, 0);
        assert_eq!(stats.full_fallback_params, 0);

        let v_loc = h_loc.plate_moments().unwrap()[0];
        let v_far = h_far.plate_moments().unwrap()[0];
        assert!((v_far - v_loc).abs() / v_loc < 1e-8);
        let i_loc = h_loc.plate_inertia().unwrap();
        let i_far = h_far.plate_inertia().unwrap();
        for (a, b) in i_far.iter().zip(i_loc.iter()) {
            assert!((a - b).abs() / b.abs().max(1.0) < 1e-7);
        }

        // Match translated vertices back to tilted-local and verify angle velocity (param 2)
        // keeps the shared split-arc meridian spin (error << 1e-6 vs ~0.02 if spin were dropped).
        let vel_loc = h_loc.forward_velocities(2, 1e-6).unwrap();
        let vel_far = h_far.forward_velocities(2, 1e-6).unwrap();
        let pos_loc = h_loc.positions();
        let pos_far = h_far.positions();
        assert_eq!(pos_loc.len(), pos_far.len());
        let sq_dist = |a: [f64; 3], b: [f64; 3]| {
            (a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)
        };
        for (&pf, &vf) in pos_far.iter().zip(vel_far.iter()) {
            let unshifted = [pf[0] - shift[0], pf[1] - shift[1], pf[2] - shift[2]];
            let (idx, _) = pos_loc
                .iter()
                .enumerate()
                .min_by(|(_, &a), (_, &b)| sq_dist(a, unshifted).total_cmp(&sq_dist(b, unshifted)))
                .unwrap();
            let diff = sq_dist(vf, vel_loc[idx]).sqrt();
            let denom = sq_dist(vel_loc[idx], [0.; 3]).sqrt().max(1.0);
            assert!(
                diff / denom < 1e-6,
                "tilted split-arc angle velocity mismatch: rel={:.3e} (notch={notch})",
                diff / denom
            );
        }
    }

    // 3. Strict negative controls at 1e8 mm: zero-gap / sub-ULP and sub-CLEAR unresolved
    // junctions must remain refused (never falsely certify exact incidence at 1e8 mm).
    let far_prog = Arc::new(Program::from_spec(build_spec(false, None, [1e8, 0.0, 0.0])).unwrap());
    for delta in [-5e-7, -1e-10, 0.0, 1e-10, 5e-7] {
        let theta = vec![1.0, 6.0, angle_deg, shift_for(1.0, delta)];
        assert!(
            Capture::new(far_prog.clone(), theta, 48, 2, None).is_err(),
            "expected refusal for unresolved/zero-gap delta={delta} at x=1e8"
        );
    }
}

#[test]
fn operand_first_and_posed_distant_centroidal_inertia_preserve_precision() {
    let weights = [1.0, -0.7, 0.4, 0.3, -0.5, 0.2];
    let rel_slice = |a: &[f64], b: &[f64]| -> f64 {
        a.iter()
            .zip(b)
            .map(|(x, y)| (x - y).abs() / y.abs().max(1.0))
            .fold(0.0_f64, f64::max)
    };
    let dot6 = |row: &[f64; 6], w: [f64; 6]| -> f64 {
        row.iter().zip(w).map(|(x, y)| x * y).sum()
    };

    // 1. Operand-first distant notches at s = 0.001 and s = 1.0, radii = 1e8,
    // split & unsplit, with separate stock+tool shifts (exact zero cancellation error).
    let angle_deg = 15.0_f64;
    let a_rad = angle_deg.to_radians();
    for &(scale, split, delta_norm) in &[
        (1.0_f64, false, -5e-4_f64),
        (1.0, true, 5e-4),
        (0.001, false, -5e-4),
        (0.001, true, 5e-4),
    ] {
        let dx = 1e8 * scale;
        let shift = scale * (10.0 - a_rad.sin() - 3.0 * a_rad.cos() + delta_norm);
        let theta = vec![scale, 6.0 * scale, angle_deg, shift];
        let norm_m = [scale, scale, 1.0, scale];
        let inv_s5 = 1.0 / scale.powi(5);

        let make_scaled = |with_dx: bool| {
            let mut s = spec(split);
            if let NodeOp::Extrude { direction, .. } = &mut s.nodes[0] {
                direction[2] = Expr::Mul {
                    a: Box::new(Expr::constant(12.0 * scale)),
                    b: Box::new(Expr::constant(1.0)),
                };
            }
            s.nodes[2] = NodeOp::Translate {
                target: 1,
                x: Expr::Add {
                    a: Box::new(Expr::constant(10.0 * scale)),
                    b: Box::new(Expr::param(3)),
                },
                y: Expr::constant(7.5 * scale),
                z: Expr::constant(-scale),
            };
            s.nodes[3] = NodeOp::Cube {
                sx: Expr::constant(20.0 * scale),
                sy: Expr::constant(15.0 * scale),
                sz: Expr::constant(10.0 * scale),
            };
            let NodeOp::Difference { mut a, mut b } = s.nodes.pop().unwrap() else {
                unreachable!()
            };
            if with_dx {
                s.nodes.push(NodeOp::Translate {
                    target: b,
                    x: Expr::constant(dx),
                    y: Expr::constant(0.0),
                    z: Expr::constant(0.0),
                });
                b = s.nodes.len() - 1;
                s.nodes.push(NodeOp::Translate {
                    target: a,
                    x: Expr::constant(dx),
                    y: Expr::constant(0.0),
                    z: Expr::constant(0.0),
                });
                a = s.nodes.len() - 1;
            }
            s.nodes.push(NodeOp::Difference { a, b });
            s.output = s.nodes.len() - 1;
            Arc::new(Program::from_spec(s).unwrap())
        };

        let p_loc = make_scaled(false);
        let p_far = make_scaled(true);
        let h_loc = Capture::new(p_loc, theta.clone(), 48, 2, None).unwrap();
        let h_far = Capture::new(p_far.clone(), theta.clone(), 48, 2, None).unwrap();
        let h_inf = Capture::new_with_options(p_far, theta, 48, 2, None, false).unwrap();

        // World mesh and first moments stay in the world frame.
        assert!(h_far.positions()[0][0] > 0.99 * dx);
        let moms = h_far.plate_moments().unwrap();
        assert!(moms[1] / moms[0] > 0.99 * dx);

        // Value and inference parity.
        let i_loc: Vec<f64> = h_loc.plate_inertia().unwrap().into_iter().map(|v| v * inv_s5).collect();
        let i_far: Vec<f64> = h_far.plate_inertia().unwrap().into_iter().map(|v| v * inv_s5).collect();
        assert_eq!(h_inf.plate_inertia().unwrap(), h_far.plate_inertia().unwrap());
        assert!(h_inf.plate_inertia_pullback(weights).is_err());
        assert!(h_inf.plate_inertia_jacobian().is_err());
        assert!(rel_slice(&i_far, &i_loc) < 1e-11);

        // Forward Jacobian, reverse signed pullback, and all 6 basis pullbacks agree to < 1e-12.
        let j_loc = h_loc.plate_inertia_jacobian().unwrap();
        let j_far = h_far.plate_inertia_jacobian().unwrap();
        let pb_far = h_far.plate_inertia_pullback(weights).unwrap();
        for k in 0..4 {
            let f_scale = norm_m[k] * inv_s5;
            let row_loc: Vec<f64> = j_loc[k].iter().map(|v| v * f_scale).collect();
            let row_far: Vec<f64> = j_far[k].iter().map(|v| v * f_scale).collect();
            assert!(
                rel_slice(&row_far, &row_loc) < 1e-12,
                "scale={scale}, split={split}, k={k}: jac rel={:.3e}",
                rel_slice(&row_far, &row_loc)
            );
            let s_far = pb_far[k] * f_scale;
            let s_dot = dot6(&j_far[k], weights) * f_scale;
            let s_loc = dot6(&j_loc[k], weights) * f_scale;
            assert!((s_far - s_dot).abs() / s_dot.abs().max(1.0) < 1e-12);
            assert!((s_far - s_loc).abs() / s_loc.abs().max(1.0) < 1e-12);
        }
    }

    // 2. Chained stock+tool shifts with shared `common = 1e8` parameter + post-cut Euler Rotate
    // + trailing Translate: both branch orders match `common = 0` to < 1e-12 and give exact 0.0 on `common`.
    for stock_first in [false, true] {
        let base = spec(false);
        let mut nodes = Vec::new();
        let mut add = |op: NodeOp| -> usize {
            nodes.push(op);
            nodes.len() - 1
        };
        let mut a = 0;
        let mut b = 0;
        let shared = || Expr::Mul {
            a: Box::new(Expr::param(4)),
            b: Box::new(Expr::constant(1.25)),
        };
        for branch_is_stock in [stock_first, !stock_first] {
            if branch_is_stock {
                let c = add(NodeOp::Cube {
                    sx: Expr::constant(20.0),
                    sy: Expr::constant(15.0),
                    sz: Expr::constant(10.0),
                });
                let s1 = add(NodeOp::Translate {
                    target: c,
                    x: Expr::constant(-0.3),
                    y: Expr::constant(0.25),
                    z: Expr::constant(-0.1),
                });
                a = add(NodeOp::Translate {
                    target: s1,
                    x: shared(),
                    y: Expr::constant(0.0),
                    z: Expr::constant(0.0),
                });
            } else {
                let e = add(base.nodes[0].clone());
                let r = add(NodeOp::Rotate {
                    target: e,
                    x_deg: Expr::constant(0.0),
                    y_deg: Expr::constant(0.0),
                    z_deg: Expr::param(2),
                });
                let t1 = add(NodeOp::Translate {
                    target: r,
                    x: Expr::Add {
                        a: Box::new(Expr::constant(10.0)),
                        b: Box::new(Expr::param(3)),
                    },
                    y: Expr::constant(7.5),
                    z: Expr::constant(-1.0),
                });
                let t2 = add(NodeOp::Translate {
                    target: t1,
                    x: Expr::constant(0.2),
                    y: Expr::constant(-0.15),
                    z: Expr::constant(0.0),
                });
                b = add(NodeOp::Translate {
                    target: t2,
                    x: shared(),
                    y: Expr::constant(0.0),
                    z: Expr::constant(0.0),
                });
            }
        }
        let cut = add(NodeOp::Difference { a, b });
        let rot = add(NodeOp::Rotate {
            target: cut,
            x_deg: Expr::param(5),
            y_deg: Expr::constant(0.0),
            z_deg: Expr::constant(0.0),
        });
        let out = add(NodeOp::Translate {
            target: rot,
            x: Expr::constant(0.0),
            y: Expr::param(6),
            z: Expr::constant(0.0),
        });
        let prog = Arc::new(
            Program::from_spec(ProgramSpec {
                num_params: 7,
                param_names: Vec::new(),
                nodes,
                output: out,
            })
            .unwrap(),
        );
        let t_loc = vec![1.05, 5.6, 28.0, 0.35, 0.0, -37.0, 4.2];
        let t_far = vec![1.05, 5.6, 28.0, 0.35, 1e8, -37.0, 4.2];
        let h_loc = Capture::new(prog.clone(), t_loc, 48, 2, None).unwrap();
        let h_far = Capture::new(prog.clone(), t_far.clone(), 48, 2, None).unwrap();
        let h_inf = Capture::new_with_options(prog, t_far, 48, 2, None, false).unwrap();

        assert_eq!(h_inf.plate_inertia().unwrap(), h_far.plate_inertia().unwrap());
        assert!(rel_slice(&h_far.plate_inertia().unwrap(), &h_loc.plate_inertia().unwrap()) < 1e-12);
        let j_loc = h_loc.plate_inertia_jacobian().unwrap();
        let j_far = h_far.plate_inertia_jacobian().unwrap();
        let pb_far = h_far.plate_inertia_pullback(weights).unwrap();
        // Shared common shift (4) and trailing final shift (6) vanish identically.
        assert_eq!(j_far[4], [0.0; 6]);
        assert_eq!(j_far[6], [0.0; 6]);
        assert_eq!(pb_far[4], 0.0);
        assert_eq!(pb_far[6], 0.0);
        for k in 0..7 {
            assert!(rel_slice(&j_far[k], &j_loc[k]) < 1e-11);
            let expected = dot6(&j_far[k], weights);
            assert!((pb_far[k] - expected).abs() / expected.abs().max(1.0) < 1e-12);
        }
    }

    // 3. Distant post-origin Translate -> Rotate / RotateAxis for both Cut and Prism.
    for is_prism in [false, true] {
        for use_axis in [false, true] {
            let build = |with_shift: bool| {
                let mut s = spec(false);
                if is_prism {
                    s.nodes.truncate(1);
                    s.output = 0;
                }
                s.num_params = 6;
                s.param_names.clear();
                let mut cur = s.output;
                if with_shift {
                    s.nodes.push(NodeOp::Translate {
                        target: cur,
                        x: Expr::Add {
                            a: Box::new(Expr::constant(1e8)),
                            b: Box::new(Expr::param(5)),
                        },
                        y: Expr::constant(-4e7),
                        z: Expr::constant(3e7),
                    });
                    cur = s.nodes.len() - 1;
                }
                if use_axis {
                    s.nodes.push(NodeOp::RotateAxis {
                        target: cur,
                        axis: [Expr::constant(0.3), Expr::constant(-0.7), Expr::constant(0.6)],
                        angle_deg: Expr::param(4),
                        origin: [Expr::param(5), Expr::constant(2.0), Expr::constant(-1.0)],
                    });
                } else {
                    s.nodes.push(NodeOp::Rotate {
                        target: cur,
                        x_deg: Expr::param(4),
                        y_deg: Expr::constant(19.0),
                        z_deg: Expr::constant(-11.0),
                    });
                }
                s.output = s.nodes.len() - 1;
                Arc::new(Program::from_spec(s).unwrap())
            };
            let theta = vec![1.0, 5.5, 22.0, 0.4, 33.0, 0.25];
            let h_loc = Capture::new(build(false), theta.clone(), 48, 2, None).unwrap();
            let p_far = build(true);
            let h_far = Capture::new(p_far.clone(), theta.clone(), 48, 2, None).unwrap();
            let h_inf = Capture::new_with_options(p_far, theta, 48, 2, None, false).unwrap();

            assert_eq!(h_inf.plate_inertia().unwrap(), h_far.plate_inertia().unwrap());
            assert!(rel_slice(&h_far.plate_inertia().unwrap(), &h_loc.plate_inertia().unwrap()) < 1e-12);
            let j_loc = h_loc.plate_inertia_jacobian().unwrap();
            let j_far = h_far.plate_inertia_jacobian().unwrap();
            assert_eq!(j_far[5], [0.0; 6]);
            for k in 0..6 {
                assert!(rel_slice(&j_far[k], &j_loc[k]) < 1e-11);
            }
            if !use_axis {
                let pb_far = h_far.plate_inertia_pullback(weights).unwrap();
                for k in 0..6 {
                    let expected = dot6(&j_far[k], weights);
                    assert!((pb_far[k] - expected).abs() / expected.abs().max(1.0) < 1e-12);
                }
            }
        }
    }

    // 4. Negative controls: non-differentiable Abs(0) in stock/post-cut Translate or
    // RotateAxis origin is still rejected even when centered; stock rotation before cut
    // still refuses pullback.
    for kind in 0..3 {
        let mut s = spec(false);
        s.num_params = 5;
        s.param_names.clear();
        let NodeOp::Difference { mut a, mut b } = s.nodes.pop().unwrap() else {
            unreachable!()
        };
        let abs_p = Expr::Abs {
            a: Box::new(Expr::param(4)),
        };
        match kind {
            0 => {
                s.nodes.push(NodeOp::Translate {
                    target: a,
                    x: Expr::Add {
                        a: Box::new(Expr::constant(1e8)),
                        b: Box::new(abs_p),
                    },
                    y: Expr::constant(0.0),
                    z: Expr::constant(0.0),
                });
                a = s.nodes.len() - 1;
                s.nodes.push(NodeOp::Translate {
                    target: b,
                    x: Expr::constant(1e8),
                    y: Expr::constant(0.0),
                    z: Expr::constant(0.0),
                });
                b = s.nodes.len() - 1;
                s.nodes.push(NodeOp::Difference { a, b });
            }
            1 => {
                s.nodes.push(NodeOp::Difference { a, b });
                let cut = s.nodes.len() - 1;
                s.nodes.push(NodeOp::Translate {
                    target: cut,
                    x: Expr::Add {
                        a: Box::new(Expr::constant(1e8)),
                        b: Box::new(abs_p),
                    },
                    y: Expr::constant(0.0),
                    z: Expr::constant(0.0),
                });
                let tr = s.nodes.len() - 1;
                s.nodes.push(NodeOp::Rotate {
                    target: tr,
                    x_deg: Expr::constant(15.0),
                    y_deg: Expr::constant(0.0),
                    z_deg: Expr::constant(0.0),
                });
            }
            _ => {
                s.nodes.push(NodeOp::Difference { a, b });
                let cut = s.nodes.len() - 1;
                s.nodes.push(NodeOp::Translate {
                    target: cut,
                    x: Expr::constant(1e8),
                    y: Expr::constant(0.0),
                    z: Expr::constant(0.0),
                });
                let tr = s.nodes.len() - 1;
                s.nodes.push(NodeOp::RotateAxis {
                    target: tr,
                    axis: [Expr::constant(1.0), Expr::constant(0.0), Expr::constant(0.0)],
                    angle_deg: Expr::constant(15.0),
                    origin: [abs_p, Expr::constant(0.0), Expr::constant(0.0)],
                });
            }
        }
        s.output = s.nodes.len() - 1;
        let prog = Arc::new(Program::from_spec(s).unwrap());
        let cap = Capture::new(prog, vec![1.0, 6.0, 15.0, 0.5, 0.0], 48, 2, None).unwrap();
        assert!(
            cap.plate_inertia_jacobian().is_err(),
            "expected non-differentiable refusal for negative control kind={kind}"
        );
    }

    let mut s_rot = spec(false);
    let NodeOp::Difference { a, b } = s_rot.nodes.pop().unwrap() else {
        unreachable!()
    };
    s_rot.nodes.push(NodeOp::Rotate {
        target: a,
        x_deg: Expr::constant(15.0),
        y_deg: Expr::constant(0.0),
        z_deg: Expr::constant(0.0),
    });
    let ra = s_rot.nodes.len() - 1;
    s_rot.nodes.push(NodeOp::Rotate {
        target: b,
        x_deg: Expr::constant(15.0),
        y_deg: Expr::constant(0.0),
        z_deg: Expr::constant(0.0),
    });
    let rb = s_rot.nodes.len() - 1;
    s_rot.nodes.push(NodeOp::Translate {
        target: ra,
        x: Expr::constant(1e8),
        y: Expr::constant(0.0),
        z: Expr::constant(0.0),
    });
    let ta = s_rot.nodes.len() - 1;
    s_rot.nodes.push(NodeOp::Translate {
        target: rb,
        x: Expr::constant(1e8),
        y: Expr::constant(0.0),
        z: Expr::constant(0.0),
    });
    let tb = s_rot.nodes.len() - 1;
    s_rot.nodes.push(NodeOp::Difference { a: ta, b: tb });
    s_rot.output = s_rot.nodes.len() - 1;
    let p_rot = Arc::new(Program::from_spec(s_rot).unwrap());
    let h_rot = Capture::new(p_rot, vec![1.0, 6.0, 15.0, 0.5], 48, 2, None).unwrap();
    assert!(h_rot.plate_inertia_pullback(weights).is_err());
    assert_eq!(h_rot.plate_inertia_jacobian().unwrap().len(), 4);
}
