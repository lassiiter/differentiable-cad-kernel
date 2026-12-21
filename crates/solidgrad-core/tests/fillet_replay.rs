//! Box fillet material correspondence and connectivity at short spans.
#[path = "common/rounded_box.rs"]
mod rounded_box;
use rounded_box::{boxes, program};
use solidgrad_tessellate::{frozen::FrozenPlan, TessellationParams};
use std::collections::HashMap;

fn params(circle_segments: u32, height_segments: u32) -> TessellationParams {
    TessellationParams {
        circle_segments,
        height_segments,
        ..Default::default()
    }
}

fn defects(plan: &FrozenPlan) -> (usize, usize, usize, usize) {
    let mut edges = HashMap::new();
    let mut used = vec![false; plan.nodes.len()];
    let mut degenerate = 0;
    for &[a, b, c] in &plan.triangles {
        let [x, y, z] = [a, b, c].map(|i| plan.base_positions[i as usize]);
        let area = (y - x).cross(z - x).norm();
        if !area.is_finite() || area == 0. {
            degenerate += 1;
        }
        for (u, v) in [(a, b), (b, c), (c, a)] {
            used[u as usize] = true;
            let row = edges.entry((u.min(v), u.max(v))).or_insert([0, 0]);
            row[usize::from(u < v)] += 1;
        }
    }
    let open = edges.values().filter(|[a, b]| a + b == 1).count();
    let over = edges.values().filter(|[a, b]| a + b > 2).count();
    let flipped = edges.values().filter(|[a, b]| a + b == 2 && a != b).count();
    assert!(used.iter().all(|&u| u));
    (open, over, flipped, degenerate)
}

#[test]
fn distinct_rails_inside_a_weld_cell_remain_closed() {
    let p = program();
    let mut bad = 0;
    for (pose, mut t) in boxes().take(2).enumerate() {
        t[..3].fill(10.);
        for r in [1.5, 4.99, 4.999, 4.9995, 4.9998, 4.9999, 4.99995] {
            t[9] = r;
            let b = p.build_with_history(&t).unwrap();
            for (c, h) in [(12, 1), (24, 2), (24, 3), (48, 4)] {
                let g = b.fillet_graph(3, &params(c, h)).unwrap();
                let plan = g.plan();
                let (open, over, flipped, degenerate) = defects(plan);
                let v = plan.nodes.len();
                let f = plan.triangles.len();
                println!("closure,{pose},{r},{c},{h},{v},{f},{open},{over},{flipped},{degenerate}");
                bad += usize::from(open + over + flipped + degenerate != 0 || f != 2 * v - 4);
            }
        }
    }
    assert_eq!(bad, 0);
}

#[test]
fn verify_material_correspondence_over_edits() {
    use solidgrad_tessellate::frozen::evaluate_plan;
    let p = program();
    let mut bad = 0;
    for (case, t) in boxes().enumerate() {
        let b = p.build_with_history(&t).unwrap();
        // One arm changes pose past a half turn of the world axis,
        // another changes dimensions and radius together.
        for (c, h) in [(12, 1), (24, 2), (24, 3), (48, 4)] {
            let settings = params(c, h);
            let graph = b.fillet_graph(3, &settings).unwrap();
            for kind in 0..3 {
                let mut u = t;
                match kind {
                    0 => {
                        u[0] *= 1.05;
                        u[2] *= 1.07;
                        u[9] *= 0.98;
                    }
                    1 => {
                        u[3] += 181.;
                        u[5] -= 23.;
                        u[7] += 20.;
                    }
                    _ => {
                        u[9] += 1e-5;
                    }
                }
                let candidate = p.build_with_history(&u).unwrap();
                let edited = candidate.fillet_graph(3, &settings).unwrap();
                let fallback =
                    evaluate_plan(candidate.solids()[3].as_brep().unwrap(), graph.plan()).is_ok();
                let check = graph.replay(&edited);
                let points = match check {
                    Ok(v) => v,
                    Err(e) => {
                        println!("failed,{case},{c},{h},{kind},{e:?}");
                        bad += 1;
                        continue;
                    }
                };
                let worst = points
                    .iter()
                    .zip(&edited.plan().base_positions)
                    .map(|(&a, &b)| (a - b).norm())
                    .fold(0., f64::max);
                println!(
                    "replay,{case},{c},{h},{kind},{},{worst:e},{}",
                    points.len(),
                    u8::from(fallback)
                );
                assert!(worst < 1e-9);
            }
        }
    }
    assert_eq!(bad, 0);
}

#[test]
fn narrow_box_replays_without_nearest_vertices() {
    use solidgrad_tessellate::frozen::{evaluate_plan, FrozenError};
    let p = program();
    for (pose, mut t) in boxes().take(2).enumerate() {
        t[..3].fill(10.);
        t[9] = 4.9999;
        let b = p.build_with_history(&t).unwrap();
        for (c, h) in [(12, 1), (24, 2), (24, 3), (48, 4)] {
            let settings = params(c, h);
            let graph = b.fillet_graph(3, &settings).unwrap();
            for k in [0, 9] {
                let mut d = [0.; 10];
                d[k] = 1.;
                let actual = graph.jvp(&d).unwrap();
                let delta = 1e-5;
                let sample = |sign: f64| {
                    let mut u = t;
                    u[k] += delta * sign;
                    let a = p.build_with_history(&u).unwrap();
                    let trial = a.fillet_graph(3, &settings).unwrap();
                    let body = a.solids()[3].as_brep().unwrap();
                    assert!(matches!(
                        evaluate_plan(body, graph.plan()),
                        Err(FrozenError::CorrespondenceLost { .. })
                    ));
                    graph.replay(&trial).unwrap()
                };
                let plus = sample(1.);
                let minus = sample(-1.);
                let worst = actual
                    .iter()
                    .enumerate()
                    .map(|(i, &v)| ((plus[i] - minus[i]) / (2. * delta) - v).norm())
                    .fold(0., f64::max);
                println!("narrow_replay,{pose},{c},{h},{k},{},{worst:e}", plus.len());
                assert!(worst < 1e-7);
            }
        }
    }
}

#[test]
fn unrelated_program_and_changed_settings_cannot_supply_a_trial() {
    use solidgrad_core::program::fillet_motion::FilletError;
    let p = program();
    let other = program();
    let t = boxes().next().unwrap();
    let a = p.build_with_history(&t).unwrap();
    let b = other.build_with_history(&t).unwrap();
    let g = a.fillet_graph(3, &params(24, 2)).unwrap();
    let other = b.fillet_graph(3, &params(24, 2)).unwrap();
    assert_eq!(g.plan().triangles, other.plan().triangles);
    assert!(matches!(g.replay(&other), Err(FilletError::ForeignCapture)));
    for settings in [
        params(24, 3),
        params(48, 2),
        TessellationParams {
            chord_tolerance: Some(1.),
            ..params(24, 2)
        },
    ] {
        let grid = a.fillet_graph(3, &settings).unwrap();
        assert_eq!(grid.plan().signature, g.plan().signature);
        assert!(matches!(g.replay(&grid), Err(FilletError::ChangedLayout)));
    }
    let same = p.build_with_history(&t).unwrap();
    let graph = same.fillet_graph(3, &params(24, 2)).unwrap();
    assert_eq!(g.replay(&graph).unwrap().len(), 416);
}
