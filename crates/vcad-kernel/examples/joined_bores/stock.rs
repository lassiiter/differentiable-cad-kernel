//! Compare retained stock fields with independent placed builds and same-plan edits.
use super::*;
use gradients::{forces_at, values};
use vcad_kernel::joined_replay::{
    Evaluation, Fields, Parameters, Placement, Refusal, Rounds, Stock, StockInputs, StockPlan,
    StockProgram, StockState,
};

pub(super) fn stock([a, b, c, r]: [f64; 4]) -> Stock {
    Stock {
        lengths: [a, b, c],
        radius: r,
    }
}
pub(super) fn array(x: Stock) -> [f64; 4] {
    [x.lengths[0], x.lengths[1], x.lengths[2], x.radius]
}

pub(super) fn variation(i: usize, h: f64) -> Stock {
    let mut v = [0.; 4];
    v[i] = h;
    stock(v)
}

fn error(state: &StockState<'_>, fresh: &Evaluation<'_>) -> [f64; 2] {
    let a = state.sample();
    let b = fresh.sample();
    assert!(a.mesh.indices == b.mesh.indices && a.mesh.face_ids == b.mesh.face_ids);
    let pos = state
        .positions()
        .iter()
        .zip(fresh.positions())
        .map(|(p, q)| (*p - *q).norm())
        .fold(0., f64::max);
    let normal = a
        .normals
        .iter()
        .zip(&b.normals)
        .map(|(p, q)| (*p - *q).norm())
        .fold(0., f64::max);
    [pos, normal]
}

fn check(
    plan: &StockPlan<'_>,
    eval: &Evaluation<'_>,
    x: StockInputs,
    dir: usize,
    h: f64,
    d: &Fields,
) -> [f64; 2] {
    let trial = |delta| {
        let mut y = x;
        let mut dims = array(y.stock);
        dims[dir] += delta;
        y.stock = stock(dims);
        plan.evaluate(eval, y).unwrap()
    };
    let a = trial(h);
    let b = trial(-h);
    let mut diff = [0_f64; 2];
    for ((u, v), q) in a.positions().iter().zip(b.positions()).zip(&d.positions) {
        diff[0] = diff[0].max(((*u - *v) / (2. * h) - *q).norm());
    }
    for ((u, v), q) in a
        .sample()
        .normals
        .iter()
        .zip(&b.sample().normals)
        .zip(&d.normals)
    {
        diff[1] = diff[1].max(((*u - *v) / (2. * h) - *q).norm());
    }
    diff
}

pub(super) fn measure(case: &Case, edited: [f64; 4]) -> Value {
    let v = case.x;
    let kind = match case.scope.as_str() {
        "plain" => Rounds::Plain,
        "one" => Rounds::Origin,
        "vertical" => Rounds::Vertical,
        "all" => Rounds::All,
        _ => panic!("scope"),
    };
    let dims =
        |[a, b, c, r]: [f64; 4]| stock([a, b, c, if kind == Rounds::Plain { 0. } else { r }]);
    let base = dims([v[0], v[1], v[2], v[3]]);
    let tools = [[v[4], v[5], v[6]], [v[9], v[10], v[11]]];
    let world = Parameters {
        tools,
        pose: Placement {
            angles: [v[7], v[8]],
            shift: case.shift,
        },
    };
    let p = StockProgram::new(kind, base, tools).unwrap();
    let mut result = json!({});
    for n in [24, 48] {
        let start = Instant::now();
        let plan = p.capture(n).unwrap();
        let capture = start.elapsed().as_secs_f64() * 1e6;
        let eval = plan.tools(tools).unwrap();
        let mut states = Vec::new();
        for size in [base, dims(edited)] {
            let x = StockInputs {
                stock: size,
                operation: world,
            };
            let start = Instant::now();
            let state = plan.evaluate(&eval, x).unwrap();
            let replay = start.elapsed().as_secs_f64() * 1e6;
            let f = forces_at(state.positions(), &state.sample().normals);
            let start = Instant::now();
            let g = plan.pull(&state, x, &f).unwrap();
            let pull = start.elapsed().as_secs_f64() * 1e6;
            let mut fd = Vec::new();
            let mut rates = Vec::new();
            let mut times = Vec::new();
            for i in 0..if kind == Rounds::Plain { 3 } else { 4 } {
                let d = StockInputs {
                    stock: variation(i, 1.),
                    ..Default::default()
                };
                let start = Instant::now();
                let tangent = plan.push(&state, x, d).unwrap();
                times.push(start.elapsed().as_secs_f64() * 1e6);
                if !case.timing {
                    assert!(tangent.normals.iter().all(|v| *v == Vec3::zeros()));
                    fd.push([1e-4, 1e-5].map(|h| check(&plan, &eval, x, i, h, &tangent)));
                    rates.push(values(&tangent.positions));
                }
                std::hint::black_box(tangent);
            }
            let mut row = json!({"replay_us":replay,"pull_us":pull,"push_us":times,"pull":array(g.stock),
                "tools":g.operation.tools,"angles":g.operation.pose.angles,"shift":g.operation.pose.shift});
            if !case.timing {
                let mut y = case.x;
                y[..4].copy_from_slice(&array(size));
                let other = Case {
                    x: y,
                    ..case.clone()
                };
                let fresh = replay::program(&other);
                let capture = fresh.capture(n).unwrap();
                let e = capture.evaluate(&fresh, n, tools).unwrap();
                row["fresh"] = json!(error(&state, &e));
                let f = forces_at(state.positions(), &state.sample().normals);
                let dual = capture.pull(&e, tools, &f).unwrap();
                row["fresh_tools"] = json!(dual);
                row["p"] = json!(state
                    .positions()
                    .iter()
                    .map(|p| [p.x, p.y, p.z])
                    .collect::<Vec<_>>());
                row["n"] = json!(values(&state.sample().normals));
                row["i"] = json!(state.sample().mesh.indices);
                row["faces"] = json!(state.sample().mesh.face_ids);
                row["rates"] = json!(rates);
                row["fd"] = json!(fd);
            }
            states.push(row);
        }
        if !case.timing {
            let mut trial = StockInputs {
                stock: base,
                operation: world,
            };
            trial.stock.lengths[0] = v[5];
            assert!(matches!(plan.evaluate(&eval, trial), Err(Refusal::Opening)));
            trial.stock = base;
            trial.stock.radius = if kind == Rounds::Plain { 1. } else { 0. };
            assert!(matches!(plan.evaluate(&eval, trial), Err(Refusal::Opening)));
            if matches!(kind, Rounds::Origin | Rounds::Vertical) {
                let r = 0.001 / (1. - (std::f64::consts::PI / 80.).cos());
                trial.stock.radius = r - 1e-5;
                plan.evaluate(&eval, trial).unwrap();
                trial.stock.radius = r;
                assert!(matches!(plan.evaluate(&eval, trial), Err(Refusal::Layout)));
                trial.stock.radius = r + 1e-5;
                assert!(matches!(plan.evaluate(&eval, trial), Err(Refusal::Layout)));
                let fresh = StockProgram::new(kind, trial.stock, tools).unwrap();
                let new = fresh.capture(n).unwrap();
                let a = new.tools(tools).unwrap();
                new.evaluate(&a, trial).unwrap();
            }
            trial.stock = base;
            let restore = plan.evaluate(&eval, trial).unwrap();
            assert_eq!(json!(values(&restore.sample().normals)), states[0]["n"]);
            assert_eq!(
                json!(restore
                    .positions()
                    .iter()
                    .map(|p| [p.x, p.y, p.z])
                    .collect::<Vec<_>>()),
                states[0]["p"]
            );
        }
        result[n.to_string()] = json!({"capture_us":capture,"states":states,"guards":!case.timing});
    }
    result
}

#[test]
fn stock_fields_match_fresh_and_reject_resize() {
    for scope in ["plain", "one", "vertical", "all"] {
        let case:Case=serde_json::from_value(json!({"scope":scope,"x":[12.,10.,8.,1.25,1.,5.,5.,-20.,37.,1.,6.9,5.],"shift":[1.,2.,3.],"path":""})).unwrap();
        let samples = measure(&case, [12.375, 9.75, 8.125, 1.275]);
        for n in ["24", "48"] {
            for row in samples[n]["states"].as_array().unwrap() {
                for v in row["fresh"].as_array().unwrap() {
                    assert!(v.as_f64().unwrap() < 1e-7);
                }
            }
        }
    }
}

#[test]
fn mixed_stock_tool_pose_and_context() {
    let initial = stock([12., 10., 8., 1.25]);
    let tools = [[1., 5., 5.], [1., 6.9, 5.]];
    let p = StockProgram::new(Rounds::All, initial, tools).unwrap();
    let plan = p.capture(48).unwrap();
    let other = p.capture(24).unwrap();
    let mut x = StockInputs {
        stock: stock([12.375, 9.75, 8.125, 1.275]),
        operation: Parameters {
            tools,
            pose: Placement {
                angles: [132., -21.],
                shift: [1., -2., 3.],
            },
        },
    };
    x.operation.tools[1][0] += 0.012;
    let eval = plan.tools(x.operation.tools).unwrap();
    assert!(matches!(other.evaluate(&eval, x), Err(Refusal::Context)));
    let state = plan.evaluate(&eval, x).unwrap();
    let d = StockInputs {
        stock: stock([0.5, -0.4, 0.3, 0.2]),
        operation: Parameters {
            tools: [[0.05, 0.02, -0.04], [-0.03, 0.1, 0.06]],
            pose: Placement {
                angles: [3., -1.2],
                shift: [0.15, 0.3, -0.07],
            },
        },
    };
    let f = forces_at(state.positions(), &state.sample().normals);
    let g = plan.pull(&state, x, &f).unwrap();
    let tangent = plan.push(&state, x, d).unwrap();
    let dot = |a: &[Vec3], b: &[Vec3]| a.iter().zip(b).map(|(a, b)| a.dot(*b)).sum::<f64>();
    let loss = dot(&f.positions, &tangent.positions) + dot(&f.normals, &tangent.normals);
    let flat = |s: StockInputs| {
        array(s.stock)
            .into_iter()
            .chain(s.operation.tools.into_iter().flatten())
            .chain(s.operation.pose.angles)
            .chain(s.operation.pose.shift)
    };
    assert!((loss - flat(g).zip(flat(d)).map(|(a, b)| a * b).sum::<f64>()).abs() < 1e-10);
    let trial = |h: f64| {
        let mut y = x;
        y.stock = stock(std::array::from_fn(|i| {
            array(x.stock)[i] + h * array(d.stock)[i]
        }));
        for i in 0..2 {
            y.operation.pose.angles[i] += h * d.operation.pose.angles[i];
            for j in 0..3 {
                y.operation.tools[i][j] += h * d.operation.tools[i][j];
            }
        }
        for i in 0..3 {
            y.operation.pose.shift[i] += h * d.operation.pose.shift[i];
        }
        let local = plan.tools(y.operation.tools).unwrap();
        let q = plan.evaluate(&local, y).unwrap();
        (q.positions().to_vec(), q.sample().normals.clone())
    };
    for h in [1e-4, 1e-5] {
        let a = trial(h);
        let b = trial(-h);
        for ((p, q), v) in a.0.iter().zip(b.0).zip(&tangent.positions) {
            assert!(((*p - q) / (2. * h) - *v).norm() < 1e-6);
        }
        for ((p, q), v) in a.1.iter().zip(b.1).zip(&tangent.normals) {
            assert!(((*p - q) / (2. * h) - *v).norm() < 1e-6);
        }
    }
    let mut bad = x;
    bad.stock.radius += 0.01;
    assert!(matches!(plan.pull(&state, bad, &f), Err(Refusal::Context)));
    assert!(matches!(plan.push(&state, bad, d), Err(Refusal::Context)));
    assert!(matches!(other.push(&state, x, d), Err(Refusal::Context)));
    bad.stock.lengths[2] = 2. * bad.stock.radius;
    assert!(matches!(plan.evaluate(&eval, bad), Err(Refusal::Opening)));
    let mut invalid = d;
    invalid.stock.lengths[1] = f64::NAN;
    assert!(matches!(plan.push(&state, x, invalid), Err(Refusal::Seed)));
    let mut malformed = f;
    malformed.positions.pop();
    assert!(matches!(
        plan.pull(&state, x, &malformed),
        Err(Refusal::Seed)
    ));
    assert!(matches!(
        StockProgram::new(Rounds::Plain, initial, tools),
        Err(Refusal::Opening)
    ));
    assert_eq!(
        state.positions(),
        plan.evaluate(&eval, x).unwrap().positions()
    );
}
