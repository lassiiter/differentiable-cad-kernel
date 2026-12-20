//! Drive solidgrad programs serialized by Python against a separate typed capture.
use solidgrad_core::{
    joined::{Binding, ProgramCapture},
    Program,
};
use serde::Deserialize;
use serde_json::{json, Value};
use std::{
    io::{self, BufRead},
    sync::Arc,
    time::Instant,
};
use solidgrad::joined_replay::{
    Capture, Fields, Parameters, Placement, Rounds, Settings, Stock, StockInputs, StockProgram,
};
use solidgrad_math::{Point3, Vec3};

#[derive(Deserialize)]
struct Case {
    spec: String,
    scope: String,
    x: [f64; 12],
    edited: [f64; 12],
    shift: [f64; 3],
    gap: f64,
    path: String,
    timing: bool,
    #[serde(default)]
    buffers: bool,
}

fn typed(x: [f64; 12], shift: [f64; 3]) -> StockInputs {
    let [w, d, h, r, b, u, v, rx, rz, c, s, t] = x;
    StockInputs {
        stock: Stock {
            lengths: [w, d, h],
            radius: r,
        },
        operation: Parameters {
            tools: [[b, u, v], [c, s, t]],
            pose: Placement {
                angles: [rx, rz],
                shift,
            },
        },
    }
}

impl Case {
    fn rounds(&self) -> Rounds {
        match self.scope.as_str() {
            "plain" => Rounds::Plain,
            "one" => Rounds::Origin,
            "vertical" => Rounds::Vertical,
            "all" => Rounds::All,
            _ => panic!("unexpected stock"),
        }
    }
    fn slots(&self) -> impl Iterator<Item = usize> {
        let plain = self.rounds() == Rounds::Plain;
        (0..12).filter(move |&i| i != 3 || !plain)
    }
    fn theta(&self, x: [f64; 12]) -> Vec<f64> {
        self.slots().map(|i| x[i]).collect()
    }
    fn input(&self, mut x: [f64; 12]) -> StockInputs {
        if self.rounds() == Rounds::Plain {
            x[3] = 0.;
        }
        typed(x, self.shift)
    }
}

fn weight(i: usize, k: usize) -> Vec3 {
    let w = |j: usize| (((17 * i + 31 * j + k) % 103) as f64 - 51.) / 512.;
    Vec3::new(w(0), w(1), w(2))
}
fn loss_gradient(q: &Capture) -> Fields {
    Fields {
        positions: q
            .positions()
            .iter()
            .enumerate()
            .map(|(i, p)| weight(i, 0) + (*p - Point3::origin()) / 2048.)
            .collect(),
        normals: q
            .sample()
            .normals
            .iter()
            .enumerate()
            .map(|(i, &n)| weight(i, 11) + n / 16.)
            .collect(),
    }
}

fn dot(a: &Fields, b: &Fields) -> f64 {
    a.positions
        .iter()
        .chain(&a.normals)
        .zip(b.positions.iter().chain(&b.normals))
        .map(|(x, y)| x.dot(*y))
        .sum()
}

// Check the typed fields and transpose in the author's original order.
fn compare(case: &Case, q: &ProgramCapture, reference: &Capture, f: &Fields, pull: &[f64]) -> f64 {
    let g = q.geometry();
    assert_eq!(g.inputs(), reference.inputs());
    assert_eq!(g.signature(), reference.signature());
    assert_eq!(g.positions(), reference.positions());
    assert_eq!(g.sample().normals, reference.sample().normals);
    let (a, b) = (&g.sample().mesh, &reference.sample().mesh);
    assert_eq!(a.vertices, b.vertices);
    assert_eq!(a.indices, b.indices);
    assert_eq!(a.face_ids, b.face_ids);
    assert_eq!(a.face_kinds, b.face_kinds);
    let dual = reference.pull(f).unwrap();
    let [[r1, x1, y1], [r2, x2, y2]] = dual.operation.tools;
    let [rx, rz] = dual.operation.pose.angles;
    let [w, d, h] = dual.stock.lengths;
    assert_eq!(
        pull,
        case.theta([w, d, h, dual.stock.radius, r1, x1, y1, rx, rz, r2, x2, y2])
    );
    let mut worst = 0f64;
    for (k, i) in case.slots().enumerate() {
        let mut v = [0.; 12];
        v[i] = 1.;
        let a = q.push(&case.theta(v)).unwrap();
        let b = reference.push(typed(v, [0.; 3])).unwrap();
        assert_eq!(a.positions, b.positions);
        assert_eq!(a.normals, b.normals);
        let err = (dot(f, &a) - pull[k]).abs();
        assert!(err < 1e-6);
        worst = worst.max(err);
    }
    worst
}

fn velocities(a: &Capture, b: &Capture, h: f64) -> Fields {
    Fields {
        positions: a
            .positions()
            .iter()
            .zip(b.positions())
            .map(|(&x, &y)| (x - y) / (2. * h))
            .collect(),
        normals: a
            .sample()
            .normals
            .iter()
            .zip(&b.sample().normals)
            .map(|(&x, &y)| (x - y) / (2. * h))
            .collect(),
    }
}

// Stock and pose move everywhere. Perturb drill geometry away from contact.
// Use the exact quadratic loss difference via its endpoint-average gradient.
fn differences(case: &Case, q: &ProgramCapture, gradient: &[f64]) -> Value {
    let mut v = [0.3, -0.2, 0.4, 0.1, 0., 0., 0., 1.5, -2., 0., 0., 0.];
    if case.gap <= -0.1 {
        v[4..7].copy_from_slice(&[0.02, 0.03, -0.04]);
        v[9..12].copy_from_slice(&[-0.05, 0.01, 0.02]);
    }
    let direction = case.theta(v);
    let rate = q.push(&direction).unwrap();
    let adjoint: f64 = direction.iter().zip(gradient).map(|(x, g)| x * g).sum();
    let edit = |h: f64| {
        let x = q
            .parameters()
            .iter()
            .zip(&direction)
            .map(|(x, d)| x + h * d)
            .collect();
        let child = q.trial(x, false).unwrap();
        assert!(q.geometry().same_mesh_layout(child.geometry()));
        child
    };
    let max = |a: &[Vec3], b: &[Vec3]| {
        a.iter()
            .zip(b)
            .map(|(&x, &y)| (x - y).norm())
            .fold(0., f64::max)
    };
    json!([1e-4, 1e-5].map(|h| {
        let (a, b) = (edit(h), edit(-h));
        let fd = velocities(a.geometry(), b.geometry(), h);
        let loss =
            (dot(&loss_gradient(a.geometry()), &fd) + dot(&loss_gradient(b.geometry()), &fd)) / 2.;
        [
            h,
            max(&rate.positions, &fd.positions),
            max(&rate.normals, &fd.normals),
            (loss - adjoint).abs(),
        ]
    }))
}

fn inspect(case: &Case, q: &ProgramCapture, reference: Option<&Capture>) -> Value {
    let f = loss_gradient(q.geometry());
    let t = Instant::now();
    let gradient = q.pull(&f).unwrap();
    let pull = t.elapsed().as_secs_f64() * 1e6;
    let mut out = json!({"pull_us":pull,"gradient":gradient});
    if let Some(r) = reference {
        out["adjoint"] = json!(compare(case, q, r, &f, &gradient));
        out["central"] = differences(case, q, &gradient);
        let mut bad = q.parameters().to_vec();
        bad[0] = 1.;
        assert!(q.trial(bad, true).is_err());
        assert_eq!(gradient, q.pull(&f).unwrap());
    }
    out
}

// A reference independent of the PyO3 packing, parameter binding and torch.
// Use native arrays from the original typed builder for both stock states.
fn buffers(q: &Capture) -> Value {
    let sample = q.sample();
    let positions: Vec<_> = q.positions().iter().map(|p| [p.x, p.y, p.z]).collect();
    let normals: Vec<_> = sample.normals.iter().map(|n| [n.x, n.y, n.z]).collect();
    json!({"positions":positions,"normals":normals,"indices":sample.mesh.indices,
        "owners":sample.mesh.face_ids})
}

fn run(case: &Case) -> Value {
    let program = Arc::new(Program::from_json(&case.spec).unwrap());
    let mut out = json!({});
    for circle in [24, 48] {
        let settings = Settings { circle, height: 1 };
        if case.buffers {
            let x = case.input(case.x);
            let source =
                Arc::new(StockProgram::new(case.rounds(), x.stock, x.operation.tools).unwrap());
            let q = source.capture_owned(x, settings, None, true).unwrap();
            let child = q.trial(case.input(case.edited), true).unwrap();
            out[circle.to_string()] = json!([buffers(&q), buffers(&child)]);
            continue;
        }
        let theta = case.theta(case.x);
        let edit = case.theta(case.edited);
        let t = Instant::now();
        let binding = Binding::new(program.clone(), theta.clone()).unwrap();
        let bind = t.elapsed().as_secs_f64() * 1e6;
        let t = Instant::now();
        let q = binding.capture(settings, None, true).unwrap();
        let capture = t.elapsed().as_secs_f64() * 1e6;
        let first = (!case.timing).then(|| {
            let x = case.input(case.x);
            Arc::new(StockProgram::new(case.rounds(), x.stock, x.operation.tools).unwrap())
                .capture_owned(x, settings, None, true)
                .unwrap()
        });
        let a = inspect(case, &q, first.as_ref());
        let t = Instant::now();
        let child = q.trial(edit.clone(), true).unwrap();
        let trial = t.elapsed().as_secs_f64() * 1e6;
        let signature = q.geometry().signature();
        assert!(q.geometry().same_mesh_layout(child.geometry()));
        q.validate_reuse(&program, &theta, settings, Some(signature), true)
            .unwrap();
        assert!(child
            .validate_reuse(&program, &theta, settings, None, true)
            .is_err());
        child
            .validate_reuse(&program, &edit, settings, Some(signature), true)
            .unwrap();
        drop(q);
        let second = first.map(|p| p.trial(case.input(case.edited), true).unwrap());
        let b = inspect(case, &child, second.as_ref());
        if circle == 48 && !case.path.is_empty() {
            std::fs::write(&case.path, child.geometry().export_step_bytes().unwrap()).unwrap();
        }
        out[circle.to_string()] = json!({"bind_us":bind,"capture_us":capture,"trial_us":trial,
            "states":[a,b],"signature":[signature.vertices,signature.edges,signature.faces,
            signature.loops,signature.connectivity_hash]});
    }
    out
}

fn main() {
    for line in io::stdin().lock().lines() {
        let q: Case = serde_json::from_str(&line.unwrap()).unwrap();
        println!("{}", run(&q));
    }
}
