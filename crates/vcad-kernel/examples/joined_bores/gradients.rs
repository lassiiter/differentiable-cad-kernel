//! Check every output slot, including zero velocities on the unedited stock.
use super::*;
use vcad_kernel::joined_replay::{Evaluation, Fields, Plan, Tools};

fn weight(i: usize, offset: usize) -> Vec3 {
    let w = |j: usize| (((i * 17 + j * 31 + offset) % 103) as f64 - 51.) / 512.;
    Vec3::new(w(0), w(1), w(2))
}

fn forces(e: &Evaluation<'_>) -> Fields {
    forces_at(e.positions(), &e.sample().normals)
}

pub(super) fn forces_at(p: &[Point3], n: &[Vec3]) -> Fields {
    Fields {
        positions: p
            .iter()
            .enumerate()
            .map(|(i, p)| weight(i, 0) + (*p - Point3::origin()) / 2048.)
            .collect(),
        normals: n
            .iter()
            .enumerate()
            .map(|(i, &n)| weight(i, 11) + n / 16.)
            .collect(),
    }
}

pub(super) fn values(v: &[Vec3]) -> Vec<[f64; 3]> {
    v.iter().map(|p| [p.x, p.y, p.z]).collect()
}

fn inspect(plan: &Plan<'_>, e: &Evaluation<'_>, tools: Tools, timing: bool) -> Value {
    let sample = e.sample();
    let mesh = &sample.mesh;
    let force = forces(e);
    let start = Instant::now();
    let pull = plan.pull(e, tools, &force).unwrap();
    let reverse = start.elapsed().as_secs_f64() * 1e6;
    let mut times = Vec::new();
    let mut columns = Vec::new();
    for i in 0..6 {
        let mut direction = [[0.; 3]; 2];
        direction[i / 3][i % 3] = 1.;
        let start = Instant::now();
        let v = plan.push(e, tools, direction).unwrap();
        times.push(start.elapsed().as_secs_f64() * 1e6);
        if !timing {
            columns.push(json!([values(&v.positions), values(&v.normals)]));
        }
        std::hint::black_box(v);
    }
    let mut result = json!({"push_us":times,"pull_us":reverse,"pull":pull});
    if !timing {
        result["p"] = json!(e
            .positions()
            .iter()
            .map(|p| [p.x, p.y, p.z])
            .collect::<Vec<_>>());
        result["n"] = json!(values(&sample.normals));
        result["i"] = json!(mesh.indices);
        result["faces"] = json!(mesh.face_ids);
        result["rates"] = json!(columns);
    }
    result
}

pub(super) fn measure(case: &Case, edited: Tools, timing: bool) -> Value {
    let p = replay::program(case);
    let mut row = json!({});
    for n in [24, 48] {
        let start = Instant::now();
        let plan = p.capture(n).unwrap();
        let capture = start.elapsed().as_secs_f64() * 1e6;
        let mut states = Vec::new();
        for tools in [p.base, edited] {
            let start = Instant::now();
            let eval = plan.evaluate(&p, n, tools).unwrap();
            let elapsed = start.elapsed().as_secs_f64() * 1e6;
            let mut state = inspect(&plan, &eval, tools, timing);
            state["replay_us"] = json!(elapsed);
            states.push(state);
        }
        row[n.to_string()] = json!({"capture_us":capture,"states":states});
    }
    row
}

#[test]
fn placed_motion_rejects_stale_seeds_and_transposes_corner_uses() {
    use vcad_kernel::joined_replay::Refusal;
    let p = vcad_kernel::joined_replay::Program {
        stock: Solid::cube(12., 10., 8.),
        height: 8.,
        base: [[1., 5., 5.], [1., 6.9, 5.]],
        angles: [29., -31.],
        shift: [2., -1., 0.5],
    };
    let plan = p.capture(24).unwrap();
    let other = p.capture(24).unwrap();
    let e = plan.evaluate(&p, 24, p.base).unwrap();
    let mut f = forces(&e);
    let d = [[0.1, -0.2, 0.04], [-0.15, 0.09, 0.03]];
    let v = plan.push(&e, p.base, d).unwrap();
    let g = plan.pull(&e, p.base, &f).unwrap();
    let dot = |a: &[Vec3], b: &[Vec3]| a.iter().zip(b).map(|(u, w)| u.dot(*w)).sum::<f64>();
    let lhs = dot(&v.positions, &f.positions) + dot(&v.normals, &f.normals);
    let rhs = d
        .iter()
        .flatten()
        .zip(g.iter().flatten())
        .map(|(u, w)| u * w)
        .sum::<f64>();
    assert!((lhs - rhs).abs() < 1e-11);
    let displaced = |h: f64| {
        let mut y = p.base;
        for (a, b) in y.iter_mut().flatten().zip(d.iter().flatten()) {
            *a += b * h;
        }
        plan.evaluate(&p, 24, y).unwrap()
    };
    let (plus, minus) = (displaced(1e-6), displaced(-1e-6));
    for ((a, b), u) in plus
        .positions()
        .iter()
        .zip(minus.positions())
        .zip(&v.positions)
    {
        assert!(((*a - *b) / 2e-6 - *u).norm() < 1e-7);
    }
    for ((a, b), u) in plus
        .sample()
        .normals
        .iter()
        .zip(&minus.sample().normals)
        .zip(&v.normals)
    {
        assert!(((*a - *b) / 2e-6 - *u).norm() < 1e-7);
    }
    assert!(matches!(
        plan.pull(&plus, p.base, &f),
        Err(Refusal::Context)
    ));
    assert!(matches!(plan.push(&plus, p.base, d), Err(Refusal::Context)));
    assert!(matches!(other.pull(&e, p.base, &f), Err(Refusal::Context)));
    assert!(matches!(other.push(&e, p.base, d), Err(Refusal::Context)));
    assert!(matches!(
        plan.push(&e, p.base, [[f64::NAN; 3]; 2]),
        Err(Refusal::Seed)
    ));
    f.normals.pop();
    assert!(matches!(plan.pull(&e, p.base, &f), Err(Refusal::Seed)));
    assert!(matches!(
        plan.evaluate(&p, 24, [p.base[1], p.base[0]]),
        Err(Refusal::Inverted(_))
    ));
    assert_eq!(plan.pull(&e, p.base, &forces(&e)).unwrap(), g);
}
