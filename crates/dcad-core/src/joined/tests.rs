use super::*;
use crate::ProgramSpec;
use serde_json::{json, Value};
use vcad_kernel_math::Vec3;

// Serialized by scripts/probe_double_drilled_rounds.py::part("one", ...).
fn fixture() -> Value {
    serde_json::from_str(include_str!("one.json")).unwrap()
}

fn program(graph: Value) -> Arc<Program> {
    let spec: ProgramSpec = serde_json::from_value(graph).unwrap();
    Arc::new(Program::from_spec(spec).unwrap())
}

fn theta() -> Vec<f64> {
    vec![12., 10., 8., 1.25, 1., 5., 5., 23., -31., 1., 6.8, 5.]
}

const SETTINGS: Settings = Settings {
    circle: 48,
    height: 1,
};

#[test]
fn reject_near_matches_by_structure() {
    let zero = json!({"op":"const","value":0.0});
    for (index, field, change) in [
        (2, "height", json!({"op":"const","value":10.})), // same value, different edit
        (5, "height", json!({"op":"param","index":2})),   // blind
        (6, "z", zero.clone()),
        (8, "y_deg", json!({"op":"param","index":7})),
        (1, "shape", zero.clone()),
        (1, "query", json!({"kind":"all"})),
        (
            1,
            "query",
            json!({"kind":"direction","axis":[{"op":"const","value":1.},zero,zero]}),
        ),
        (4, "a", json!(2)),
        (7, "op", json!("union")),
    ] {
        let mut g = fixture();
        g["nodes"][index][field] = change;
        assert!(
            Binding::new(program(g), theta()).is_err(),
            "{index} {field}"
        );
    }
    let mut g = fixture();
    g["nodes"][3] = json!({"op":"rotate","target":2,"x_deg":zero,"y_deg":{"op":"const","value":90.},"z_deg":zero});
    assert!(Binding::new(program(g), theta()).is_err());
    let mut g = fixture();
    g["nodes"]
        .as_array_mut()
        .unwrap()
        .push(json!({"op":"fillet","target":10,"radius":{"op":"const","value":0.1}}));
    g["output"] = json!(11);
    assert!(Binding::new(program(g), theta()).is_err());
}

#[test]
fn recheck_selection_and_reject_topology_changes() {
    let p = program(fixture());
    let q = Binding::new(p.clone(), theta())
        .unwrap()
        .capture(SETTINGS, None, true)
        .unwrap();
    let before = q.geometry().positions().to_vec();
    let mut x = theta();
    x[2] = 4.; // query is now exactly at a corner
    assert!(matches!(q.trial(x, true), Err(Error::Selection)));
    for (radius, center) in [(1., 7.), (1., 7.1), (0.5, 5.1), (1., 5.)] {
        let mut x = theta();
        x[9] = radius;
        x[10] = center;
        assert!(q.trial(x.clone(), true).is_err());
        assert!(Binding::new(p.clone(), x)
            .unwrap()
            .capture(SETTINGS, None, true)
            .is_err());
    }
    assert_eq!(q.geometry().positions(), before);
    q.validate_reuse(&p, &theta(), SETTINGS, None, true)
        .unwrap();
}

#[test]
fn program_identity_retention_and_layout() {
    let p = program(fixture());
    let q = Binding::new(p.clone(), theta())
        .unwrap()
        .capture(SETTINGS, None, true)
        .unwrap();
    let mut sig = q.geometry().signature();
    sig.connectivity_hash ^= 1;
    assert!(q
        .validate_reuse(&p, &theta(), SETTINGS, Some(sig), true)
        .is_err());
    assert!(q
        .validate_reuse(&program(fixture()), &theta(), SETTINGS, None, true)
        .is_err());
    for s in [
        Settings {
            height: 2,
            ..SETTINGS
        },
        Settings {
            circle: 24,
            ..SETTINGS
        },
    ] {
        assert!(q.validate_reuse(&p, &theta(), s, None, true).is_err());
    }
    assert!(q.push(&[]).is_err());
    assert!(q.push(&[f64::NAN; 12]).is_err());
    let val = q.trial(theta(), false).unwrap();
    val.validate_reuse(&p, &theta(), SETTINGS, None, false)
        .unwrap();
    assert!(val
        .validate_reuse(&p, &theta(), SETTINGS, None, true)
        .is_err());
    assert!(val.trial(theta(), true).is_err());
    assert!(val.push(&theta()).is_err());
    assert!(val.pull(&forces(&val)).is_err());
}

fn forces(q: &ProgramCapture) -> Fields {
    let make = |n: usize| {
        (0..n)
            .map(|i| Vec3::new((i % 7) as f64 - 3., 1., -0.5) / 128.)
            .collect()
    };
    Fields {
        positions: make(q.geometry().positions().len()),
        normals: make(q.geometry().sample().normals.len()),
    }
}

#[test]
fn nonlinear_shared_reordered_and_dead_parameters() {
    let mut g = fixture();
    // The radius is driven by the last parameter. Parameter 4 controls
    // both rotations and translation. Parameter 7 is now dead.
    let u = json!({"op":"param","index":4});
    let v = json!({"op":"param","index":11});
    g["nodes"][2]["radius"] = v;
    g["nodes"][6]["y"] = json!({"op":"const","value":5.});
    g["nodes"][8]["x_deg"] = json!({"op":"mul","a":u,"b":u});
    g["nodes"][9]["z_deg"] = json!({"op":"add","a":u,"b":{"op":"param","index":8}});
    g["nodes"][10]["x"] = json!({"op":"sin","a":u});
    g["nodes"]
        .as_array_mut()
        .unwrap()
        .push(json!({"op":"sphere","radius":{"op":"log","a":{"op":"param","index":7}}}));
    let p = program(g);
    let mut x = theta();
    x[11] = 1.;
    x[7] = 0.;
    let q = Binding::new(p.clone(), x.clone())
        .unwrap()
        .capture(SETTINGS, None, true)
        .unwrap();
    let mut stale = x.clone();
    stale[7] = -0.;
    assert!(q.validate_reuse(&p, &stale, SETTINGS, None, true).is_err());
    stale[7] = 2.;
    assert!(q.validate_reuse(&p, &stale, SETTINGS, None, true).is_err());
    for u in [1., 1.5] {
        x[4] = u;
        let child = q.trial(x.clone(), true).unwrap();
        let f = forces(&child);
        let raw = child.geometry().pull(&f).unwrap().operation;
        let g = child.pull(&f).unwrap();
        assert_eq!(g[7], 0.);
        assert_eq!(g[11], raw.tools[0][0]);
        let pose = raw.pose;
        assert!(
            (g[4] - 2. * u * pose.angles[0] - pose.angles[1] - u.cos() * pose.shift[0]).abs()
                < 1e-10
        );
        let mut dir = [0.; 12];
        dir[4] = 1.;
        let v = child.push(&dir).unwrap();
        let at = |h: f64| {
            let mut xx = x.clone();
            xx[4] += h;
            child.trial(xx, false).unwrap()
        };
        for h in [1e-4, 1e-5] {
            let (a, b) = (at(h), at(-h));
            let (a, b) = (a.geometry(), b.geometry());
            for ((&a, &b), &velocity) in a.positions().iter().zip(b.positions()).zip(&v.positions) {
                assert!(((a - b) / (2. * h) - velocity).norm() < 1e-6);
            }
            for ((&a, &b), &velocity) in a
                .sample()
                .normals
                .iter()
                .zip(&b.sample().normals)
                .zip(&v.normals)
            {
                assert!(((a - b) / (2. * h) - velocity).norm() < 1e-6);
            }
        }
    }
}

#[test]
fn no_silent_gradient_at_branch_tie() {
    let mut g = fixture();
    g["nodes"][2]["radius"] =
        json!({"op":"min","a":{"op":"param","index":4},"b":{"op":"param","index":9}});
    let p = program(g);
    assert!(matches!(
        Binding::new(p.clone(), theta()),
        Err(Error::Expression)
    ));
    let mut x = theta();
    x[4] = 0.97;
    let q = Binding::new(p, x)
        .unwrap()
        .capture(SETTINGS, None, true)
        .unwrap();
    assert!(matches!(q.trial(theta(), true), Err(Error::Expression)));
}

#[test]
fn continuous_volume_at_accepted_dimensions() {
    let p = program(fixture());
    let x = theta();
    let q = Binding::new(p, x.clone())
        .unwrap()
        .capture(SETTINGS, None, true)
        .unwrap();
    let grad = q.solid_volume_pullback(1.).unwrap();
    let area = q.solid_volume().unwrap() / x[2];
    assert!((grad[2] - area).abs() < 1e-10);
    assert_eq!(&grad[7..9], &[0., 0.]);
    assert_eq!(grad[5], -grad[10]);
    assert!(grad[5] > 0.);
    let seed = vec![0.1; x.len()];
    let v = q.solid_volume_rate(&seed).unwrap();
    assert!((v - grad.iter().sum::<f64>() * 0.1).abs() < 1e-10);
    let mut y = x;
    y[2] += 0.5;
    let child = q.trial(y, false).unwrap();
    assert!((child.solid_volume().unwrap() - area * 8.5).abs() < 1e-10);
    assert!(child.solid_volume_rate(&seed).is_err());
    assert!(child.solid_volume_pullback(1.).is_err());
    assert!(q.solid_volume_rate(&[]).is_err());
    assert!(q.solid_volume_pullback(f64::INFINITY).is_err());
}
