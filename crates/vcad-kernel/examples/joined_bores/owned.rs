//! Exercise solver-owned handles across builder and parent lifetimes.
use super::*;
use gradients::forces_at;
use std::sync::Arc;
use stock::{array, stock, variation};
use vcad_kernel::joined_replay::{
    Capture, Evaluation, Parameters, Placement, Refusal, Rounds, Settings, StockInputs, StockPlan,
    StockProgram,
};

fn inputs(case: &Case) -> (Rounds, StockInputs) {
    let v = case.x;
    let kind = match case.scope.as_str() {
        "plain" => Rounds::Plain,
        "one" => Rounds::Origin,
        "vertical" => Rounds::Vertical,
        "all" => Rounds::All,
        _ => panic!("unknown stock"),
    };
    let x = StockInputs {
        stock: stock([
            v[0],
            v[1],
            v[2],
            if kind == Rounds::Plain { 0. } else { v[3] },
        ]),
        operation: Parameters {
            tools: [[v[4], v[5], v[6]], [v[9], v[10], v[11]]],
            pose: Placement {
                angles: [v[7], v[8]],
                shift: case.shift,
            },
        },
    };
    (kind, x)
}

fn program(kind: Rounds, x: StockInputs) -> Arc<StockProgram> {
    Arc::new(StockProgram::new(kind, x.stock, x.operation.tools).unwrap())
}

pub(super) fn initial(case: &Case, n: u32) -> Capture {
    let (kind, x) = inputs(case);
    program(kind, x)
        .capture_owned(
            x,
            Settings {
                circle: n,
                height: 1,
            },
            None,
            true,
        )
        .unwrap()
}

fn inspect(q: &Capture, original: Option<(&StockPlan<'_>, &Evaluation<'_>)>) -> Value {
    let x = q.inputs();
    let f = forces_at(q.positions(), &q.sample().normals);
    let t = Instant::now();
    let dual = q.pull(&f).unwrap();
    let pull = t.elapsed().as_secs_f64() * 1e6;
    let reference = original.map(|(plan, e)| {
        let s = plan.evaluate(e, x).unwrap();
        assert_eq!(q.positions(), s.positions());
        assert_eq!(q.sample().normals, s.sample().normals);
        assert_eq!(q.sample().mesh.vertices, s.sample().mesh.vertices);
        assert_eq!(q.sample().mesh.indices, s.sample().mesh.indices);
        assert_eq!(q.sample().mesh.face_ids, s.sample().mesh.face_ids);
        assert_eq!(q.sample().mesh.face_kinds, s.sample().mesh.face_kinds);
        assert_eq!(dual, plan.pull(&s, x, &f).unwrap());
        (plan, s)
    });
    let count = if x.stock.radius == 0. { 3 } else { 4 };
    let mut pushes = Vec::new();
    let mut worst = 0_f64;
    let dot = |a: &[Vec3], b: &[Vec3]| a.iter().zip(b).map(|(u, v)| u.dot(*v)).sum::<f64>();
    let grads = array(dual.stock)
        .into_iter()
        .take(count)
        .chain(dual.operation.tools.into_iter().flatten())
        .chain(dual.operation.pose.angles)
        .chain(dual.operation.pose.shift);
    for (i, g) in grads.enumerate() {
        let mut d = StockInputs::default();
        if i < count {
            d.stock = variation(i, 1.)
        } else {
            d.operation = placement::basis(i - count, 1.)
        };
        let t = Instant::now();
        let v = q.push(d).unwrap();
        pushes.push(t.elapsed().as_secs_f64() * 1e6);
        if let Some((plan, state)) = &reference {
            let r = plan.push(state, x, d).unwrap();
            assert_eq!(r.positions, v.positions);
            assert_eq!(r.normals, v.normals);
        }
        let adjoint = dot(&f.positions, &v.positions) + dot(&f.normals, &v.normals);
        let err = (adjoint - g).abs();
        assert!(err.is_finite() && err < 1e-6);
        worst = worst.max(err);
    }
    json!({"push_us":pushes,"pull_us":pull,"adjoint":worst,"pull":array(dual.stock),
        "angles":dual.operation.pose.angles,"shift":dual.operation.pose.shift,"tools":dual.operation.tools,
        "vertices":q.positions().len(),"corners":q.sample().normals.len()})
}

fn reject(q: &Capture, kind: Rounds) {
    let x = q.inputs();
    let f = forces_at(q.positions(), &q.sample().normals);
    let g = q.pull(&f).unwrap();
    let p = q.positions().to_vec();
    let n = q.sample().normals.clone();
    let mut bad = x;
    bad.stock.lengths[0] = x.operation.tools[0][1];
    assert!(matches!(q.trial(bad, true), Err(Refusal::Opening)));
    bad = x;
    bad.operation.tools = [[1., 5., 5.], [1., 7., 5.]];
    assert!(matches!(q.trial(bad, true), Err(Refusal::Opening)));
    if matches!(kind, Rounds::Origin | Rounds::Vertical) {
        bad = x;
        bad.stock.radius = 0.001 / (1. - (std::f64::consts::PI / 80.).cos()) + 1e-5;
        assert!(matches!(q.trial(bad, true), Err(Refusal::Layout)));
    }
    assert_eq!(g, q.pull(&f).unwrap());
    assert_eq!(p, q.positions());
    assert_eq!(n, q.sample().normals);
}

pub(super) fn measure(case: &Case, edited: [f64; 4]) -> Value {
    let (kind, base) = inputs(case);
    let mut x = base;
    x.stock = stock(edited);
    if kind == Rounds::Plain {
        x.stock.radius = 0.;
    }
    let mut result = json!({});
    for n in [24, 48] {
        let t = Instant::now();
        let handle = initial(case, n);
        let capture = t.elapsed().as_secs_f64() * 1e6;
        let reference = (!case.timing).then(|| program(kind, base));
        let plan = reference.as_ref().map(|p| p.capture(n).unwrap());
        let eval = plan
            .as_ref()
            .map(|p| p.tools(base.operation.tools).unwrap());
        let check = plan.as_ref().zip(eval.as_ref());
        let a = inspect(&handle, check);
        let t = Instant::now();
        let child = handle.trial(x, true).unwrap();
        let trial = t.elapsed().as_secs_f64() * 1e6;
        assert!(handle.same_mesh_layout(&child));
        assert_eq!(handle.inputs(), base);
        if !case.timing {
            reject(&handle, kind);
            assert_eq!(a["pull"], inspect(&handle, None)["pull"]);
        }
        drop(handle);
        if !case.timing {
            reject(&child, kind);
        }
        let b = inspect(&child, check);
        let t = Instant::now();
        let step = child.export_step_bytes().unwrap();
        let export = t.elapsed().as_secs_f64() * 1e6;
        if !case.path.is_empty() && n == 48 {
            std::fs::write(&case.path, &step).unwrap();
        }
        let sig = child.signature();
        result[n.to_string()] = json!({"capture_us":capture,"trial_us":trial,"step_us":export,"bytes":step.len(),
            "signature":[sig.vertices,sig.edges,sig.faces,sig.loops,sig.connectivity_hash],"states":[a,b],"checked":!case.timing});
    }
    result
}

#[test]
fn owned_lifetime_exact_reuse_and_value_only() {
    fn require_owned<T: Send + Sync + 'static>() {}
    require_owned::<Capture>();
    for scope in ["plain", "one", "vertical", "all"] {
        let case:Case=serde_json::from_value(json!({"scope":scope,"x":[12.,10.,8.,1.25,1.,5.,5.,0.,0.,1.,6.9,5.],"shift":[0.,0.,0.],"path":""})).unwrap();
        let (kind, x) = inputs(&case);
        let p = program(kind, x);
        let s = Settings {
            circle: 24,
            height: 1,
        };
        let a = p.capture_owned(x, s, None, true).unwrap();
        let sig = Some(a.signature());
        a.validate_reuse(&p, x, s, sig, true).unwrap();
        assert_eq!(
            a.validate_reuse(&program(kind, x), x, s, sig, true),
            Err(Refusal::Context)
        );
        for bad in [Settings { circle: 48, ..s }, Settings { height: 2, ..s }] {
            assert_eq!(
                a.validate_reuse(&p, x, bad, sig, true),
                Err(Refusal::Context)
            );
        }
        assert!(p
            .capture_owned(x, Settings { height: 2, ..s }, None, true)
            .is_err());
        let mut stale = x;
        stale.operation.pose.shift[0] = -0.;
        assert_eq!(
            a.validate_reuse(&p, stale, s, None, true),
            Err(Refusal::Context)
        );
        let mut invalid = a.signature();
        invalid.connectivity_hash ^= 1;
        assert_eq!(
            a.validate_reuse(&p, x, s, Some(invalid), true),
            Err(Refusal::Layout)
        );
        assert!(matches!(
            p.capture_owned(x, s, Some(invalid), true),
            Err(Refusal::Layout)
        ));
        let mut edit = x;
        edit.stock.lengths[2] += 0.25;
        edit.operation.tools[0][0] += 0.002;
        let b = a.trial(edit, false).unwrap();
        assert!(a.same_mesh_layout(&b));
        assert!(a.validate_reuse(&p, edit, s, sig, true).is_err());
        b.validate_reuse(&p, edit, s, sig, false).unwrap();
        assert_eq!(
            b.validate_reuse(&p, edit, s, sig, true),
            Err(Refusal::Context)
        );
        assert!(b.trial(x, true).is_err() && b.export_step_bytes().is_ok());
        let mut f = forces_at(b.positions(), &b.sample().normals);
        assert!(b.pull(&f).is_err() && b.push(StockInputs::default()).is_err());
        f.normals.pop();
        assert!(matches!(a.pull(&f), Err(Refusal::Seed)));
        let c = a.trial(edit, true).unwrap();
        drop(a);
        drop(p);
        assert!(b.same_mesh_layout(&c));
        assert_eq!(b.positions(), c.positions());
        inspect(&c, None);
        measure(&case, [12.375, 9.75, 8.125, 1.275]);
    }
}
