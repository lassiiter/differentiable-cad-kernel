//! Posed buffer readback and same-plan central differences.
use super::*;
use gradients::{forces_at, values};
use vcad_kernel::joined_replay::{Fields, Parameters, Placed, Placement, Tools};

pub(super) fn basis(i: usize, v: f64) -> Parameters {
    let mut d = Parameters::default();
    match i {
        0..=5 => d.tools[i / 3][i % 3] = v,
        6..=7 => d.pose.angles[i - 6] = v,
        _ => d.pose.shift[i - 8] = v,
    }
    d
}
fn error(a: &Placed<'_>, b: &Placed<'_>, v: &Fields, h: f64) -> [f64; 2] {
    let mut out = [0_f64; 2];
    for ((x, y), d) in a.positions().iter().zip(b.positions()).zip(&v.positions) {
        out[0] = out[0].max(((*x - *y) / (2. * h) - *d).norm());
    }
    for ((x, y), d) in a
        .sample()
        .normals
        .iter()
        .zip(&b.sample().normals)
        .zip(&v.normals)
    {
        out[1] = out[1].max(((*x - *y) / (2. * h) - *d).norm());
    }
    out
}
fn coords(p: &[Point3]) -> Vec<[f64; 3]> {
    p.iter().map(|q| [q.x, q.y, q.z]).collect()
}

pub(super) fn measure(case: &Case, edited: Tools, [rx, rz, u, v, w]: [f64; 5]) -> Value {
    let p = replay::program(case);
    let pose = Placement {
        angles: [rx, rz],
        shift: [u, v, w],
    };
    let mut other = replay::program(case);
    other.angles = pose.angles;
    other.shift = pose.shift;
    let mut row = json!({});
    for n in [24, 48] {
        let plan = p.capture(n).unwrap();
        let mut states = Vec::new();
        for tools in [p.base, edited] {
            let eval = plan.evaluate(&p, n, tools).unwrap();
            let params = Parameters { pose, tools };
            let start = Instant::now();
            let current = plan.place(&eval, params).unwrap();
            let elapsed = start.elapsed().as_secs_f64() * 1e6;
            let sample = current.sample();
            let f = forces_at(current.positions(), &sample.normals);
            let start = Instant::now();
            let dual = plan.pull_placed(&current, params, &f).unwrap();
            let reverse = start.elapsed().as_secs_f64() * 1e6;
            let mut rates = Vec::new();
            let mut times = Vec::new();
            let mut fd = Vec::new();
            for i in 0..11 {
                let start = Instant::now();
                let tangent = plan.push_placed(&current, params, basis(i, 1.)).unwrap();
                times.push(start.elapsed().as_secs_f64() * 1e6);
                if !case.timing {
                    rates.push(json!([
                        values(&tangent.positions),
                        values(&tangent.normals)
                    ]));
                    if i >= 6 {
                        let trial = |h: f64| {
                            let mut y = params;
                            if i < 8 {
                                y.pose.angles[i - 6] += h;
                            } else {
                                y.pose.shift[i - 8] += h;
                            }
                            plan.place(&eval, y).unwrap()
                        };
                        fd.push([1e-4, 1e-5].map(|h| error(&trial(h), &trial(-h), &tangent, h)));
                    }
                }
                std::hint::black_box(tangent);
            }
            let mut result = json!({"place_us":elapsed,"pull_us":reverse,"push_us":times,
                "pull":dual.tools,"angle":dual.pose.angles,"translation":dual.pose.shift});
            if !case.timing {
                let fresh = other.build(tools).unwrap().to_mesh(n);
                let m = &sample.mesh;
                let original = &eval.sample().mesh;
                assert!(
                    m.indices == original.indices
                        && m.face_ids == original.face_ids
                        && m.face_kinds == original.face_kinds
                );
                let mut collapse = params;
                collapse.pose.shift = [1e12; 3];
                assert!(matches!(
                    plan.place(&eval, collapse),
                    Err(vcad_kernel::joined_replay::Refusal::Layout)
                ));
                let restore = plan.place(&eval, params).unwrap();
                assert_eq!(restore.positions(), current.positions());
                assert_eq!(restore.sample().normals, sample.normals);
                result["p"] = json!(coords(current.positions()));
                result["n"] = json!(values(&sample.normals));
                result["i"] = json!(m.indices);
                result["faces"] = json!(m.face_ids);
                result["source"] =
                    json!([coords(eval.positions()), values(&eval.sample().normals)]);
                result["fresh"] = json!({"changed":fresh.indices!=m.indices || fresh.face_ids!=m.face_ids,
                    "xyz":fresh.vertices});
                result["rates"] = json!(rates);
                result["fd"] = json!(fd);
                result["collapse_refused"] = json!(true);
            }
            states.push(result);
        }
        row[n.to_string()] = json!(states);
    }
    row
}

#[test]
fn pose_reuse_and_mixed_torque() {
    use vcad_kernel::joined_replay::{Program, Refusal};
    let p = Program {
        stock: Solid::cube(12., 10., 8.).fillet(1.25).unwrap(),
        height: 8.,
        base: [[1., 5., 5.], [1., 6.9, 5.]],
        angles: [-21., 34.],
        shift: [2., 3., -4.],
    };
    let plan = p.capture(24).unwrap();
    let e = plan.evaluate(&p, 24, p.base).unwrap();
    let params = Parameters {
        tools: p.base,
        pose: Placement {
            angles: [124., -39.],
            shift: [-2., 0.5, 1.3],
        },
    };
    let a = plan.place(&e, params).unwrap();
    let f = forces_at(a.positions(), &a.sample().normals);
    let d = Parameters {
        tools: [[0.2, -0.1, 0.3], [0.07, -0.11, 0.31]],
        pose: Placement {
            angles: [-1., 3.5],
            shift: [0.12, -0.38, 0.15],
        },
    };
    let push = plan.push_placed(&a, params, d).unwrap();
    let g = plan.pull_placed(&a, params, &f).unwrap();
    let dot = |a: &[Vec3], b: &[Vec3]| a.iter().zip(b).map(|(u, w)| u.dot(*w)).sum::<f64>();
    let actual = dot(&f.positions, &push.positions) + dot(&f.normals, &push.normals);
    let flatten = |x: Parameters| {
        x.tools
            .into_iter()
            .flatten()
            .chain(x.pose.angles)
            .chain(x.pose.shift)
    };
    let dual = flatten(g).zip(flatten(d)).map(|(a, b)| a * b).sum::<f64>();
    assert!((actual - dual).abs() < 1e-10);
    let mut other = params;
    other.pose.angles[0] += 0.01;
    assert!(matches!(
        plan.push_placed(&a, other, d),
        Err(Refusal::Context)
    ));
    assert!(matches!(
        plan.pull_placed(&a, other, &f),
        Err(Refusal::Context)
    ));
    other = params;
    other.tools[0][0] += 1e-6;
    assert!(matches!(plan.place(&e, other), Err(Refusal::Context)));
    other = params;
    other.pose.shift = [1e12; 3];
    assert!(matches!(plan.place(&e, other), Err(Refusal::Layout)));
    assert_eq!(plan.pull_placed(&a, params, &f).unwrap(), g);
}

#[test]
fn posed_stock_keeps_its_outer_arc_stations() {
    for scope in ["one", "vertical"] {
        let case: Case = serde_json::from_value(json!({
            "scope":scope, "x":[12.,10.,8.,1.25,1.,5.,5.,0.,0.,1.,6.9,5.],
            "path":"", "shift":[0.,0.,0.]
        }))
        .unwrap();
        let p = replay::program(&case);
        let mut other = replay::program(&case);
        other.angles = [126., -31.];
        other.shift = [2.75, -1.125, 3.25];
        let pose = Placement {
            angles: other.angles,
            shift: other.shift,
        };
        let fresh = other.build(p.base).unwrap();
        for n in [24, 48] {
            let plan = p.capture(n).unwrap();
            let e = plan.evaluate(&p, n, p.base).unwrap();
            let moved = plan
                .place(
                    &e,
                    Parameters {
                        tools: p.base,
                        pose,
                    },
                )
                .unwrap();
            let m = fresh.to_mesh(n);
            assert_eq!(m.vertices.len(), moved.sample().mesh.vertices.len());
            for (&x, &y) in m.vertices.iter().zip(&moved.sample().mesh.vertices) {
                assert!((x - y).abs() < 2e-6);
            }
        }
    }
}
