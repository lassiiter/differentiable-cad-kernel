//! Compare frozen material samples against independent fresh tessellations.
use super::*;
use vcad_kernel::joined_replay::{Program, Sample, Tools};

pub(super) fn program(case: &Case) -> Program {
    let x = case.x;
    Program {
        stock: case.stock(),
        height: x[2],
        base: [[x[4], x[5], x[6]], [x[9], x[10], x[11]]],
        angles: [x[7], x[8]],
        shift: case.shift,
    }
}

fn cosine(s: &Sample) -> f64 {
    let mut smallest = 1.0_f64;
    assert_eq!(s.normals.len(), s.mesh.indices.len());
    for (tri, ns) in s
        .mesh
        .indices
        .as_chunks::<3>()
        .0
        .iter()
        .zip(s.normals.as_chunks::<3>().0)
    {
        let [a, b, c] = tri.map(|i| {
            let p = &s.mesh.vertices[3 * i as usize..];
            Vec3::new(p[0] as f64, p[1] as f64, p[2] as f64)
        });
        let unit = (b - a).cross(c - a).normalize();
        for &n in ns {
            assert!((n.norm() - 1.).abs() < 1e-10);
            smallest = smallest.min(unit.dot(n));
        }
    }
    smallest
}

enum Trial<'a> {
    Borrowed(vcad_kernel::joined_replay::Evaluation<'a>),
    Owned(vcad_kernel::joined_replay::Capture),
}

pub(super) fn measure(case: &Case, trials: &[Tools]) -> Value {
    let p = program(case);
    let mut result = json!({});
    for n in [24, 48] {
        let start = Instant::now();
        let handle = if case.owned {
            Some(owned::initial(case, n))
        } else {
            None
        };
        let plan = if handle.is_some() {
            None
        } else {
            Some(match p.capture(n) {
                Ok(q) => q,
                Err(err) => {
                    result[n.to_string()] = json!({"capture_error":format!("{err:?}")});
                    continue;
                }
            })
        };
        let capture = start.elapsed().as_secs_f64() * 1e6;
        let base = p.build(p.base).unwrap().to_mesh(n);
        let mut edits = Vec::new();
        for (i, &tools) in trials.iter().chain([&p.base]).enumerate() {
            let fresh = || {
                let t = Instant::now();
                let m = p.build(tools).unwrap().to_mesh(n);
                (m, t.elapsed().as_secs_f64() * 1e6)
            };
            let replay = || {
                let t = Instant::now();
                let trial = if let Some(handle) = &handle {
                    let mut x = handle.inputs();
                    x.operation.tools = tools;
                    handle.trial(x, true).map(|q| {
                        assert!(handle.same_mesh_layout(&q));
                        Trial::Owned(q)
                    })
                } else {
                    plan.as_ref()
                        .unwrap()
                        .evaluate(&p, n, tools)
                        .map(Trial::Borrowed)
                };
                (trial, t.elapsed().as_secs_f64() * 1e6)
            };
            let ((m, ordinary), (trial, us)) = if i % 2 == 0 {
                (fresh(), replay())
            } else {
                let a = replay();
                (fresh(), a)
            };
            let mut q = json!({"us":us,"fresh_us":ordinary,"fresh_changed":m.indices!=base.indices || m.face_ids!=base.face_ids});
            match trial {
                Err(err) => q["error"] = json!(format!("{err:?}")),
                Ok(ref trial) => {
                    let s = match trial {
                        Trial::Owned(q) => q.sample(),
                        Trial::Borrowed(q) => q.sample(),
                    };
                    let r = &s.mesh;
                    q["layout"] = json!(
                        r.indices == base.indices
                            && r.face_ids == base.face_ids
                            && r.face_kinds == base.face_kinds
                            && r.vertices.len() == base.vertices.len()
                    );
                    q["vertices"] = json!(r.vertices == m.vertices);
                    q["cos"] = json!(cosine(s));
                    // Count exact position incidence, separately from mesh_report.
                    let mut stats = display(r);
                    stats.as_object_mut().unwrap().remove("min_cos");
                    q["stats"] = stats;
                }
            }
            edits.push(q);
        }
        result[n.to_string()] = json!({"capture_us":capture,"edits":edits});
    }
    result
}

#[test]
fn retained_layout_and_atomic_refusal() {
    use vcad_kernel::joined_replay::Refusal;
    let base = [
        [1., 5.050508641897452, 4.968916871319313],
        [1., 6.949491358102548, 5.031083128680687],
    ];
    let make = || Program {
        stock: Solid::cube(12., 10., 8.),
        height: 8.,
        base,
        angles: [0.; 2],
        shift: [0.; 3],
    };
    let p = make();
    let mut edited = base;
    edited[0][0] += 5e-6;
    for n in [24, 48] {
        let plan = p.capture(n).unwrap();
        let m = p.build(base).unwrap().to_mesh(n);
        let fresh = p.build(edited).unwrap().to_mesh(n);
        assert_ne!(fresh.indices, m.indices);
        let trial = plan.replay(&p, n, edited).unwrap();
        assert_eq!(trial.mesh.indices, m.indices);
        assert_eq!(trial.mesh.vertices, fresh.vertices);
        assert!(cosine(&trial) > 0.);
        let mut other = make();
        for i in 0..4 {
            match i {
                1 => other.stock = Solid::cube(13., 10., 8.),
                2 => {
                    other = make();
                    other.base.swap(0, 1);
                }
                3 => {
                    other = make();
                    other.shift[1] += 1.;
                }
                _ => (),
            }
            assert!(matches!(
                plan.replay(&other, n, edited),
                Err(Refusal::Context)
            ));
        }
        assert!(matches!(
            plan.replay(&p, 72 - n, edited),
            Err(Refusal::Context)
        ));
        for second in [
            [1., 7., 5.],
            [1., 7.1, 5.],
            [0.4, 5.1, 5.],
            [1., f64::NAN, 5.],
        ] {
            assert!(matches!(
                plan.replay(&p, n, [[1., 5., 5.], second]),
                Err(Refusal::Opening)
            ));
        }
        assert!(matches!(
            plan.replay(&p, n, [base[1], base[0]]),
            Err(Refusal::Inverted(_))
        ));
        let again = plan.replay(&p, n, edited).unwrap();
        assert_eq!(again.mesh.vertices, trial.mesh.vertices);
        assert_eq!(again.normals, trial.normals);
    }
}
