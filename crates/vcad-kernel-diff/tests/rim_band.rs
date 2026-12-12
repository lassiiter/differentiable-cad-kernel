//! Derivatives of a selected rim across transverse torus intersections.
use std::f64::consts::TAU;
use vcad_kernel::{collect_fillet_target_edges, Solid};
use vcad_kernel_diff::{
    evaluate_corner_normals, evaluate_corner_normals_with_sensitivity,
    evaluate_with_normals_pullback, evaluate_with_pullback, evaluate_with_second_derivative,
    evaluate_with_sensitivity, prepare_synthesis, synthesize_from_builds, SecondOrderSeeding,
    SurfaceSeed,
};
use vcad_kernel_fillet::fillet_edges_detailed;
use vcad_kernel_geom::{CylinderSurface, TorusSurface};
use vcad_kernel_math::{Point2, Point3, Vec3};
use vcad_kernel_primitives::BRepSolid;
use vcad_kernel_sketch::{SketchProfile, SketchSegment};
use vcad_kernel_tessellate::{
    frozen::{capture_plan, NodeRecipe},
    TessellationParams,
};

const X: [f64; 4] = [14., 2.3, 13.1, 0.];
fn build([h, r, offset, angle]: [f64; 4]) -> BRepSolid {
    let p = |i: f64, s: f64| {
        let u = i * TAU / 5.;
        Point2::new(s * u.cos(), s * u.sin())
    };
    let profile = SketchProfile::new(
        Point3::origin(),
        Vec3::x(),
        Vec3::y(),
        (0..5)
            .map(|i| SketchSegment::Arc {
                start: p(i as f64, 20.),
                end: p(((i + 1) % 5) as f64, 20.),
                center: p(i as f64 + 0.5, if i == 0 { offset } else { 12. }),
                ccw: true,
            })
            .collect(),
    )
    .unwrap();
    let body = Solid::extrude(profile, Vec3::z() * h)
        .unwrap()
        .rotate(angle, 0., 0.);
    let b = body.as_brep().unwrap();
    let edges = collect_fillet_target_edges(b);
    let (out, status) = fillet_edges_detailed(b, &edges, r);
    assert!(status.iter().all(|e| e.is_success()));
    assert_eq!(out.topology.faces.len(), 17);
    out
}

// Independent, analytic seeds. Only the first center moves, along
// its chord bisector. Its radius is the distance to a fixed endpoint.
fn seeds(b: &BRepSolid, k: usize) -> SecondOrderSeeding {
    let mut s = SecondOrderSeeding::default();
    let phi = TAU / 10.;
    let dir = Vec3::new(phi.cos(), phi.sin(), 0.);
    let q = X[2] - 20. * phi.cos();
    let side = 20. * phi.sin();
    let radius = q.hypot(side);
    for (i, surface) in b.geometry.surfaces.iter().enumerate() {
        if let Some(t) = surface.as_any().downcast_ref::<TorusSurface>() {
            match k {
                0 if t.axis.as_ref().z > 0. => {
                    s.velocity.seed(
                        i,
                        SurfaceSeed::Translate {
                            velocity: Vec3::z(),
                        },
                    );
                }
                1 => {
                    s.velocity.seed(
                        i,
                        SurfaceSeed::Translate {
                            velocity: -*t.axis.as_ref(),
                        },
                    );
                    s.velocity
                        .seed(i, SurfaceSeed::TorusMajorRadius { rate: -1. });
                    s.velocity
                        .seed(i, SurfaceSeed::TorusMinorRadius { rate: 1. });
                }
                2 if t.center.coords().dot(dir) > 13. => {
                    s.velocity.seed(i, SurfaceSeed::Translate { velocity: dir });
                    s.velocity
                        .seed(i, SurfaceSeed::TorusMajorRadius { rate: q / radius });
                    s.acceleration.seed(
                        i,
                        SurfaceSeed::TorusMajorRadius {
                            rate: side * side / radius.powi(3),
                        },
                    );
                }
                _ => {}
            }
        }
        if let Some(c) = surface.as_any().downcast_ref::<CylinderSurface>() {
            if k == 2 && c.center.coords().dot(dir) > 13. {
                s.velocity.seed(i, SurfaceSeed::Translate { velocity: dir });
                s.velocity
                    .seed(i, SurfaceSeed::CylinderRadius { rate: q / radius });
                s.acceleration.seed(
                    i,
                    SurfaceSeed::CylinderRadius {
                        rate: side * side / radius.powi(3),
                    },
                );
            }
        }
    }
    s
}

#[test]
fn trimmed_tori_follow_both_moving_junctions() {
    let b = build(X);
    let mut params = TessellationParams::from_segments(24);
    params.height_segments = 3;
    let plan = capture_plan(&b, &params).unwrap();
    assert!(plan
        .nodes
        .iter()
        .any(|n| matches!(n,NodeRecipe::TangentBand(t) if t.branches[0]!=0)));
    let prepared = prepare_synthesis(&b).unwrap();
    let w = |n: usize| {
        (0..n)
            .map(|k| {
                let t = k as f64;
                Vec3::new(t.sin(), (t * 2.3).cos(), (t * 0.3).sin()) / (n as f64).sqrt()
            })
            .collect::<Vec<_>>()
    };
    let wx = w(plan.nodes.len());
    let wn = w(plan.corners.len());
    let rev = evaluate_with_pullback(&b, &plan, &wx).unwrap();
    let zero = vec![Vec3::zeros(); wx.len()];
    let nrev = evaluate_with_normals_pullback(&b, &plan, &zero, &wn).unwrap();
    for step in [2e-4, 1e-4] {
        for k in 0..4 {
            let [minus, plus] = [-step, step].map(|d| {
                let mut x = X;
                x[k] += d;
                build(x)
            });
            let sample = |body: &BRepSolid| {
                let fresh = capture_plan(body, &params).unwrap();
                let ns = evaluate_corner_normals(body, &fresh).unwrap();
                let map: std::collections::HashMap<_, _> =
                    fresh.corners.iter().copied().zip(ns).collect();
                assert_eq!(fresh.base_positions.len(), wx.len());
                let normals: Vec<_> = plan.corners.iter().map(|c| map[c]).collect();
                (fresh.base_positions, normals)
            };
            let (a, na) = sample(&minus);
            let (c, nc) = sample(&plus);
            let synth = synthesize_from_builds(&prepared, &plus, &minus, step).unwrap();
            let analytic = seeds(&b, k);
            let v = if k == 3 { &synth } else { &analytic.velocity };
            let f = evaluate_with_sensitivity(&b, &plan, v).unwrap();
            let (_, dn) = evaluate_corner_normals_with_sensitivity(&b, &plan, &f, v).unwrap();
            let second =
                (k != 3).then(|| evaluate_with_second_derivative(&b, &plan, &analytic).unwrap());
            let mut peak = [0_f64; 3];
            let mut px = 0.;
            let mut pn = 0.;
            for i in 0..wx.len() {
                let fd = (c[i] - a[i]) / (2. * step);
                let err = fd - f.velocities[i];
                peak[0] = peak[0].max(err.norm());
                px += wx[i].dot(fd);
                if let Some(acc) = &second {
                    let x = plan.base_positions[i];
                    let fd2 = ((c[i] - x) + (a[i] - x)) / (step * step);
                    peak[2] = peak[2].max((fd2 - acc.accelerations[i]).norm());
                }
            }
            for i in 0..wn.len() {
                let fd = (nc[i] - na[i]) / (2. * step);
                peak[1] = peak[1].max((fd - dn[i]).norm());
                pn += wn[i].dot(fd);
            }
            let mut reverse = [0_f64; 2];
            for s in [v, &synth] {
                reverse[0] = reverse[0].max((px - rev.contract_checked(s).unwrap()).abs());
                reverse[1] = reverse[1].max((pn - nrev.contract_checked(s).unwrap()).abs());
            }
            println!(
                "parameter={k} step={step} nodes={} normals={} peak={peak:?} reverse={reverse:?}",
                wx.len(),
                wn.len()
            );
            assert!(peak[0] < 1e-7 && peak[1] < 1e-7 && peak[2] < 1e-5);
            assert!(reverse.iter().all(|e| *e < 1e-7));
        }
    }
}
