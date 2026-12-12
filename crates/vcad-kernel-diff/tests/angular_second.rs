//! World-space rigid kinematics are an independent pointwise oracle.
//! A moving surface reference point needs both translation seeds.
use vcad_kernel::Solid;
use vcad_kernel_diff::{
    evaluate_with_second_derivative, volume_with_second_derivative, SeamMeshSecond,
    SecondOrderSeeding, SurfaceSeed,
};
use vcad_kernel_geom::{ConeSurface, CylinderSurface, Plane, SphereSurface, TorusSurface};
use vcad_kernel_math::{Point3, Vec3};
use vcad_kernel_sketch::SketchProfile;
use vcad_kernel_tessellate::{frozen::capture_plan, TessellationParams};

// Integrate x, x' and x'' via tetrahedral first moments. Each oriented
// tetrahedron uses the origin as fourth vertex, with changing volume.
fn centroid(m: &SeamMeshSecond, vol: [f64; 3]) -> [Vec3; 3] {
    let mut moments = [Vec3::zeros(); 3];
    for tri in &m.triangles {
        let [i, j, k] = tri.map(|i| i as usize);
        let [a, b, c] = [i, j, k].map(|i| m.positions[i].coords());
        let [u, v, w] = [i, j, k].map(|i| m.velocities[i]);
        let [p, q, r] = [i, j, k].map(|i| m.accelerations[i]);
        let n = b.cross(c);
        let dn = v.cross(c) + b.cross(w);
        let ddn = q.cross(c) + v.cross(w) * 2. + b.cross(r);
        let f = a.dot(n);
        let df = u.dot(n) + a.dot(dn);
        let ddf = p.dot(n) + 2. * u.dot(dn) + a.dot(ddn);
        let x = a + b + c;
        let dx = u + v + w;
        moments[0] += x * f;
        moments[1] += dx * f + x * df;
        moments[2] += (p + q + r) * f + dx * (2. * df) + x * ddf;
    }
    let center = moments[0] / (24. * vol[0]);
    let vel = (moments[1] / 24. - center * vol[1]) / vol[0];
    let acc = (moments[2] / 24. - vel * (2. * vol[1]) - center * vol[2]) / vol[0];
    [center, vel, acc]
}

fn check(name: &str, solid: Solid) {
    let solid = solid.translate(1.25, -3.5, 2.);
    let b = solid.as_brep().unwrap();
    let w = Vec3::new(0.6, -0.3, 0.4);
    let alpha = Vec3::new(-0.2, 0.35, 0.1);
    let speed = |r: Vec3| w.cross(r) + Vec3::new(0.2, 0.5, -0.6);
    let accel = |r: Vec3| alpha.cross(r) + w.cross(w.cross(r)) + Vec3::new(-0.25, 0.1, 0.4);
    let mut s = SecondOrderSeeding::default();
    for (i, surf) in b.geometry.surfaces.iter().enumerate() {
        let any = surf.as_any();
        let r = if let Some(p) = any.downcast_ref::<Plane>() {
            p.origin
        } else if let Some(p) = any.downcast_ref::<CylinderSurface>() {
            p.center
        } else if let Some(p) = any.downcast_ref::<SphereSurface>() {
            p.center
        } else if let Some(p) = any.downcast_ref::<TorusSurface>() {
            p.center
        } else {
            any.downcast_ref::<ConeSurface>().unwrap().apex
        }
        .coords();
        for (dst, omega, t) in [
            (&mut s.velocity, w, speed(r)),
            (&mut s.acceleration, alpha, accel(r)),
        ] {
            // The sum of the angular seeds must be squared as a whole.
            dst.seed(
                i,
                SurfaceSeed::Rotate {
                    angular_velocity: omega * 0.3,
                },
            )
            .seed(
                i,
                SurfaceSeed::Rotate {
                    angular_velocity: omega * 0.7,
                },
            )
            .seed(i, SurfaceSeed::Translate { velocity: t });
        }
    }
    let out = std::env::var_os("DCAD_ANGULAR_DIR");
    if let Some(dir) = &out {
        solid
            .to_step(
                std::path::Path::new(dir)
                    .join(format!("{name}.step"))
                    .to_str()
                    .unwrap(),
            )
            .unwrap();
    }
    let mut param = TessellationParams::from_segments(if out.is_some() { 256 } else { 32 });
    param.height_segments = 3;
    let plan = capture_plan(b, &param).unwrap();
    let m = evaluate_with_second_derivative(b, &plan, &s).unwrap();
    let mut peak = [0_f64; 2];
    for (i, x) in m.positions.iter().enumerate() {
        // Complete circular rims keep the original ray projected onto
        // the new normal plane, so axial spin is unobservable. The
        // samples along each generator use that same projected ray.
        let (v, a) = if matches!(name, "cylinder" | "cone") {
            let axis = Vec3::z();
            let du = w.cross(axis);
            let ddu = alpha.cross(axis) + w.cross(du);
            let center = Vec3::new(1.25, -3.5, x.z);
            let r = x.coords() - center;
            let k = r.dot(du);
            let normalization = if r.norm() > 1e-9 {
                r * (k * k / r.norm_squared())
            } else {
                Vec3::zeros()
            };
            (
                speed(center) - axis * k,
                accel(center) - axis * r.dot(ddu) - du * (2. * k) + normalization,
            )
        } else {
            (speed(x.coords()), accel(x.coords()))
        };
        let ev = (m.velocities[i] - v).norm();
        let ea = (m.accelerations[i] - a).norm();
        assert!(
            ev < 1e-9 && ea < 1e-9,
            "{name} {i} {:?} ev={ev} ea={ea}",
            plan.nodes[i]
        );
        peak[0] = peak[0].max(ev);
        peak[1] = peak[1].max(ea);
    }
    let (v, dv, d2v) = volume_with_second_derivative(&m);
    let vol = [v, dv, d2v];
    let c = centroid(&m, vol);
    let fields = c.map(|x| [x.x, x.y, x.z]);
    println!(
        "angular={name} nodes={} peak={peak:?} volume={vol:?} centroid={fields:?}",
        plan.nodes.len()
    );
    assert!(v > 0. && dv.abs() < 1e-8 && d2v.abs() < 1e-8);
    assert!((c[1] - speed(c[0])).norm() < 1e-9 && (c[2] - accel(c[0])).norm() < 1e-9);
}

#[test]
fn angular_primitives() {
    check("box", Solid::cube(11., 8., 6.));
    check("sphere", Solid::sphere(4., 48));
    check("cylinder", Solid::cylinder(5., 9., 48));
    check("cone", Solid::cone(5., 2., 9., 48));
    check("torus", Solid::torus(7., 2., 48));
}

#[test]
fn angular_fillet() {
    check("rounded", Solid::cube(11., 8., 6.).fillet(1.2).unwrap());
}

#[test]
fn angular_revolution() {
    let profile = SketchProfile::rectangle(Point3::new(7., 0., 0.), Vec3::x(), Vec3::z(), 5., 14.);
    check(
        "sector",
        Solid::revolve(profile, Point3::origin(), Vec3::z(), 137.).unwrap(),
    );
}

#[test]
fn angular_drill() {
    let body = Solid::cube(11., 8., 6.);
    let tool = Solid::cylinder(1.5, 9., 48).translate(4., 3., -1.);
    check("drilled", body.difference(&tool));
}

// Tilt just one cap. This probes the tangent of the Newton
// intersection at the branch anchor, which changes with the cap.
#[test]
fn angular_cap_replay() {
    use vcad_kernel_math::{Dir3, Transform};
    use vcad_kernel_tessellate::frozen::evaluate_plan;
    for (name, solid) in [
        ("cylinder", Solid::cylinder(5., 9., 48)),
        ("cone", Solid::cone(5., 2., 9., 48)),
    ] {
        let b = solid.as_brep().unwrap();
        let plan = capture_plan(b, &TessellationParams::from_segments(32)).unwrap();
        for all in [true, false] {
            let mut s = SecondOrderSeeding::default();
            let w = Vec3::new(0.25, 0.35, -0.5);
            let alpha = Vec3::new(0.6, -0.3, 0.1);
            let mut moved = Vec::new();
            for (i, surf) in b.geometry.surfaces.iter().enumerate() {
                let any = surf.as_any();
                let d = if let Some(p) = any.downcast_ref::<Plane>() {
                    if !all && p.origin.z < 8. {
                        continue;
                    }
                    p.origin
                } else if !all {
                    continue;
                } else if let Some(c) = any.downcast_ref::<CylinderSurface>() {
                    c.center
                } else {
                    any.downcast_ref::<ConeSurface>().unwrap().apex
                }
                .coords();
                moved.push(i);
                s.velocity
                    .seed(
                        i,
                        SurfaceSeed::Rotate {
                            angular_velocity: w,
                        },
                    )
                    .seed(
                        i,
                        SurfaceSeed::Translate {
                            velocity: w.cross(d),
                        },
                    );
                s.acceleration
                    .seed(
                        i,
                        SurfaceSeed::Rotate {
                            angular_velocity: alpha,
                        },
                    )
                    .seed(
                        i,
                        SurfaceSeed::Translate {
                            velocity: alpha.cross(d) + w.cross(w.cross(d)),
                        },
                    );
            }
            assert!(!moved.is_empty());
            let mesh = evaluate_with_second_derivative(b, &plan, &s).unwrap();
            for h in [0.00008, 0.00006] {
                let [minus, plus] = [-h, h].map(|t| {
                    let u = w * t + alpha * (0.5 * t * t);
                    let transform =
                        Transform::rotation_about_axis(&Dir3::new_normalize(u), u.norm());
                    let mut copy = b.clone();
                    for &i in &moved {
                        copy.geometry.surfaces[i] = b.geometry.surfaces[i].transform(&transform);
                    }
                    evaluate_plan(&copy, &plan).unwrap().positions
                });
                let mut peak = [0_f64; 2];
                for (i, x) in mesh.positions.iter().enumerate() {
                    let v = (plus[i] - minus[i]) / (2. * h);
                    let a = ((plus[i] - *x) + (minus[i] - *x)) / (h * h);
                    let ev = (v - mesh.velocities[i]).norm();
                    let ea = (a - mesh.accelerations[i]).norm();
                    assert!(ev.is_finite() && ea.is_finite());
                    peak[0] = peak[0].max(ev);
                    peak[1] = peak[1].max(ea);
                }
                println!("replay={name} all={all} h={h} peak={peak:?}");
                assert!(peak[0] < 1e-7 && peak[1] < 1e-5);
            }
        }
    }
}

// Nonconstant sector angle plus tilt. An arbitrary angular rate about
// a cut plane's own normal cannot change the material interpolation.
#[test]
fn changing_sweep_with_tilt() {
    let build = |t: f64| {
        let profile =
            SketchProfile::rectangle(Point3::new(7., 0., 0.), Vec3::x(), Vec3::z(), 5., 14.);
        let span = 137. + (0.45 * t - 0.16 * t * t).to_degrees();
        Solid::revolve(profile, Point3::origin(), Vec3::z(), span)
            .unwrap()
            .rotate((0.3 * t).to_degrees(), 0., 0.)
    };
    let stock = build(0.);
    let b = stock.as_brep().unwrap();
    let last = b.topology.partial_turn.as_ref().unwrap().meridians[1];
    let last = b.topology.faces[last].surface_index;
    let params = TessellationParams::from_segments(256);
    let plan = capture_plan(b, &params).unwrap();
    let tilt = Vec3::x() * 0.3;
    let sweep = Vec3::z() * 0.45;
    for gauge in [0., 0.8] {
        let mut s = SecondOrderSeeding::default();
        for (i, surf) in b.geometry.surfaces.iter().enumerate() {
            let any = surf.as_any();
            let d = if let Some(p) = any.downcast_ref::<Plane>() {
                p.origin
            } else {
                any.downcast_ref::<CylinderSurface>().unwrap().center
            }
            .coords();
            let (w, alpha, extra) = if i == last {
                let plane = any.downcast_ref::<Plane>().unwrap();
                (
                    tilt + sweep,
                    tilt.cross(sweep) - Vec3::z() * 0.32,
                    *plane.normal_dir.as_ref() * gauge,
                )
            } else {
                (tilt, Vec3::zeros(), Vec3::zeros())
            };
            s.velocity
                .seed(
                    i,
                    SurfaceSeed::Translate {
                        velocity: w.cross(d),
                    },
                )
                .seed(
                    i,
                    SurfaceSeed::Rotate {
                        angular_velocity: w + extra,
                    },
                );
            s.acceleration
                .seed(
                    i,
                    SurfaceSeed::Translate {
                        velocity: alpha.cross(d) + w.cross(w.cross(d)),
                    },
                )
                .seed(
                    i,
                    SurfaceSeed::Rotate {
                        angular_velocity: alpha + w.cross(extra),
                    },
                );
        }
        let m = evaluate_with_second_derivative(b, &plan, &s).unwrap();
        let (v, dv, ddv) = volume_with_second_derivative(&m);
        for h in [0.0005, 0.00025] {
            let [minus, plus] = [-h, h].map(|t| {
                let fresh = build(t);
                let p = capture_plan(fresh.as_brep().unwrap(), &params).unwrap();
                assert_eq!(p.nodes.len(), plan.nodes.len());
                p.base_positions
            });
            let mut peak = [0_f64; 2];
            for (i, x) in m.positions.iter().enumerate() {
                let ev = ((plus[i] - minus[i]) / (2. * h) - m.velocities[i]).norm();
                let ea = (((plus[i] - *x) + (minus[i] - *x)) / (h * h) - m.accelerations[i]).norm();
                assert!(ev.is_finite() && ea.is_finite());
                peak[0] = peak[0].max(ev);
                peak[1] = peak[1].max(ea);
            }
            println!(
                "sweep={gauge} h={h} peak={peak:?} volume={:?}",
                [v, dv, ddv]
            );
            assert!(peak[0] < 1e-6 && peak[1] < 1e-6);
            let scale = 14. * (144. - 49.) * 0.5;
            assert!((dv / scale - 0.45).abs() < 1e-4 && (ddv / scale + 0.32).abs() < 1e-4);
        }
    }
}
