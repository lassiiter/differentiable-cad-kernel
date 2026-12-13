//! Compare adaptive frozen meshes with the ordinary welded output.
use vcad_kernel::vcad_kernel_booleans::{boolean_op_reported, BooleanOp, BooleanResult};
use vcad_kernel::vcad_kernel_math::Transform;
use vcad_kernel::vcad_kernel_primitives::*;
use vcad_kernel::vcad_kernel_tessellate::{
    frozen::{capture_plan, evaluate_plan},
    tessellate_brep_with, TessellationParams,
};

fn bore(stock: BRepSolid, x: f64, y: f64) -> BRepSolid {
    let mut tool = make_cylinder(4., 36., 64);
    let tr = Transform::translation(x, y, -2.);
    for v in tool.topology.vertices.values_mut() {
        v.point = tr.apply_point(&v.point);
    }
    for p in &mut tool.geometry.surfaces {
        *p = p.transform(&tr);
    }
    let (BooleanResult::BRep(s), report) =
        boolean_op_reported(&stock, &tool, BooleanOp::Difference, 64).unwrap();
    assert!(report.reason.is_none());
    *s
}

// Measure midpoint sag on boundary circles and on every edge of
// curved faces. Exclude planar cap spokes and edges of the box.
fn sag(name: &str, a: [f64; 3], b: [f64; 3]) -> f64 {
    let [x, y, z] = std::array::from_fn(|i| (a[i] + b[i]) * 0.5);
    let rho = x.hypot(y);
    match name {
        "torus" => ((rho - 20.).hypot(z) - 5.).abs(),
        "sphere" => (rho.hypot(z) - 20.).abs(),
        "cone" | "reverse" | "point" | "cylinder" => {
            let radius = |t| match name {
                "cone" => 20. - 13. * t / 30.,
                "reverse" => 7. + 13. * t / 30.,
                "point" => 20. - 20. * t / 30.,
                _ => 20.,
            };
            if [a, b]
                .iter()
                .all(|p| (p[0].hypot(p[1]) - radius(p[2])).abs() < 1e-5)
            {
                (rho - radius(z)).abs()
            } else {
                0.
            }
        }
        _ => 0.,
    }
}

fn peak(name: &str, points: &[[f64; 3]], faces: &[[u32; 3]]) -> f64 {
    let mut out = 0.0_f64;
    for &[a, b, c] in faces {
        for (i, j) in [(a, b), (b, c), (c, a)] {
            out = out.max(sag(name, points[i as usize], points[j as usize]));
        }
    }
    out
}

fn max_angle(name: &str, points: &[[f64; 3]], faces: &[[u32; 3]]) -> f64 {
    use vcad_kernel::vcad_kernel_math::Vec3;
    let normal = |[x, y, z]: [f64; 3]| {
        let rho = x.hypot(y);
        match name {
            "sphere" => Some(Vec3::new(x, y, z).normalize()),
            "torus" => Some(Vec3::new(x * (rho - 20.) / rho, y * (rho - 20.) / rho, z).normalize()),
            "cylinder" | "cone" | "point" | "reverse" => {
                let (base, k) = match name {
                    "cone" => (20., -13. / 30.),
                    "point" => (20., -20. / 30.),
                    "reverse" => (7., 13. / 30.),
                    _ => (20., 0.),
                };
                if rho < 1e-8 || (rho - base - k * z).abs() > 1e-5 {
                    None
                } else {
                    Some(Vec3::new(x / rho, y / rho, -k).normalize())
                }
            }
            _ => None,
        }
    };
    let normals: Vec<_> = points.iter().copied().map(normal).collect();
    let mut max = 0.0_f64;
    for &[a, b, c] in faces {
        for (i, j) in [(a, b), (b, c), (c, a)] {
            if let (Some(u), Some(v)) = (normals[i as usize], normals[j as usize]) {
                max = max.max(u.cross(v).norm().atan2(u.dot(v)));
            }
        }
    }
    max
}

fn main() {
    for (name, solid) in [
        ("box", make_cube(48., 36., 30.)),
        ("prism", make_prism(7, 20., 30.)),
        ("cylinder", make_cylinder(20., 30., 64)),
        ("cone", make_cone(20., 7., 30., 64)),
        ("reverse", make_cone(7., 20., 30., 64)),
        ("point", make_cone(20., 0., 30., 64)),
        ("sphere", make_sphere(20., 64)),
        ("torus", make_torus(20., 5., 64)),
        ("plate", bore(make_cube(48., 36., 30.), 17., 16.)),
        ("tube", bore(make_cylinder(20., 30., 64), 0., 0.)),
        ("offset", bore(make_cylinder(20., 30., 64), 8., 2.)),
    ] {
        for (policy, chord, angle) in [
            ("fixed", None, None),
            ("chord", Some(0.01), None),
            ("angle", None, Some(0.05)),
            ("both", Some(0.002), Some(0.03)),
        ] {
            let p = if policy == "fixed" {
                TessellationParams::from_segments(128)
            } else {
                TessellationParams::from_tolerances(chord, angle)
            };
            let w = tessellate_brep_with(&solid, p);
            print!(
                "{name} {policy} {} {} {} ",
                w.vertices.len() / 3,
                w.boundary_edges().len(),
                w.non_manifold_edges().len()
            );
            match capture_plan(&solid, &p).and_then(|plan| evaluate_plan(&solid, &plan)) {
                Ok(m) => {
                    let v: Vec<_> = w
                        .vertices
                        .chunks_exact(3)
                        .map(|q| [q[0] as f64, q[1] as f64, q[2] as f64])
                        .collect();
                    let f: Vec<_> = w
                        .indices
                        .chunks_exact(3)
                        .map(|q| [q[0], q[1], q[2]])
                        .collect();
                    let u: Vec<_> = m.positions.iter().map(|q| [q.x, q.y, q.z]).collect();
                    print!(
                        "{} {} {} {} {}",
                        m.positions.len(),
                        m.open_edge_count(),
                        m.volume(),
                        peak(name, &v, &f),
                        peak(name, &u, &m.triangles)
                    );
                    if std::env::var_os("ANGLE_AUDIT").is_some() {
                        print!(
                            " {} {}",
                            max_angle(name, &v, &f),
                            max_angle(name, &u, &m.triangles)
                        );
                    }
                    println!();
                }
                Err(e) => println!("error {e:?}"),
            }
        }
    }
}
