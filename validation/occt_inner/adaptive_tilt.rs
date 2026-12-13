//! Additional solids with rotated axes, varied aspect ratios and shifted origins.
use vcad_kernel::vcad_kernel_math::{Point3, Transform};
use vcad_kernel::vcad_kernel_primitives::*;
use vcad_kernel::vcad_kernel_tessellate::{
    frozen::{capture_plan, evaluate_plan},
    tessellate_brep_with, TessellationParams,
};
fn main() {
    for (r, b, h, tilt) in [
        (8.7, 1.2, 12., 0.2),
        (36.3, 16.1, 29., 1.21),
        (14.9, 13.5, 64., -0.75),
        (51.2, 6.5, 8., 2.5),
    ] {
        for (name, mut s) in [
            ("cone", make_cone(r, b, h, 64)),
            ("reverse", make_cone(b, r, h, 64)),
            ("cylinder", make_cylinder(r, h, 64)),
            ("sphere", make_sphere(r, 64)),
            ("torus", make_torus(r, b, 64)),
        ] {
            let transforms = [
                Transform::rotation_y(tilt),
                Transform::rotation_x(0.37),
                Transform::translation(13., -21., 8.),
            ];
            for tr in &transforms {
                for v in s.topology.vertices.values_mut() {
                    v.point = tr.apply_point(&v.point);
                }
                for f in &mut s.geometry.surfaces {
                    *f = f.transform(tr);
                }
            }
            let inv = transforms
                .iter()
                .rev()
                .map(|t| t.inverse().unwrap())
                .collect::<Vec<_>>();
            let local = |p: Point3| inv.iter().fold(p, |x, t| t.apply_point(&x));
            let midpoint = |u: Point3, v: Point3| {
                let p = u + (v - u) * 0.5;
                let rho = p.x.hypot(p.y);
                match name {
                    "sphere" => (rho.hypot(p.z) - r).abs(),
                    "torus" => ((rho - r).hypot(p.z) - b).abs(),
                    _ => {
                        let radius = |z: f64| match name {
                            "cone" => r + (b - r) * z / h,
                            "reverse" => b + (r - b) * z / h,
                            _ => r,
                        };
                        if [u, v]
                            .iter()
                            .all(|q| (q.x.hypot(q.y) - radius(q.z)).abs() < 1e-4)
                        {
                            (rho - radius(p.z)).abs()
                        } else {
                            0.
                        }
                    }
                }
            };
            let sag = |v: &[Point3], f: &[[u32; 3]]| {
                let mut worst = 0.0_f64;
                for &[a, b, c] in f {
                    for (i, j) in [(a, b), (b, c), (c, a)] {
                        worst = worst.max(midpoint(v[i as usize], v[j as usize]));
                    }
                }
                worst
            };
            for chord in [0.012, 0.005] {
                let params = TessellationParams::from_tolerances(Some(chord), Some(0.08));
                let w = tessellate_brep_with(&s, params);
                let v: Vec<_> = w
                    .vertices
                    .chunks_exact(3)
                    .map(|q| local(Point3::new(q[0] as f64, q[1] as f64, q[2] as f64)))
                    .collect();
                let f: Vec<_> = w
                    .indices
                    .chunks_exact(3)
                    .map(|q| [q[0], q[1], q[2]])
                    .collect();
                let p = capture_plan(&s, &params).unwrap();
                let m = evaluate_plan(&s, &p).unwrap();
                let u: Vec<_> = m.positions.iter().copied().map(local).collect();
                // Keep the original radial residual as a diagnostic.
                // Also export the two steep cases to measure distance
                // directly to the corresponding OCCT circle or face.
                if r == 51.2 && chord == 0.005 && matches!(name, "cone" | "reverse") {
                    if let Some(dir) = std::env::var_os("TILT_DUMP") {
                        use std::io::Write;
                        for (label, points, faces) in
                            [("welded", &v, &f), ("frozen", &u, &m.triangles)]
                        {
                            let path =
                                std::path::PathBuf::from(&dir).join(format!("{name}_{label}.txt"));
                            let mut file =
                                std::io::BufWriter::new(std::fs::File::create(path).unwrap());
                            for &[a, b, c] in faces {
                                for (i, j) in [(a, b), (b, c), (c, a)] {
                                    if i < j {
                                        let (x, y) = (points[i as usize], points[j as usize]);
                                        writeln!(
                                            file,
                                            "{} {} {} {} {} {}",
                                            x.x, x.y, x.z, y.x, y.y, y.z
                                        )
                                        .unwrap();
                                    }
                                }
                            }
                        }
                    }
                }
                println!(
                    "{name} {r} {b} {h} {tilt} {chord} {} {} {} {} {} {} {} {}",
                    v.len(),
                    w.boundary_edges().len(),
                    w.non_manifold_edges().len(),
                    sag(&v, &f),
                    u.len(),
                    m.open_edge_count(),
                    sag(&u, &m.triangles),
                    m.volume()
                );
            }
        }
    }
}
