//! Compare the sampled branch and the bounded section with OCCT independently.
use vcad_kernel::vcad_kernel_booleans::ssi::{intersect_surfaces, IntersectionCurve as Curve};
use vcad_kernel::vcad_kernel_geom::{ConeSurface, Plane};
use vcad_kernel::vcad_kernel_math::{Dir3, Point3, Vec3};

fn main() {
    for (a, b, h) in [
        (52.774246708206164, 65.75318841946269, 229.51839342704983),
        (12., 26., 40.),
        (26., 12., 40.),
    ] {
        for t in [0., 1e8, 1e10] {
            for yaw in [0_f64, 37., 90., 180.] {
                let mut cone = ConeSurface::from_frustum(Point3::new(t, -t, t), a, b, h).unwrap();
                let (s, c) = yaw.to_radians().sin_cos();
                cone.ref_dir = Dir3::new_normalize(Vec3::new(c, s, 0.));
                for (index, offset) in [0., 0.01, 5., -5., 0.5 * (a + b), 1.1 * a.max(b)]
                    .into_iter()
                    .enumerate()
                {
                    let plane = Plane::new(Point3::new(t, -t + offset, t), Vec3::x(), Vec3::z());
                    let lo = (cone.apex.z - t).abs().min((cone.apex.z - t - h).abs());
                    let hi = (cone.apex.z - t).abs().max((cone.apex.z - t - h).abs());
                    let out = |p: &Point3| print!(" {} {} {}", p.x - t, p.y + t, p.z - t);
                    for reversed in [false, true] {
                        let result = if reversed {
                            intersect_surfaces(&cone, &plane)
                        } else {
                            intersect_surfaces(&plane, &cone)
                        }
                        .unwrap();
                        print!("{a} {b} {h} {t} {yaw} {index} {offset} {reversed}");
                        match result {
                            Curve::Sampled(pts) => {
                                print!(" sampled {}", pts.len());
                                for p in &pts {
                                    out(p);
                                }
                            }
                            Curve::TwoLines(_, _) => print!(" rulings 0"),
                            _ => print!(" other 0"),
                        }
                        #[cfg(bounded)]
                        if let Some(curves) =
                            vcad_kernel::vcad_kernel_booleans::ssi::axial_cone_section(
                                &plane, &cone, lo, hi,
                            )
                        {
                            for points in curves {
                                print!(" {}", points.len());
                                for p in &points {
                                    out(p);
                                }
                            }
                        }
                        #[cfg(not(bounded))]
                        let _ = (lo, hi);
                        println!();
                    }
                }
            }
        }
    }
}
