//! Directional position jets for (sweep, yaw) in radians.
//! This evaluator takes no reference geometry or objective data.
use std::io::{BufWriter, Write};
use vcad_kernel::vcad_kernel_geom::{CylinderSurface, Plane};
use vcad_kernel::vcad_kernel_math::{Point3, Vec3};
use vcad_kernel::vcad_kernel_sketch::SketchProfile;
use vcad_kernel::vcad_kernel_tessellate::{frozen::capture_plan, TessellationParams};
use vcad_kernel::Solid;
use vcad_kernel_diff::{evaluate_with_second_derivative, SecondOrderSeeding, SurfaceSeed};

fn main() {
    let args: Vec<_> = std::env::args().collect();
    let [sweep, yaw] = [1, 2].map(|i| args[i].parse::<f64>().unwrap());
    let n = args[3].parse().unwrap();
    let p = SketchProfile::rectangle(Point3::new(7., 0., 0.), Vec3::x(), Vec3::z(), 5., 14.);
    let body = Solid::revolve(p, Point3::origin(), Vec3::z(), sweep.to_degrees())
        .unwrap()
        .rotate(0., 0., yaw.to_degrees());
    if let Some(path) = args.get(4) {
        body.to_step(path).unwrap();
    }
    let b = body.as_brep().unwrap();
    let last = b.topology.partial_turn.as_ref().unwrap().meridians[1];
    let last = b.topology.faces[last].surface_index;
    let plan = capture_plan(b, &TessellationParams::from_segments(n)).unwrap();
    let mut out = BufWriter::new(std::io::stdout().lock());
    for n in [plan.nodes.len(), plan.triangles.len()] {
        out.write_all(&(n as u32).to_le_bytes()).unwrap();
    }
    for &id in plan.triangles.iter().flatten() {
        out.write_all(&id.to_le_bytes()).unwrap();
    }
    for (dspan, dyaw) in [(1., 0.), (0., 1.), (1., 1.)] {
        let mut s = SecondOrderSeeding::default();
        for (i, surface) in b.geometry.surfaces.iter().enumerate() {
            let any = surface.as_any();
            let d = if let Some(p) = any.downcast_ref::<Plane>() {
                p.origin
            } else {
                any.downcast_ref::<CylinderSurface>().unwrap().center
            }
            .coords();
            let w = Vec3::z() * (dyaw + if i == last { dspan } else { 0. });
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
            s.acceleration.seed(
                i,
                SurfaceSeed::Translate {
                    velocity: w.cross(w.cross(d)),
                },
            );
        }
        let m = evaluate_with_second_derivative(b, &plan, &s).unwrap();
        for i in 0..plan.nodes.len() {
            for q in [m.positions[i].coords(), m.velocities[i], m.accelerations[i]] {
                for x in [q.x, q.y, q.z] {
                    out.write_all(&x.to_le_bytes()).unwrap();
                }
            }
        }
    }
    out.flush().unwrap();
}
