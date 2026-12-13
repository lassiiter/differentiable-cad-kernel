//! Implicit derivatives for the wall-plane-cap intersections.
use vcad_kernel::vcad_kernel_booleans::ssi::axial_cone_section;
use vcad_kernel::vcad_kernel_geom::{ConeSurface, Plane};
use vcad_kernel::vcad_kernel_math::{Point3, Vec3};
use vcad_kernel_diff::{
    constraint_row, constraint_row_2, row_pullbacks, solve_vertex_velocity, SurfaceSeed,
};

fn main() {
    for (slope, z) in [(0.056_f64, 1100.), (0.35, 60.), (1.2, 25.)] {
        for d in [5., -5., 0.85 * slope * z] {
            let angle = slope.atan();
            let cone = ConeSurface::new(angle);
            let plane = Plane::new(Point3::new(0., d, 0.), Vec3::x(), Vec3::z());
            let cap = Plane::new(Point3::new(0., 0., z), Vec3::x(), Vec3::y());
            let curves = axial_cone_section(&plane, &cone, 0.9 * z, z).unwrap();
            assert_eq!(curves.len(), 2);
            for chain in curves {
                let p = *chain.iter().max_by(|a, b| a.z.total_cmp(&b.z)).unwrap();
                for (da, dy, dz) in [(1., 0., 0.), (0., 1., 0.), (0., 0., 1.), (0.01, 0.4, -0.7)] {
                    let a = [SurfaceSeed::ConeAngle { rate: da }];
                    let b = [SurfaceSeed::Translate {
                        velocity: Vec3::y() * dy,
                    }];
                    let c = [SurfaceSeed::Translate {
                        velocity: Vec3::z() * dz,
                    }];
                    let rows = [
                        constraint_row(&cone, &a, &p).unwrap(),
                        constraint_row(&plane, &b, &p).unwrap(),
                        constraint_row(&cap, &c, &p).unwrap(),
                    ];
                    let v = solve_vertex_velocity(&rows).unwrap();
                    let rows2 = [
                        constraint_row_2(&cone, &a, &[], &p, &v).unwrap(),
                        constraint_row_2(&plane, &b, &[], &p, &v).unwrap(),
                        constraint_row_2(&cap, &c, &[], &p, &v).unwrap(),
                    ];
                    let acc = solve_vertex_velocity(&rows2).unwrap();
                    let w = Vec3::new(0.3, -0.7, 0.6);
                    let dot: f64 = row_pullbacks(&rows)
                        .iter()
                        .zip(rows)
                        .map(|(m, r)| w.dot(*m) * r.rhs)
                        .sum();
                    println!(
                        "{angle} {d} {z} {da} {dy} {dz} {} {} {} {} {} {} {} {} {} {dot}",
                        p.x, p.y, p.z, v.x, v.y, v.z, acc.x, acc.y, acc.z
                    );
                }
            }
        }
    }
}
