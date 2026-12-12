//! Position adjoints for volume and surface area. This executable has
//! no access to the optimizer's target observations or withheld parameters.
#[allow(dead_code)]
mod rim;
use vcad_kernel::vcad_kernel_geom::TorusSurface;
use vcad_kernel::vcad_kernel_math::Vec3;
use vcad_kernel::vcad_kernel_tessellate::{frozen::capture_plan, TessellationParams};
use vcad_kernel_diff::{evaluate_with_pullback, ParamSeeding, SurfaceSeed};

fn main() {
    let args: Vec<_> = std::env::args().collect();
    let h = args[1].parse::<f64>().unwrap();
    let r = args[2].parse::<f64>().unwrap();
    let n = args[3].parse::<u32>().unwrap();
    let body = rim::build([h, r, 0.]);
    if args.len() > 4 {
        body.to_step(&args[4]).unwrap();
    }
    let b = body.as_brep().unwrap();
    let mut param = TessellationParams::from_segments(n);
    param.height_segments = 2;
    let plan = capture_plan(b, &param).unwrap();
    let mut height = ParamSeeding::new();
    let mut radius = ParamSeeding::new();
    for (i, s) in b.geometry.surfaces.iter().enumerate() {
        if let Some(t) = s.as_any().downcast_ref::<TorusSurface>() {
            if t.axis.as_ref().z > 0. {
                height.seed(
                    i,
                    SurfaceSeed::Translate {
                        velocity: Vec3::z(),
                    },
                );
            }
            radius.seed(
                i,
                SurfaceSeed::Translate {
                    velocity: -*t.axis.as_ref(),
                },
            );
            radius.seed(i, SurfaceSeed::TorusMajorRadius { rate: -1. });
            radius.seed(i, SurfaceSeed::TorusMinorRadius { rate: 1. });
        }
    }
    let mut vol = 0.;
    let mut area = 0.;
    let mut dv = vec![Vec3::zeros(); plan.nodes.len()];
    let mut da = dv.clone();
    for tri in &plan.triangles {
        let [i, j, k] = tri.map(|x| x as usize);
        let [a, b, c] = [i, j, k].map(|id| plan.base_positions[id].coords());
        let normal = (b - a).cross(c - a);
        vol += a.dot(normal) / 6.;
        area += normal.norm() * 0.5;
        let unit = normal.normalize();
        for (id, u, v) in [(i, b, c), (j, c, a), (k, a, b)] {
            dv[id] += u.cross(v) / 6.;
            da[id] += (u - v).cross(unit) * 0.5;
        }
    }
    for (y, forces) in [(vol, dv), (area, da)] {
        let g = evaluate_with_pullback(b, &plan, &forces).unwrap();
        println!(
            "{} {} {}",
            y,
            g.contract_checked(&height).unwrap(),
            g.contract_checked(&radius).unwrap()
        );
    }
}
