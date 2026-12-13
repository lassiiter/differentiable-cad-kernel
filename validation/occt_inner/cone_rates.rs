//! Pointwise velocity diagnostics on unchanged connectivity and replay.
#[allow(dead_code)]
mod cone_wall;
use vcad_kernel::vcad_kernel_math::Vec3;
use vcad_kernel::vcad_kernel_tessellate::{
    frozen::{capture_plan, evaluate_plan},
    TessellationParams,
};
use vcad_kernel_diff::{evaluate_with_sensitivity, ParamSeeding, SurfaceSeed};

fn main() {
    for n in [2, 8] {
        let build = |w| cone_wall::solid(12., 26., w, n, false);
        let part = build(4.);
        let mut params = TessellationParams::from_segments(96);
        params.height_segments = 2;
        let plan = capture_plan(&part, &params).unwrap();
        let mut seed = ParamSeeding::new();
        for (idx, sign) in [(2, -1.), (3, 1.)] {
            seed.seed(
                idx,
                SurfaceSeed::Translate {
                    velocity: Vec3::y() * sign,
                },
            );
        }
        let seam = evaluate_with_sensitivity(&part, &plan, &seed).unwrap();
        for h in [1e-4, 5e-5] {
            for fresh in [false, true] {
                if n == 2 && fresh {
                    continue;
                }
                let at = |step| {
                    let p = build(4. + step);
                    let q = if fresh {
                        capture_plan(&p, &params).unwrap()
                    } else {
                        plan.clone()
                    };
                    assert_eq!(plan.triangles, q.triangles);
                    evaluate_plan(&p, &q).unwrap().positions
                };
                let (plus, minus) = (at(h), at(-h));
                for (i, p) in plan.base_positions.iter().enumerate() {
                    let fd = (plus[i] - minus[i]) / (2. * h);
                    let ad = seam.velocities[i];
                    let err = (fd - ad).norm();
                    println!(
                        "{n} {h} {fresh} {i} {err} {} {} {} {} {} {} {} {} {} {:?}",
                        p.x, p.y, p.z, ad.x, ad.y, ad.z, fd.x, fd.y, fd.z, plan.nodes[i]
                    );
                }
            }
        }
    }
}
