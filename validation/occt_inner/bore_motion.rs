//! Fresh normal and coupled-parameter checks on a moving roof grid.
#[allow(dead_code)]
mod roof_bore;
use roof_bore::{build, seed};
use vcad_kernel::vcad_kernel_math::Vec3;
use vcad_kernel::vcad_kernel_tessellate::{frozen::capture_plan, TessellationParams};
use vcad_kernel_diff::{
    evaluate_corner_normals, evaluate_corner_normals_with_sensitivity,
    evaluate_with_normals_pullback, evaluate_with_second_derivative, evaluate_with_sensitivity,
    ParamSeeding, SecondOrderSeeding,
};

fn main() {
    let mut args = std::env::args().skip(1);
    let n: u32 = args.next().unwrap().parse().unwrap();
    let a: f64 = args.next().unwrap().parse().unwrap();
    let p: [f64; 4] = std::array::from_fn(|_| args.next().unwrap().parse().unwrap());
    let b = build(p, a);
    let params = TessellationParams::from_segments(n);
    let plan = capture_plan(&b, &params).unwrap();
    let rays = plan.ring_rays().map(Result::unwrap).count();
    println!(
        "rays={rays} vertices={} corners={}",
        plan.nodes.len(),
        plan.corners.len()
    );
    assert_eq!(rays, 4 * n as usize);
    if args.next().is_some() {
        return;
    }
    let weights: Vec<_> = (0..plan.corners.len())
        .map(|i| {
            let t = i as f64;
            Vec3::new(t.sin(), (0.33 * t).cos(), (1.27 * t).sin())
        })
        .collect();
    let dot = |v: &[Vec3]| weights.iter().zip(v).map(|(w, x)| w.dot(*x)).sum::<f64>();
    let rev =
        evaluate_with_normals_pullback(&b, &plan, &vec![Vec3::zeros(); plan.nodes.len()], &weights)
            .unwrap();
    let combine = |mask: usize| {
        let mut s = ParamSeeding::new();
        for k in 0..4 {
            if mask & (1 << k) != 0 {
                for i in [1, 6] {
                    for &q in seed(a, k).get(i) {
                        s.seed(i, q);
                    }
                }
            }
        }
        s
    };
    for mask in [1, 2, 4, 8, 15] {
        let acc = if mask == 15 { 9 } else { 0 };
        let v = combine(mask);
        let m = evaluate_with_sensitivity(&b, &plan, &v).unwrap();
        let (_, dn) = evaluate_corner_normals_with_sensitivity(&b, &plan, &m, &v).unwrap();
        let reverse = rev.contract_checked(&v).unwrap();
        let forward = dot(&dn);
        let jet = SecondOrderSeeding {
            velocity: v,
            acceleration: combine(acc),
        };
        let d2 = evaluate_with_second_derivative(&b, &plan, &jet).unwrap();
        for h in [0.0005, 0.00025] {
            let [lo, hi] = [-h, h].map(|dt| {
                let q = std::array::from_fn(|k| {
                    p[k] + if mask & (1 << k) != 0 { dt } else { 0. }
                        + if acc & (1 << k) != 0 {
                            0.5 * dt * dt
                        } else {
                            0.
                        }
                });
                let b = build(q, a);
                let fresh = capture_plan(&b, &params).unwrap();
                assert_eq!(fresh.corners, plan.corners);
                assert_eq!(fresh.triangles, plan.triangles);
                (
                    evaluate_corner_normals(&b, &fresh).unwrap(),
                    fresh.base_positions,
                )
            });
            let fd: Vec<_> =
                hi.0.iter()
                    .zip(&lo.0)
                    .map(|(u, v)| (*u - *v) / (2. * h))
                    .collect();
            let error = fd
                .iter()
                .zip(&dn)
                .map(|(a, b)| (*a - *b).norm())
                .fold(0., f64::max);
            let second = (0..plan.nodes.len())
                .map(|i| {
                    let x = plan.base_positions[i];
                    (((hi.1[i] - x) + (lo.1[i] - x)) / (h * h) - d2.accelerations[i]).norm()
                })
                .fold(0., f64::max);
            println!("mask={mask} acc={acc} h={h} reverse={reverse} forward={forward} fd={} normal={error} second={second}",dot(&fd));
        }
    }
}
