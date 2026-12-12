//! Check node motions of imported solids under independently known affine edits.
use vcad_kernel::vcad_kernel_tessellate::{
    frozen::{capture_plan, evaluate_plan, mesh_volume},
    TessellationParams,
};
use vcad_kernel::{
    vcad_kernel_math::{Point3, Vec3},
    vcad_kernel_step::read_step_with_report,
    Solid,
};
use vcad_kernel_diff::{
    evaluate_with_pullback, evaluate_with_second_derivative, evaluate_with_sensitivity,
    volume_with_second_derivative, ParamSeeding, SecondOrderSeeding, SurfaceSeed,
};
use vcad_kernel_nurbs::{BSplineSurface, NurbsSurface};

fn main() {
    let mut args = std::env::args().skip(1);
    let path = args.next().unwrap();
    let read = read_step_with_report(std::path::Path::new(&path)).unwrap();
    let b = &read.solids[0];
    let base = Solid::from_brep(b.clone());
    let shift = Vec3::new(0.25, -0.36, 0.47);
    let scale = Vec3::new(0.04, -0.02, 0.03);
    for arg in args {
        let n: u32 = arg.parse().unwrap();
        let params = TessellationParams::from_segments(n);
        let plan = capture_plan(b, &params).unwrap();
        let count = plan.nodes.len();
        let weights: Vec<_> = (0..count)
            .map(|i| {
                let r = i as f64;
                Vec3::new((r * 0.31).cos(), (r * 1.1).sin(), (r * 5.3).sin())
            })
            .collect();
        let dot = |vel: &[Vec3]| weights.iter().zip(vel).map(|(w, v)| w.dot(*v)).sum::<f64>();
        let maxerr = |a: &[Vec3], c: &[Vec3]| {
            a.iter()
                .zip(c)
                .map(|(x, y)| (*x - *y).norm())
                .fold(0., f64::max)
        };
        let pull = evaluate_with_pullback(b, &plan, &weights).unwrap();
        for scaling in [false, true] {
            let motion = |p: Point3| {
                if scaling {
                    Vec3::new(scale.x * p.x, scale.y * p.y, scale.z * p.z)
                } else {
                    shift
                }
            };
            let mut seed = ParamSeeding::new();
            let mut supported = true;
            for (i, s) in b.geometry.surfaces.iter().enumerate() {
                if !scaling {
                    seed.seed(i, SurfaceSeed::Translate { velocity: shift });
                    continue;
                }
                let mut add = |index, p| {
                    seed.seed(
                        i,
                        SurfaceSeed::BSplineControlPoint {
                            index,
                            velocity: motion(p),
                        },
                    );
                };
                if let Some(n) = s.as_any().downcast_ref::<NurbsSurface>() {
                    for (k, p) in n.control_points.iter().enumerate() {
                        add(k, p.point);
                    }
                } else if let Some(n) = s.as_any().downcast_ref::<BSplineSurface>() {
                    for (k, &p) in n.control_points.iter().enumerate() {
                        add(k, p);
                    }
                } else {
                    supported = false;
                    break;
                }
            }
            if !supported {
                continue;
            }
            let want: Vec<_> = plan.base_positions.iter().copied().map(motion).collect();
            let first = evaluate_with_sensitivity(b, &plan, &seed).unwrap();
            let rev = pull.contract_checked(&seed).unwrap();
            let second =
                evaluate_with_second_derivative(b, &plan, &SecondOrderSeeding::linear(seed))
                    .unwrap();
            let (vol, dv, d2) = volume_with_second_derivative(&second);
            let v = mesh_volume(&plan.base_positions, &plan.triangles);
            let exact_dv = if scaling {
                v * (scale.x + scale.y + scale.z)
            } else {
                0.
            };
            let exact_d2 = if scaling {
                2. * v * (scale.x * scale.y + scale.y * scale.z + scale.z * scale.x)
            } else {
                0.
            };
            let max_acc = second
                .accelerations
                .iter()
                .map(|a| a.norm())
                .fold(0., f64::max);
            let missed = first
                .velocities
                .iter()
                .zip(&want)
                .filter(|(a, b)| (**a - **b).norm() > 1e-6)
                .count();
            println!("n={n} nodes={count} scaling={scaling} error={} missed={missed} reverse={rev} forward={} expected={} acceleration={max_acc} v={vol} dv={dv} d2={d2} exact_dv={exact_dv} exact_d2={exact_d2}",maxerr(&first.velocities,&want),dot(&first.velocities),dot(&want));
            for h in [0.00025, 0.000125] {
                let [l, r] = [-h, h].map(|step| {
                    let moved = if scaling {
                        base.scale(
                            1. + scale.x * step,
                            1. + scale.y * step,
                            1. + scale.z * step,
                        )
                    } else {
                        base.translate(shift.x * step, shift.y * step, shift.z * step)
                    };
                    let c = moved.as_brep().unwrap();
                    let frozen = evaluate_plan(c, &plan).unwrap();
                    let fresh = capture_plan(c, &params).unwrap();
                    let drift = if fresh.triangles == plan.triangles {
                        fresh
                            .base_positions
                            .iter()
                            .zip(&frozen.positions)
                            .map(|(a, b)| (*a - *b).norm())
                            .fold(0., f64::max)
                    } else {
                        -1.
                    };
                    (
                        frozen.positions,
                        mesh_volume(&fresh.base_positions, &fresh.triangles),
                        drift,
                    )
                });
                let fd: Vec<_> =
                    r.0.iter()
                        .zip(l.0)
                        .map(|(a, b)| (*a - b) / (2. * h))
                        .collect();
                println!(
                    "h={h} err_fd={} oracle={} dot_fd={} fresh_dv={} drift_l={} drift_r={}",
                    maxerr(&first.velocities, &fd),
                    maxerr(&fd, &want),
                    dot(&fd),
                    (r.1 - l.1) / (2. * h),
                    l.2,
                    r.2
                );
            }
        }
    }
}
