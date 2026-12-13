//! Test the independently assembled conical tab before exchange.
#[allow(dead_code)]
mod cone_wall;
use vcad_kernel::vcad_kernel_math::Vec3;
use vcad_kernel::vcad_kernel_tessellate::{
    frozen::{capture_plan, evaluate_plan},
    TessellationParams,
};
use vcad_kernel_diff::{
    evaluate_with_sensitivity, volume_with_derivative, ParamSeeding, SurfaceSeed,
};

fn main() {
    for (a, b) in [(12., 26.), (26., 12.), (18., 20.)] {
        for w in [2., 4.] {
            for n in [2, 8, 32] {
                for flip in [false, true] {
                    let part = cone_wall::solid(a, b, w, n, flip);
                    for count in [96, 384] {
                        print!("{a} {b} {w} {n} {flip} {count} ");
                        let mut params = TessellationParams::from_segments(count);
                        params.height_segments = 2;
                        let plan = match capture_plan(&part, &params) {
                            Ok(p) => p,
                            Err(e) => {
                                println!("capture {e:?}");
                                continue;
                            }
                        };
                        let mesh = match evaluate_plan(&part, &plan) {
                            Ok(m) => m,
                            Err(e) => {
                                println!("evaluate {e:?}");
                                continue;
                            }
                        };
                        print!(
                            "mesh {} {} {} {} ",
                            mesh.positions.len(),
                            mesh.triangles.len(),
                            mesh.open_edge_count(),
                            mesh.volume()
                        );
                        let mut seed = ParamSeeding::new();
                        for (idx, sign) in [(2, -1.), (3, 1.)] {
                            seed.seed(
                                idx,
                                SurfaceSeed::Translate {
                                    velocity: Vec3::y() * sign,
                                },
                            );
                        }
                        let seam = match evaluate_with_sensitivity(&part, &plan, &seed) {
                            Ok(m) => m,
                            Err(e) => {
                                println!("diff {e:?}");
                                continue;
                            }
                        };
                        print!("{} ", volume_with_derivative(&seam).1);
                        for h in [1e-4, 5e-5] {
                            for ww in [w + h, w - h] {
                                let p = cone_wall::solid(a, b, ww, n, flip);
                                let frozen = evaluate_plan(&p, &plan);
                                let fresh =
                                    capture_plan(&p, &params).and_then(|q| evaluate_plan(&p, &q));
                                if let Ok(q) = &fresh {
                                    print!("{} {} {} ", q.positions.len(), q.triangles.len(),
                                           q.triangles == mesh.triangles);
                                } else {
                                    print!("0 0 false ");
                                }
                                for value in [fresh, frozen] {
                                    match value {
                                        Ok(m) => print!("{} ", m.volume()),
                                        Err(_) => print!("fail "),
                                    }
                                }
                            }
                        }
                        println!();
                    }
                }
            }
        }
    }
}
