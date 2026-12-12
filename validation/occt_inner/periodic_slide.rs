//! Move a closed spline extrusion inside larger, fixed planar supports.
//! The topology and edge curves move with the profile in every rebuild.
use vcad_kernel::vcad_kernel_math::{Point3, Vec3};
use vcad_kernel::vcad_kernel_step::read_step_with_report;
use vcad_kernel::vcad_kernel_tessellate::{
    frozen::{capture_plan, evaluate_plan, mesh_volume},
    TessellationParams,
};
use vcad_kernel::Solid;
use vcad_kernel_diff::{evaluate_with_sensitivity, ParamSeeding, SurfaceSeed};
use vcad_kernel_nurbs::NurbsSurface;

fn main() {
    let base = Solid::from_brep(
        read_step_with_report("target/occt_inner/trim/nurbcyl.step")
            .unwrap()
            .solids
            .remove(0),
    );
    let wide = base.scale(2., 2., 1.);
    let fixed = wide.as_brep().unwrap();
    let side = fixed
        .geometry
        .surfaces
        .iter()
        .position(|s| !s.has_linear_boundary())
        .unwrap();
    let initial = [1.2, 0.8];
    for n in [24, 128, 256] {
        let mut options = TessellationParams::from_segments(n);
        if let Some(layers) = std::env::args().nth(1) {
            options.height_segments = layers.parse().unwrap();
        }
        for slide in [false, true] {
            let velocity = |p: Point3| {
                if slide {
                    Vec3::new(0.32, -0.27, 0.)
                } else {
                    Vec3::new(0.2 * p.x, -0.16 * p.y, 0.)
                }
            };
            let model = |d: f64| {
                let trial = if slide {
                    base.scale(initial[0], initial[1], 1.)
                        .translate(0.32 * d, -0.27 * d, 0.)
                } else {
                    base.scale(
                        initial[0] * (1. + 0.2 * d),
                        initial[1] * (1. - 0.16 * d),
                        1.,
                    )
                };
                let mut body = trial.as_brep().unwrap().clone();
                for (i, s) in body.geometry.surfaces.iter_mut().enumerate() {
                    if i != side {
                        *s = fixed.geometry.surfaces[i].clone_box();
                    }
                }
                body
            };
            let b = model(0.);
            let plan = capture_plan(&b, &options).unwrap();
            let mut edges = std::collections::BTreeMap::new();
            for t in &plan.triangles {
                for k in 0..3 {
                    let (x, y) = (t[k], t[(k + 1) % 3]);
                    edges.entry((x.min(y), x.max(y))).or_insert([0, 0])[usize::from(x > y)] += 1;
                }
            }
            assert!(edges.values().all(|e| *e == [1, 1]));
            let mut seed = ParamSeeding::new();
            let s = b.geometry.surfaces[side]
                .as_any()
                .downcast_ref::<NurbsSurface>()
                .unwrap();
            for (index, p) in s.control_points.iter().enumerate() {
                seed.seed(
                    side,
                    SurfaceSeed::BSplineControlPoint {
                        index,
                        velocity: velocity(p.point),
                    },
                );
            }
            let m = evaluate_with_sensitivity(&b, &plan, &seed).unwrap();
            let v = mesh_volume(&plan.base_positions, &plan.triangles);
            let mut dv = 0.;
            for tri in &plan.triangles {
                let [a, b, c] = tri.map(|i| m.positions[i as usize] - Point3::origin());
                let [x, y, z] = tri.map(|i| m.velocities[i as usize]);
                dv += (x.dot(b.cross(c)) + y.dot(c.cross(a)) + z.dot(a.cross(b))) / 6.;
            }
            for h in [0.001, 0.0005] {
                let [l, r] = [-h, h].map(|d| {
                    let edited = model(d);
                    let replay = evaluate_plan(&edited, &plan).unwrap();
                    let fresh = capture_plan(&edited, &options).unwrap();
                    assert_eq!(plan.triangles, fresh.triangles);
                    let vol = mesh_volume(&fresh.base_positions, &fresh.triangles);
                    (replay.positions, fresh.base_positions, vol)
                });
                let mut err = [0.0f64; 4];
                let mut centers = 0;
                for (i, p) in m.positions.iter().enumerate() {
                    let interior = p.x.hypot(p.y) < 1.;
                    centers += usize::from(interior);
                    let same = (r.0[i] - l.0[i]) / (2. * h);
                    let fresh = (r.1[i] - l.1[i]) / (2. * h);
                    let index = usize::from(interior);
                    err[index] = err[index].max((same - m.velocities[i]).norm());
                    err[index + 2] = err[index + 2].max((fresh - m.velocities[i]).norm());
                }
                println!("n={n} slide={slide} h={h} nodes={} centers={centers} errors={err:?} v={v} dv={dv} fresh={}",m.positions.len(),(r.2-l.2)/(2.*h));
            }
        }
    }
}
