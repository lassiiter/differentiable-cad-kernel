//! Fit three dimensions and a translation by sending trial inputs only.
//! A single 3 mm radius by 6 mm high rational template is shared by every trial.
use vcad_kernel::vcad_kernel_math::{Point3, Vec3};
use vcad_kernel::vcad_kernel_step::read_step_with_report;
use vcad_kernel::vcad_kernel_tessellate::{frozen::capture_plan, TessellationParams};
use vcad_kernel::Solid;
use vcad_kernel_diff::{evaluate_with_sensitivity, ParamSeeding, SurfaceSeed};
use vcad_kernel_nurbs::{BSplineSurface, NurbsSurface};

fn main() {
    let mut args = std::env::args().skip(1);
    let n = args.next().unwrap().parse().unwrap();
    let params: [f64; 6] = std::array::from_fn(|_| args.next().unwrap().parse().unwrap());
    let [a, b, h, x, y, z] = params;
    let read = read_step_with_report("target/occt_inner/trim/nurbcyl.step").unwrap();
    assert!(read.report.is_clean() && read.solids.len() == 1);
    let moved = Solid::from_brep(read.solids[0].clone())
        .scale(a / 3., b / 3., h / 6.)
        .translate(x, y, z);
    let body = moved.as_brep().unwrap();
    let plan = capture_plan(body, &TessellationParams::from_segments(n)).unwrap();
    let mut out = [[0.; 7]; 7];
    for k in 0..6 {
        let mut seed = ParamSeeding::new();
        for (i, s) in body.geometry.surfaces.iter().enumerate() {
            let axis = [Vec3::x(), Vec3::y(), Vec3::z()][k % 3];
            if k >= 3 {
                let velocity = axis;
                seed.seed(i, SurfaceSeed::Translate { velocity });
                continue;
            }
            let mut add = |index, p: Point3| {
                let velocity = axis * (([p.x, p.y, p.z][k] - params[k + 3]) / params[k]);
                seed.seed(i, SurfaceSeed::BSplineControlPoint { index, velocity });
            };
            if let Some(t) = s.as_any().downcast_ref::<NurbsSurface>() {
                for (j, p) in t.control_points.iter().enumerate() {
                    add(j, p.point);
                }
            } else {
                let t = s.as_any().downcast_ref::<BSplineSurface>().unwrap();
                for (j, p) in t.control_points.iter().enumerate() {
                    add(j, *p);
                }
            }
        }
        let field = evaluate_with_sensitivity(body, &plan, &seed).unwrap();
        for tri in &plan.triangles {
            let [a, b, c] = tri.map(|i| field.positions[i as usize] - Point3::origin());
            let [da, db, dc] = tri.map(|i| field.velocities[i as usize]);
            let v = a.dot(b.cross(c)) / 6.;
            let dv = (da.dot(b.cross(c)) + db.dot(c.cross(a)) + dc.dot(a.cross(b))) / 6.;
            if k == 0 {
                out[0][0] += v;
            }
            out[k + 1][0] += dv;
            let [a, b, c, da, db, dc] = [a, b, c, da, db, dc].map(|v| [v.x, v.y, v.z]);
            for i in 0..3 {
                let s = a[i] + b[i] + c[i];
                let ds = da[i] + db[i] + dc[i];
                let q = s * s + a[i] * a[i] + b[i] * b[i] + c[i] * c[i];
                let dq = 2. * (s * ds + a[i] * da[i] + b[i] * db[i] + c[i] * dc[i]);
                if k == 0 {
                    out[0][i + 1] += v * s / 4.;
                    out[0][i + 4] += v * q / 20.;
                }
                out[k + 1][i + 1] += (v * ds + dv * s) / 4.;
                out[k + 1][i + 4] += (v * dq + dv * q) / 20.;
            }
        }
    }
    println!("{out:?}");
}
