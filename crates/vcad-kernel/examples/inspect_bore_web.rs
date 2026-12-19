//! Compare the existing cap's chord crossings to exact generator roots.
//! Deliberately run the best-effort splitter as an independent diagnostic.
use serde_json::{json, Value};
use vcad_kernel::{BooleanOp, Solid};
use vcad_kernel_geom::CylinderSurface;

fn inspect(gap: f64) -> Value {
    let tool = Solid::cylinder(1., 10., 48);
    let stock = Solid::cube(12., 10., 8.).difference(&tool.translate(5., 5., -1.));
    let cutter = tool.translate(7. + gap, 5., -1.);
    let u = 7. + gap;
    let pre = &stock.as_brep().unwrap().topology;
    let mut crossings = Vec::new();
    for ring in pre.faces.values().flat_map(|f| &f.inner_loops) {
        for h in pre.loop_half_edges(*ring) {
            let p = pre.vertices[pre.half_edges[h].origin].point;
            let q = pre.vertices[pre.half_edge_dest(h)].point;
            if p.z.abs() > 1e-9 {
                continue;
            }
            let dist = |s: f64| {
                let x = p + s * (q - p);
                (x.x - u).hypot(x.y - 5.) - 1.
            };
            let inside = dist(0.) < 0.;
            if inside == (dist(1.) < 0.) {
                continue;
            }
            let (mut lo, mut hi) = (0., 1.);
            for _ in 0..80 {
                let m = 0.5 * (lo + hi);
                if (dist(m) < 0.) == inside {
                    lo = m;
                } else {
                    hi = m;
                }
            }
            let x = p + 0.5 * (lo + hi) * (q - p);
            let a = (u - 5.) / 2.;
            let y = (1. - a * a).sqrt().copysign(x.y - 5.);
            crossings.push(json!({
                "chord": [x.x, x.y], "root": [5.+a, 5.+y],
                "delta": (x.x-5.-a).hypot(x.y-5.-y),
                "off_wall": ((x.x-5.).hypot(x.y-5.)-1.).abs()
            }));
        }
    }

    let exact = stock.try_boolean_reported_exact(&cutter, BooleanOp::Difference);
    let (body, event) = stock
        .try_boolean_reported(&cutter, BooleanOp::Difference)
        .unwrap();
    let brep = body.as_brep().unwrap();
    let t = &brep.topology;
    let mut worst: f64 = 0.;
    let mut missing = 0;
    let mut rails = vec![];
    for f in t.faces.values() {
        let cylinder = brep.geometry.surfaces[f.surface_index]
            .as_any()
            .downcast_ref::<CylinderSurface>();
        if !f.inner_loops.is_empty() {
            rails.push(f.inner_loops.len());
        }
        for l in std::iter::once(f.outer_loop).chain(f.inner_loops.iter().copied()) {
            for h in t.loop_half_edges(l) {
                let he = &t.half_edges[h];
                if he.twin.is_none_or(|id| t.half_edges[id].twin != Some(h)) {
                    missing += 1;
                }
                if let Some(c) = cylinder {
                    let p = t.vertices[he.origin].point;
                    let err = (p - c.center).cross(*c.axis.as_ref()).norm() - c.radius;
                    worst = worst.max(err.abs());
                }
            }
        }
    }
    json!({"gap":gap, "crossings":crossings, "exact_error":exact.err().map(|e|e.to_string()),
        "best_effort":{"degraded":event.is_some(),"faces":t.faces.len(),"inner_loops":rails,
          "unpaired":missing, "max_wall_vertex_mm":worst}})
}

fn main() {
    let rows = [0.00001, 0., -0.00001, -0.0001, -0.001, -0.01, -0.1, -0.5].map(inspect);
    println!("{}", serde_json::to_string_pretty(&rows).unwrap());
}
