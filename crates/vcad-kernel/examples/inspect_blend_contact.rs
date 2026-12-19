//! Inspect the two shared cylindrical trims before STEP export.
use serde_json::{json, Value};
use vcad_kernel::{BooleanOp, Solid};
use vcad_kernel_geom::CylinderSurface;

fn inspect(gap: f64) -> Value {
    let stock = Solid::cube(12., 16., 8.).fillet(2.5).unwrap();
    let tool = Solid::cylinder(1., 10., 48).translate(3.5 + gap, 8., -1.);
    let (body, event) = match stock.try_boolean_reported_exact(&tool, BooleanOp::Difference) {
        Ok(pair) => pair,
        Err(error) => return json!({"gap":gap, "refused":error.to_string()}),
    };
    let Some(brep) = body.as_brep() else {
        return json!({"gap":gap, "degraded":true});
    };
    let t = &brep.topology;
    let cylinder = |id| {
        brep.geometry.surfaces[t.faces[id].surface_index]
            .as_any()
            .downcast_ref::<CylinderSurface>()
    };
    let mut edges = Vec::new();
    for (id, edge) in &t.edges {
        let (Some(i), Some(j)) = t.edge_faces(id) else {
            continue;
        };
        let (Some(a), Some(b)) = (cylinder(i), cylinder(j)) else {
            continue;
        };
        if a.axis.as_ref().dot(b.axis.as_ref()).abs() > 1e-9 {
            continue;
        }
        let he = &t.half_edges[edge.half_edge];
        let p = t.vertices[he.origin].point;
        let q = t.vertices[t.half_edges[he.next.unwrap()].origin].point;
        let mut residual = Vec::new();
        for s in [a, b] {
            let distances = (0..=16)
                .map(|i| {
                    let r = p + (q - p) * (i as f64 / 16.);
                    ((r - s.center).cross(*s.axis.as_ref()).norm() - s.radius).abs()
                })
                .collect::<Vec<_>>();
            residual.push(json!({"radius":s.radius, "chord_errors":distances}));
        }
        edges.push(json!({"a":[p.x,p.y,p.z],"b":[q.x,q.y,q.z],"supports":residual}));
    }
    json!({"gap":gap,"degraded":event.is_some(),"edges":edges})
}

fn main() {
    let results = [0.001, 0.00001, 0., -0.0001, -0.001, -0.01].map(inspect);
    println!("{}", serde_json::to_string_pretty(&results).unwrap());
}
