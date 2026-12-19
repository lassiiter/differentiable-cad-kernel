//! Inspect the raw planar chamfer before Solid::chamfer runs the volume check.
use serde_json::{json, Value};
use vcad_kernel::Solid;
use vcad_kernel_fillet::chamfer_all_edges_checked;
use vcad_kernel_geom::Plane;
use vcad_kernel_tessellate::{manifold::check_manifold, tessellate_brep};

fn evaluate([x, y, z]: [f64; 3], rotated: bool, d: f64) -> Value {
    let mut stock = Solid::cube(x, y, z);
    if rotated {
        stock = stock
            .rotate(23., 0., 0.)
            .rotate(0., 0., -31.)
            .translate(2., -7., 4.);
    }
    let mut row = json!({"size":[x,y,z],"rotated":rotated,"d":d,
                         "solid_accepted":stock.chamfer(d).is_ok()});
    let raw = match chamfer_all_edges_checked(stock.as_brep().unwrap(), d) {
        Ok(raw) => raw,
        Err(reason) => {
            row["refusal"] = json!(reason.to_string());
            return row;
        }
    };
    let t = &raw.topology;
    let mut outward = true;
    let mut supported = true;
    for f in t.faces.values() {
        let p = raw.geometry.surfaces[f.surface_index]
            .as_any()
            .downcast_ref::<Plane>()
            .unwrap();
        let n = *p.normal_dir.as_ref();
        let v = t.loop_vertices(f.outer_loop);
        for i in 0..v.len() {
            let a = t.vertices[v[i]].point;
            let b = t.vertices[v[(i + 1) % v.len()]].point;
            let c = t.vertices[v[(i + 2) % v.len()]].point;
            outward &= (b - a).cross(c - b).dot(n) > 0.;
            supported &= (a - p.origin).dot(n).abs() < 1e-9;
        }
        supported &= t
            .vertices
            .values()
            .all(|v| (v.point - p.origin).dot(n) < 1e-9);
    }
    let m = check_manifold(&tessellate_brep(&raw, 32));
    let expected = x * y * z - 2. * d * d * (x + y + z) + 16. * d * d * d / 3.;
    row["raw"] = json!({"counts":[t.vertices.len(),t.edges.len(),t.faces.len()],
        "outward":outward,"supported":supported,"manifold":m.is_single_manifold_shell(),
        "duplicates":m.duplicate_triangles,"inconsistent":m.inconsistent_edges,
        "volume":m.signed_volume,"expected":expected,"fraction":expected/(x*y*z)});
    row
}

fn main() {
    let mut rows = Vec::new();
    for size in [[12., 10., 8.], [10., 10., 10.], [20., 8., 6.]] {
        for rotated in [false, true] {
            for fraction in [0.05, 0.3, 0.4875, 0.5, 0.500125] {
                rows.push(evaluate(size, rotated, size[2] * fraction));
            }
        }
    }
    println!("{}", serde_json::to_string_pretty(&rows).unwrap());
}
