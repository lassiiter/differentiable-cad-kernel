//! Measure distances that govern the shared circular-edge sampling decision.
use serde_json::json;
use std::{env, fs, path::Path};
use vcad_kernel_geom::{CylinderSurface, Plane};
use vcad_kernel_step::read_step_from_buffer_with_report;

fn main() {
    let root = env::args().nth(1).unwrap();
    let mut paths: Vec<_> = fs::read_dir(Path::new(&root))
        .unwrap()
        .map(|entry| entry.unwrap().path())
        .collect();
    paths.sort();
    for path in paths {
        if !path.extension().is_some_and(|s| s == "step") {
            continue;
        }
        let read = read_step_from_buffer_with_report(&fs::read(&path).unwrap()).unwrap();
        let shape = &read.solids[0];
        let t = &shape.topology;
        let mut maxima = [0.0_f64; 4];
        let mut count = [0_u32; 4];
        let mut rows = Vec::new();
        let mut arcs = 0;
        for (id, edge) in &t.edges {
            let (Some(f), Some(g)) = t.edge_faces(id) else {
                continue;
            };
            let surface = |face| shape.geometry.surfaces[t.faces[face].surface_index].as_any();
            let Some(c) = surface(f)
                .downcast_ref::<CylinderSurface>()
                .or_else(|| surface(g).downcast_ref())
            else {
                continue;
            };
            let Some(plane) = surface(f)
                .downcast_ref::<Plane>()
                .or_else(|| surface(g).downcast_ref())
            else {
                continue;
            };
            let h = edge.half_edge;
            let a = t.vertices[t.half_edges[h].origin].point;
            let b = t.vertices[t.half_edge_dest(h)].point;
            let n = *plane.normal_dir.as_ref();
            let axis = *c.axis.as_ref();
            if axis.cross(n).norm() > 1e-9 {
                continue;
            }
            arcs += 1;
            let ha = (a - c.center).dot(axis);
            let hb = (b - c.center).dot(axis);
            let center = c.center + axis * ha;
            let ra = (a - center).norm();
            let rb = (b - center).norm();
            let extra = (2. * f64::EPSILON * center.coords().norm()).min(1e-6);
            let errors = [
                (a - plane.origin)
                    .dot(n)
                    .abs()
                    .max((b - plane.origin).dot(n).abs()),
                (ha - hb).abs(),
                (ra - rb).abs(),
                (ra - c.radius).abs().max((rb - c.radius).abs()),
            ];
            let mut rejected = false;
            for i in 0..4 {
                maxima[i] = maxima[i].max(errors[i]);
                if errors[i] > 1e-6 + if i == 2 { extra } else { 0. } {
                    count[i] += 1;
                    rejected |= i < 3;
                }
            }
            if rejected {
                rows.push(json!({"edge":arcs,"errors":errors,"extra":extra}));
            }
        }
        println!(
            "{}",
            json!({"name":path.file_name().unwrap().to_str().unwrap(),
            "arcs":arcs,"maxima":maxima,"counts":count,"rejected":rows})
        );
    }
}
