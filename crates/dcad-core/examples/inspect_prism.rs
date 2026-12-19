//! Check ordinary planar extrusion meshes against every directed B-rep edge.
use dcad_core::Program;
use serde_json::{json, Value};
use std::collections::BTreeMap;
use std::io::{self, BufRead};
use vcad_kernel_math::{Point2, Point3};
use vcad_kernel_tessellate::{tessellate_brep_with, tessellate_solid, TessellationParams};
use vcad_kernel_topo::Orientation;

#[derive(serde::Deserialize)]
struct Case {
    spec: String,
    x: Vec<f64>,
}

fn inspect(case: Case) -> Result<Value, Box<dyn std::error::Error>> {
    let program = Program::from_json(&case.spec)?;
    let solid = program.build_brep(&case.x)?;
    let topo = &solid.topology;
    let params = TessellationParams::from_segments(32);
    let plain = tessellate_solid(&solid, &params);
    let mesh = tessellate_brep_with(&solid, params);
    let faces: Vec<_> = topo.solid_faces(solid.solid_id).collect();
    let points: Vec<_> = mesh
        .vertices
        .chunks_exact(3)
        .map(|v| Point3::new(v[0] as f64, v[1] as f64, v[2] as f64))
        .collect();
    let mut area = f64::INFINITY;
    let mut volume = 0.;
    let mut directed = BTreeMap::new();
    if mesh.face_ids.len() != mesh.num_triangles() {
        return Err("missing face provenance".into());
    }
    for (tri, &owner) in mesh.indices.chunks_exact(3).zip(&mesh.face_ids) {
        let f = &topo.faces[faces[owner as usize]];
        let sign = if f.orientation == Orientation::Reversed {
            -1.
        } else {
            1.
        };
        let n = solid.geometry.surfaces[f.surface_index].normal(Point2::new(0., 0.));
        let [a, b, c] = [0, 1, 2].map(|i| points[tri[i] as usize]);
        let cross = (b - a).cross(c - a);
        area = area.min(cross.dot(*n) * sign / 2.);
        volume += a.coords().dot(cross) / 6.;
        for i in 0..3 {
            directed
                .entry((tri[i], tri[(i + 1) % 3]))
                .or_insert_with(Vec::new)
                .push(owner);
        }
    }
    let open: Vec<_> = directed
        .iter()
        .filter_map(|(&(a, b), owners)| {
            (owners.len() != 1 || !directed.contains_key(&(b, a))).then_some([a, b])
        })
        .collect();
    // Check the face on each side of the seam separately. A watertight
    // mesh could still skip a station or connect the wrong two faces.
    let mut missing = 0;
    let mut constraints = 0;
    for (slot, &face) in faces.iter().enumerate() {
        let f = &topo.faces[face];
        for ring in std::iter::once(f.outer_loop).chain(f.inner_loops.iter().copied()) {
            let vertices = topo.loop_vertices(ring);
            let index = |i: usize| {
                let p = topo.vertices[vertices[i % vertices.len()]].point;
                points
                    .iter()
                    .position(|q| [p.x, p.y, p.z].map(|a| a as f32 as f64) == [q.x, q.y, q.z])
                    .map(|i| i as u32)
            };
            for i in 0..vertices.len() {
                constraints += 1;
                let owners = index(i)
                    .zip(index(i + 1))
                    .and_then(|edge| directed.get(&edge));
                if !owners.is_some_and(|v| v.as_slice() == [slot as u32]) {
                    missing += 1;
                }
            }
        }
    }
    let mut uses = BTreeMap::new();
    for t in plain.indices.chunks_exact(3) {
        for i in 0..3 {
            *uses.entry((t[i], t[(i + 1) % 3])).or_insert(0) += 1;
        }
    }
    let legacy_open: Vec<_> = uses
        .iter()
        .filter_map(|(&(a, b), &count)| {
            (count != 1 || !uses.contains_key(&(b, a))).then_some([a, b])
        })
        .collect();
    let same = mesh.indices == plain.indices && mesh.vertices == plain.vertices;
    Ok(
        json!({"vertices":points.len(),"triangles":mesh.num_triangles(),"min_area_mm2":area,
        "volume_mm3":volume,"same_buffers":same,"legacy_open":legacy_open,"constraints":constraints,"missing":missing,"open":open,
        "ok":area>0. && volume>0. && open.is_empty() && missing==0 && same}),
    )
}

fn main() {
    for line in io::stdin().lock().lines() {
        let case = serde_json::from_str(&line.unwrap()).unwrap();
        println!(
            "{}",
            inspect(case).unwrap_or_else(|e| json!({"error":e.to_string(),"ok":false}))
        );
    }
}
