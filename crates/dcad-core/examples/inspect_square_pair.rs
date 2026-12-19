//! Inspect ordinary meshes and derivative provenance on repeated through cuts.
//! Read one program specification and parameter vector per line.
use dcad_core::{Capture, Program};
use serde_json::{json, Value};
use std::collections::HashSet;
use std::io::{self, BufRead};
use std::sync::Arc;
use vcad_kernel_math::{Point2, Point3};
use vcad_kernel_tessellate::{tessellate_brep_with, tessellate_solid, TessellationParams};
use vcad_kernel_topo::Orientation;

#[derive(serde::Deserialize)]
struct Case {
    spec: String,
    x: Vec<f64>,
}

fn inspect(case: Case) -> Result<Value, Box<dyn std::error::Error>> {
    let p = Arc::new(Program::from_json(&case.spec)?);
    let b = p.build_brep(&case.x)?;
    let t = &b.topology;
    let roof = t.trimmed_patch.ok_or("missing roof marker")?;
    let face = &t.faces[roof];
    let slot = t
        .solid_faces(b.solid_id)
        .position(|f| f == roof)
        .ok_or("missing roof")? as u32;
    let s = &b.geometry.surfaces[face.surface_index];
    let origin = s.evaluate(Point2::new(0., 0.));
    let u = s.evaluate(Point2::new(1., 0.)) - origin;
    let v = s.evaluate(Point2::new(0., 1.)) - origin;
    let sign = if face.orientation == Orientation::Reversed {
        -1.
    } else {
        1.
    };
    let axis = u.cross(v).normalize() * sign;
    let b_surfaces = &b.geometry.surfaces;
    let faces: Vec<_> = t.solid_faces(b.solid_id).collect();
    let array = face.inner_loops.len() >= 4;
    let mut rows = vec![];
    for n in [24, 48] {
        let params = TessellationParams::from_segments(n);
        let plain = tessellate_solid(&b, &params);
        let mesh = tessellate_brep_with(&b, params);
        let point = |i: u32| {
            let a = &mesh.vertices[i as usize * 3..];
            Point3::new(a[0] as f64, a[1] as f64, a[2] as f64)
        };
        let mut shared = [HashSet::new(), HashSet::new()];
        let mut area = f64::INFINITY;
        let mut disagree = 0;
        let mut edges = HashSet::new();
        let mut min_cos = 1_f64;
        let mut seen = HashSet::new();
        let mut paired = true;
        for (tri, &owner) in mesh.indices.chunks_exact(3).zip(&mesh.face_ids) {
            for i in 0..3 {
                paired &= edges.insert((tri[i], tri[(i + 1) % 3]));
                shared[usize::from(owner == slot)].insert(tri[i]);
            }
            let (a, b, c) = (point(tri[0]), point(tri[1]), point(tri[2]));
            let cross = (b - a).cross(c - a);
            if array {
                // Compare each corner to its own surface on the unmodified
                // f32 mesh. One normal per welded position loses hard edges.
                seen.insert(owner);
                let f = &t.faces[*faces.get(owner as usize).ok_or("missing owner")?];
                let surf = &b_surfaces[f.surface_index];
                let sense = if f.orientation == Orientation::Reversed {
                    -1.
                } else {
                    1.
                };
                for q in [a, b, c] {
                    let uv = if owner == slot {
                        let r = q - origin;
                        Point2::new(r.dot(u) / u.norm_squared(), r.dot(v) / v.norm_squared())
                    } else {
                        vcad_kernel_tessellate::frozen::invert_uv(surf.as_ref(), &q)?
                    };
                    let cosine = cross.dot(*surf.normal(uv)) * sense / cross.norm();
                    if !cosine.is_finite() {
                        return Err("invalid corner".into());
                    }
                    min_cos = min_cos.min(cosine);
                }
            }
            if owner != slot {
                continue;
            }
            area = area.min(cross.dot(axis) / 2.);
            if [a, b, c].into_iter().any(|q| {
                let r = q - origin;
                let uv = Point2::new(r.dot(u) / u.norm_squared(), r.dot(v) / v.norm_squared());
                cross.dot(*s.normal(uv)) * sign <= 0.
            }) {
                disagree += 1;
            }
        }
        paired &= edges.iter().all(|&(a, b)| edges.contains(&(b, a)));
        let boundary = shared[0].intersection(&shared[1]).count();
        let mut row = json!({"segments":n,"vertices":mesh.num_vertices(),"triangles":mesh.num_triangles(),
            "paired":paired,"same_buffers":mesh.indices==plain.indices && mesh.vertices==plain.vertices,
            "shared":boundary,"min_area_mm2":area,"disagree":disagree});
        if array {
            row["min_cos"] = json!(min_cos);
            row["faces"] = json!(seen.len());
            row["complete"] = json!(mesh.face_ids.len() * 3 == mesh.indices.len());
        }
        match Capture::new(p.clone(), case.x.clone(), n, 2, None) {
            Ok(cap) => {
                let stats = cap.analytical_seeding_stats(1e-6)?;
                row["seeding"] = json!({"analytical":stats.analytical_steps,"boolean":stats.boolean_provenance_steps,
                    "probes":stats.local_probe_steps,"fallback":stats.full_fallback_params});
            }
            Err(error) => row["capture_error"] = json!(error.to_string()),
        }
        rows.push(row);
    }
    Ok(
        json!({"loops":t.faces.values().filter(|f|f.inner_loops.len()==face.inner_loops.len()).count(),
        "stations":t.trim_stations.len(),"rows":rows}),
    )
}

fn main() {
    for line in io::stdin().lock().lines() {
        let case = serde_json::from_str(&line.unwrap()).unwrap();
        println!(
            "{}",
            inspect(case).unwrap_or_else(|e| json!({"error":e.to_string()}))
        );
    }
}
