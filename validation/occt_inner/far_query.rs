//! Compare point classifications of the same STEP solid at different precisions.
use serde_json::{json, Value};
use std::{env, fs, path::Path};
use vcad_kernel_step::read_step_from_buffer;
use vcad_kernel_tessellate::{
    frozen::{capture_plan, evaluate_plan},
    tessellate_solid, FrozenQuery, SolidQuery, TessellationParams, TriangleMesh,
};

fn main() {
    let root = env::args().nth(1).unwrap();
    let input = fs::read("docs/results/occt_inner/fixtures/far_grid183.json").unwrap();
    let data: Value = serde_json::from_slice(&input).unwrap();
    let stations = data["stations"].as_array().unwrap();
    let offset = [1e9, -2e9, 3e9];
    let mut results = Vec::new();
    for case in data["cases"].as_array().unwrap() {
        if case["stage"] != 4 {
            continue;
        }
        let name = case["name"].as_str().unwrap();
        let buffer = fs::read(Path::new(&root).join(name)).unwrap();
        let solids = read_step_from_buffer(&buffer).unwrap();
        assert_eq!(solids.len(), 1);
        let s = &solids[0];
        for n in [96, 192, 384] {
            let params = TessellationParams {
                circle_segments: n,
                height_segments: 2,
                ..Default::default()
            };
            let plan = capture_plan(s, &params).unwrap();
            let m = evaluate_plan(s, &plan).unwrap();
            assert_eq!(m.open_edge_count(), 0);
            let display = SolidQuery::new(tessellate_solid(s, &params));
            let local_mesh = |origin: [f64; 3]| {
                let mut t = TriangleMesh::new();
                for p in &m.positions {
                    t.vertices.extend([
                        (p.x - origin[0]) as f32,
                        (p.y - origin[1]) as f32,
                        (p.z - origin[2]) as f32,
                    ]);
                }
                t.indices.extend(m.triangles.iter().flatten().copied());
                SolidQuery::new(t).unwrap()
            };
            let rounded = local_mesh([0.; 3]);
            let local = local_mesh(offset);
            let precise = FrozenQuery::new(&m).unwrap();
            let mut distances = Vec::new();
            let mut err = 0.0f64;
            let mut partition = 0.0f64;
            let mut failures: [Vec<usize>; 9] = Default::default();
            for (i, row) in stations.iter().enumerate() {
                let p = [0, 1, 2].map(|k| row[k].as_f64().unwrap());
                let x = [0, 1, 2].map(|k| p[k] + offset[k]);
                let label = row[3].as_bool().unwrap();
                let sample = precise.sample(x).unwrap();
                distances.push(sample.distance);
                assert!(sample.gradient.is_some());
                let mut inferred = [0.; 3];
                for (&id, &w) in sample.vertices.iter().zip(&sample.weights) {
                    let pos = m.positions[id as usize];
                    for (k, v) in [pos.x, pos.y, pos.z].into_iter().enumerate() {
                        inferred[k] += w * (v - offset[k]);
                    }
                }
                partition = partition.max((sample.weights.iter().sum::<f64>() - 1.).abs());
                for k in 0..3 {
                    err = err.max((inferred[k] - (sample.point[k] - offset[k])).abs());
                }
                for (errors, actual) in failures.iter_mut().zip([
                    display.as_ref().map(|d| d.is_inside(x)),
                    display.as_ref().map(|d| d.is_inside_strict_parity(x)),
                    Some(rounded.is_inside(x)),
                    Some(rounded.is_inside_strict_parity(x)),
                    Some(local.is_inside(p)),
                    Some(local.is_inside_strict_parity(p)),
                    Some(precise.is_inside(x)),
                    Some(precise.is_inside_strict_parity(x)),
                    Some(sample.distance < 0.),
                ]) {
                    if actual != Some(label) {
                        errors.push(i);
                    }
                }
            }
            results.push(json!({"name":name,"n":n,"vertices":m.positions.len(),"display_triangles":display.as_ref().map(|d| d.mesh().indices.len()/3),"failures":failures,"distance":distances,"reconstruct":err,"partition":partition}));
        }
    }
    println!("{}", serde_json::to_string(&results).unwrap());
}
