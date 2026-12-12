//! Query freshly read compound-rotation STEP controls in world coordinates.
use serde_json::{json, Value};
use std::{env, fs, path::Path};
use vcad_kernel_step::read_step_from_buffer;
use vcad_kernel_tessellate::{
    frozen::{capture_plan, evaluate_plan},
    FrozenQuery, TessellationParams,
};

fn main() {
    let root = env::args().nth(1).unwrap();
    let data: Value =
        serde_json::from_slice(&fs::read("target/occt_inner/probes202.json").unwrap()).unwrap();
    for case in data.as_array().unwrap() {
        let name = case["name"].as_str().unwrap();
        let shapes =
            read_step_from_buffer(&fs::read(Path::new(&root).join(name)).unwrap()).unwrap();
        assert_eq!(shapes.len(), 1);
        let s = &shapes[0];
        for n in [96, 192, 384] {
            let params = TessellationParams {
                circle_segments: n,
                height_segments: 2,
                ..Default::default()
            };
            let plan = capture_plan(s, &params).unwrap();
            let mesh = evaluate_plan(s, &plan).unwrap();
            assert_eq!(mesh.open_edge_count(), 0);
            let query = FrozenQuery::new(&mesh).unwrap();
            let mut bad: [Vec<usize>; 3] = Default::default();
            let mut peak = 0.0_f64;
            let mut witness = 0;
            let mut min_abs = f64::INFINITY;
            for (i, probe) in case["points"].as_array().unwrap().iter().enumerate() {
                let point = [0, 1, 2].map(|j| probe[j].as_f64().unwrap());
                let target = probe[3].as_f64().unwrap();
                let sample = query.sample(point).unwrap();
                let delta = (target - sample.distance).abs();
                min_abs = min_abs.min(target.abs());
                if delta > peak {
                    peak = delta;
                    witness = i;
                }
                for (v, result) in bad.iter_mut().zip([
                    query.is_inside(point),
                    query.is_inside_strict_parity(point),
                    sample.distance < 0.,
                ]) {
                    if result != (target < 0.) {
                        v.push(i);
                    }
                }
            }
            println!(
                "{}",
                json!({"name":name,"n":n,"samples":case["points"].as_array().unwrap().len(),
                "failures":bad,"max_error":peak,"index":witness,"minimum_gap":min_abs})
            );
        }
    }
}
