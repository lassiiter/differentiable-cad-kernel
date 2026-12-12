//! Structural and geometric checks on native imports of round-trip fixtures.
use serde_json::{json, Value};
use std::{collections::BTreeMap, env, fs, path::Path};
use vcad_kernel_step::{
    closed_shell_edge_use, read_step_from_buffer_with_report, write_step_to_buffer,
};
use vcad_kernel_tessellate::{
    frozen::{capture_plan, evaluate_plan},
    TessellationParams,
};

fn inspect(data: &[u8], path: Option<&Path>) -> Result<Value, String> {
    let shell = closed_shell_edge_use(data).map_err(|e| e.to_string())?;
    let read = read_step_from_buffer_with_report(data).map_err(|e| e.to_string())?;
    let mut out = json!({"solids":read.solids.len(),"open":read.report.open_shell_count(),"missing":read.report.total_skipped_faces(),"bad_step_edges":shell.bad_edges(),"instances":read.occurrences.iter().map(|o|o.transform).collect::<Vec<_>>()});
    out["notes"] = json!(read
        .report
        .solids
        .iter()
        .flat_map(|s| &s.notes)
        .collect::<Vec<_>>());
    if path.is_some() {
        out["names"] = json!(read
            .occurrences
            .iter()
            .map(|o| &o.instance_name)
            .collect::<Vec<_>>());
        let points = read
            .occurrences
            .iter()
            .map(|o| {
                let idx = read
                    .report
                    .solids
                    .iter()
                    .position(|s| s.solid_id == o.solid_id)
                    .unwrap();
                let vs = &read.solids[idx].topology.vertices;
                if vs.len() != 8 {
                    return Vec::new();
                }
                vs.iter()
                    .map(|(_, v)| [v.point.x, v.point.y, v.point.z])
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        out["corners"] = json!(points);
        let asm = vcad_kernel_step::read_step_assembly_from_buffer(data).unwrap();
        out["direct"] = json!(asm
            .instances
            .iter()
            .map(|i| (&i.name, i.transform.to_mat4()))
            .collect::<BTreeMap<_, _>>());
    }
    if read.solids.len() != 1 {
        return Ok(out);
    }
    let shape = &read.solids[0];
    out["topology"] = json!([
        shape.topology.vertices.len(),
        shape.topology.edges.len(),
        shape.topology.faces.len()
    ]);
    let mut trials = vec![];
    for n in [96, 192, 384] {
        let params = TessellationParams {
            circle_segments: n,
            height_segments: 2,
            ..Default::default()
        };
        let mesh = capture_plan(shape, &params).and_then(|plan| evaluate_plan(shape, &plan));
        let m = match mesh {
            Ok(m) => m,
            Err(e) => {
                trials.push(json!({"n":n,"error":format!("{e:?}")}));
                continue;
            }
        };
        let mut edges = BTreeMap::new();
        let mut flat = 0;
        for &[a, b, c] in &m.triangles {
            let [x, y, z] = [a, b, c].map(|i| m.positions[i as usize]);
            if (y - x).cross(z - x).norm() <= 1e-12 {
                flat += 1;
            }
            for ij in [(a, b), (b, c), (c, a)] {
                *edges.entry(ij).or_insert(0usize) += 1;
            }
        }
        let bad = edges
            .iter()
            .filter(|&(&(a, b), &v)| a == b || v != 1 || edges.get(&(b, a)) != Some(&1))
            .count();
        trials.push(json!({"n":n,"v":m.positions.len(),"f":m.triangles.len(),"volume":m.volume(),"flat":flat,"bad":bad,"open":m.open_edge_count()}));
    }
    out["trials"] = json!(trials);
    if let Some(dest) = path {
        match write_step_to_buffer(shape) {
            Ok(raw) => {
                fs::write(dest, &raw).unwrap();
                out["again"] = inspect(&raw, None).unwrap_or_else(|e| json!({"error":e}));
            }
            Err(e) => out["again"] = json!({"error":e.to_string()}),
        }
    }
    Ok(out)
}
fn main() {
    let mut args = env::args().skip(1);
    let root = args.next().unwrap();
    let out = args.next().unwrap();
    fs::create_dir_all(&out).unwrap();
    let mut names: Vec<_> = fs::read_dir(root)
        .unwrap()
        .map(|x| x.unwrap().path())
        .collect();
    names.sort();
    for file in names {
        if file.extension().and_then(|s| s.to_str()) != Some("step") {
            continue;
        }
        let name = file.file_name().unwrap().to_str().unwrap();
        let raw = fs::read(&file).unwrap();
        let dest = Path::new(&out).join(name);
        let result = std::panic::catch_unwind(|| {
            inspect(
                &raw,
                (!name.starts_with("placed")).then_some(dest.as_path()),
            )
        })
        .unwrap_or_else(|_| Err("panic".into()))
        .unwrap_or_else(|e| json!({"error":e}));
        println!("{}", json!({"name":name,"result":result}));
    }
}
