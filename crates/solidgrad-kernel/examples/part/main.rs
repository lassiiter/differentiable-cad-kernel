//! Build one named part and print its measurements as JSON, for comparison with
//! other kernels: `part <name> <values...> [--step file]`.

mod parts;

use parts::build;
use solidgrad_kernel::*;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let cut = args
        .iter()
        .position(|a| a == "--step")
        .unwrap_or(args.len());
    let values: Vec<f64> = args[1..cut]
        .iter()
        .map(|a| a.parse().expect("number"))
        .collect();
    let vars = Var::parameters(&values);
    let start = std::time::Instant::now();
    let solid = match build(&args[0], &vars) {
        Ok(s) => s,
        Err(e) => {
            println!("{{\"error\": \"{e}\"}}");
            return;
        }
    };
    let built = start.elapsed().as_secs_f64() * 1e3;
    let start = std::time::Instant::now();
    let m = solid.measure().expect("measure");
    let measured = start.elapsed().as_secs_f64() * 1e3;
    if let Some(path) = args.get(cut + 1) {
        std::fs::write(path, solid.to_step().expect("step")).expect("write");
    }
    let q = |q: &Quantity| {
        format!(
            "{{\"value\": {:?}, \"gradient\": {:?}}}",
            q.value, q.gradient
        )
    };
    let names: Vec<String> = (0..solid.edges.len()).map(|i| solid.edge_name(i)).collect();
    let spans = solid
        .edges
        .iter()
        .map(|e| Solid::spans(e).len() - 1)
        .max()
        .unwrap_or(0);
    let gap = solid
        .edges
        .iter()
        .map(|e| e.curve.tolerance)
        .fold(0.0, f64::max);
    let sine = solid
        .edges
        .iter()
        .map(|e| e.curve.min_sine)
        .fold(1.0, f64::min);
    let rates: Vec<_> = (0..solid.vertices.len())
        .map(|i| {
            (
                solid.vertices[i].p,
                solid.vertex_rate(i).expect("vertex rate"),
            )
        })
        .collect();
    let points: Vec<_> = rates.iter().map(|r| r.0).collect();
    let speeds: Vec<_> = rates.iter().map(|r| &r.1).collect();
    println!(
        "{{\"faces\": {}, \"edges\": {names:?}, \"vertices\": {points:?}, \"vertex_rates\": {speeds:?}, \
         \"euler\": {}, \"max_spans\": {spans}, \"curve_gap\": {gap:?}, \"min_sine\": {sine:?}, \
         \"volume\": {}, \"area\": {}, \"centroid\": [{}, {}, {}], \
         \"build_ms\": {built:.3}, \"measure_ms\": {measured:.3}}}",
        solid.faces.len(),
        solid.euler(),
        q(&m.volume),
        q(&m.area),
        q(&m.centroid[0]),
        q(&m.centroid[1]),
        q(&m.centroid[2]),
    );
}
