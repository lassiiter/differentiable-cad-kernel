use std::collections::BTreeMap;
use vcad_kernel::vcad_kernel_step::{read_step_with_report, write_step_to_buffer};
use vcad_kernel::vcad_kernel_tessellate::{
    frozen::{capture_plan, mesh_volume},
    tessellate_brep_with, TessellationParams,
};
use vcad_kernel::Solid;
fn main() {
    let root = std::path::Path::new("target/occt_inner/trim");
    let mode = std::env::args().nth(1).unwrap();
    let filename = root.join(format!("{mode}.step"));
    let read = read_step_with_report(&filename).unwrap();
    eprintln!("{} {:?}", mode, read.report.summary());
    for (s, b) in read.solids.iter().enumerate() {
        let t = &b.topology;
        let unused = t
            .half_edges
            .iter()
            .filter(|(_, h)| h.loop_id.is_none())
            .count();
        println!(
            "part={s} clean={} faces={} edges={} unused={unused} points={}",
            read.report.is_clean(),
            t.faces.len(),
            t.edges.len(),
            t.vertices.len()
        );
        for n in [24, 64, 128] {
            let params = TessellationParams::from_segments(n);
            let disp = tessellate_brep_with(b, params);
            let mut volume = 0.;
            for &[a, b, c] in disp.indices.as_chunks::<3>().0 {
                let p = |i: u32| {
                    let j = i as usize * 3;
                    vcad_kernel::vcad_kernel_math::Vec3::new(
                        disp.vertices[j] as f64,
                        disp.vertices[j + 1] as f64,
                        disp.vertices[j + 2] as f64,
                    )
                };
                volume += p(a).dot(p(b).cross(p(c))) / 6.;
            }
            println!(
                "display={s} n={n} v={volume} nodes={} open={} excess={}",
                disp.num_vertices(),
                disp.boundary_edges().len(),
                disp.non_manifold_edges().len()
            );
            match capture_plan(b, &params) {
                Ok(plan) => {
                    let mut edges = BTreeMap::new();
                    for &[i, j, k] in &plan.triangles {
                        for (a, b) in [(i, j), (j, k), (k, i)] {
                            edges.entry((a.min(b), a.max(b))).or_insert([0, 0])
                                [usize::from(a > b)] += 1;
                        }
                    }
                    let bad = edges.values().filter(|e| **e != [1, 1]).count();
                    println!(
                        "frozen={s} n={n} v={} nodes={} bad={bad}",
                        mesh_volume(&plan.base_positions, &plan.triangles),
                        plan.nodes.len()
                    );
                }
                Err(e) => eprintln!("capture {e:?}"),
            }
        }
        match write_step_to_buffer(b) {
            Ok(buf) => std::fs::write(root.join(format!("{mode}_{s}_out.step")), buf).unwrap(),
            Err(e) => eprintln!("export {e:?}"),
        }
        if std::env::args().nth(2).as_deref() == Some("pose") {
            let moved = Solid::from_brep(b.clone())
                .rotate(0., 0., 23.)
                .translate(3., -7., 4.);
            let data = write_step_to_buffer(moved.brep().unwrap()).unwrap();
            std::fs::write(root.join(format!("{mode}_{s}_pose.step")), data).unwrap();
            let mut original = b.clone();
            for pass in 1..=3 {
                let bytes = write_step_to_buffer(&original).unwrap();
                let next = vcad_kernel::vcad_kernel_step::read_step_from_buffer_with_report(&bytes)
                    .unwrap();
                assert!(next.report.is_clean());
                assert_eq!(next.solids.len(), 1);
                original = next.solids.into_iter().next().unwrap();
                let unused = original
                    .topology
                    .half_edges
                    .values()
                    .filter(|h| h.loop_id.is_none())
                    .count();
                println!(
                    "repeat={s} pass={pass} splines={} unused={unused} edges={}",
                    original.geometry.curves_3d.len(),
                    original.topology.edges.len()
                );
                if pass == 3 {
                    std::fs::write(root.join(format!("{mode}_{s}_third.step")), bytes).unwrap();
                }
            }
        }
        if mode == "whole" {
            let part = Solid::from_brep(b.clone());
            let cut = part.difference(&Solid::cube(5., 4., 18.).translate(3., 3., -1.));
            eprintln!("native {:?}", cut.why_not_brep());
            if let Some(b) = cut.brep() {
                eprintln!("native faces {}", b.topology.faces.len());
                if let Ok(buf) = write_step_to_buffer(b) {
                    std::fs::write(root.join("native.step"), buf).unwrap();
                }
            }
        }
    }
}
