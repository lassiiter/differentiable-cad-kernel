//! Re-run only the cut after stock and the first seven tools have been fixed.
mod tight;
use vcad_kernel_tessellate::manifold::{check_manifold, make_manifold, DEFAULT_WELD_EPS};
use vcad_kernel_tessellate::TriangleMesh;
fn load(stem: &str) -> TriangleMesh {
    let read = |ext: &str| {
        std::fs::read(format!("target/occt_inner/channels/tube400/{stem}.{ext}")).unwrap()
    };
    let mut m = TriangleMesh::new();
    m.vertices = read("f32")
        .chunks_exact(4)
        .map(|b| f32::from_le_bytes(b.try_into().unwrap()))
        .collect();
    m.indices = read("u32")
        .chunks_exact(4)
        .map(|b| u32::from_le_bytes(b.try_into().unwrap()))
        .collect();
    m
}
fn main() {
    let a = load("cut06");
    let b = load("tool07_top-leg@60");
    for tol in [
        "0.000005", "0.00001", "0.00002", "0.00005", "0.0001", "0.0002", "0.0004", "0.0008",
        "0.001", "0.002",
    ] {
        std::env::set_var("STITCH", tol);
        let raw = tight::mesh_csg(&a, &b, vcad_kernel_booleans::BooleanOp::Difference);
        let local = make_manifold(&raw, DEFAULT_WELD_EPS);
        println!(
            "{tol} raw {} local {}",
            check_manifold(&raw),
            check_manifold(&local)
        );
        if tol == "0.0001" {
            for (a, b) in local.boundary_edges() {
                let pt = |i: u32| &local.vertices[3 * i as usize..3 * i as usize + 3];
                println!("gap {a} {b} {:?} {:?}", pt(a), pt(b));
                for t in local
                    .indices
                    .chunks_exact(3)
                    .filter(|t| t.contains(&a) && t.contains(&b))
                {
                    println!(
                        "incident {t:?} {:?} {:?} {:?}",
                        pt(t[0]),
                        pt(t[1]),
                        pt(t[2])
                    );
                }
            }
        }
    }
}
