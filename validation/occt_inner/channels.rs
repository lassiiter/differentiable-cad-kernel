// Appended to the original integration test by channels.ps1.
fn main() {
    use std::fs;
    use vcad_kernel_tessellate::manifold::{make_manifold, DEFAULT_WELD_EPS};
    use vcad_kernel_tessellate::mesh_ray::remove_interior_membranes;
    let folder = std::env::args().nth(1).unwrap();
    let write = |name: &str, mesh: &TriangleMesh| {
        fs::write(
            format!("{folder}/{name}.f32"),
            mesh.vertices
                .iter()
                .flat_map(|x| x.to_le_bytes())
                .collect::<Vec<_>>(),
        )
        .unwrap();
        fs::write(
            format!("{folder}/{name}.u32"),
            mesh.indices
                .iter()
                .flat_map(|x| x.to_le_bytes())
                .collect::<Vec<_>>(),
        )
        .unwrap();
    };
    let mut shell = tube();
    write("stock", &shell);
    for (i, (name, tool)) in void_tools().into_iter().enumerate() {
        write(&format!("tool{i:02}_{name}"), &tool);
        let raw = mesh_csg(&shell, &tool, BooleanOp::Difference);
        write(&format!("raw{i:02}"), &raw);
        let mut stripped = raw.clone();
        remove_interior_membranes(&mut stripped);
        write(&format!("stripped{i:02}"), &stripped);
        let local = make_manifold(&raw, DEFAULT_WELD_EPS);
        write(&format!("local{i:02}"), &local);
        shell = if std::env::var_os("CHANNELS_LOCAL_FIRST").is_some() {
            let mut next = local;
            remove_interior_membranes(&mut next);
            make_manifold(&next, DEFAULT_WELD_EPS)
        } else if std::env::var_os("CHANNELS_LOCAL_ONLY").is_some() {
            local
        } else {
            manifold_csg(&shell, &tool, BooleanOp::Difference)
        };
        write(&format!("cut{i:02}"), &shell);
        let (columns, defects) = support_check(&shell);
        let report = check_manifold(&shell);
        println!("{name} {report} columns={columns} defects={defects:?}");
    }
}
