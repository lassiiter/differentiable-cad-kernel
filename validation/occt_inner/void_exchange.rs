//! Export externally generated cavity fixtures for independent OCCT checks.
use std::path::PathBuf;
use solidgrad_step::{read_step_with_report, write_step_to_buffer};

#[test]
#[ignore = "requires CadQuery fixtures and SOLIDGRAD_OCCT_VOID_REFERENCE"]
fn exchange_closed_voids() {
    let folder = PathBuf::from(std::env::var_os("SOLIDGRAD_OCCT_VOID_REFERENCE").unwrap());
    let output = PathBuf::from(std::env::var_os("SOLIDGRAD_OCCT_VOID_OUTPUT").unwrap());
    std::fs::create_dir_all(&output).unwrap();
    for kind in ["block", "sphere", "torus", "cylinder", "bore", "multiple", "mixed"] {
        let file = format!("{kind}.step");
        let imported = read_step_with_report(folder.join(&file)).unwrap();
        assert!(imported.report.is_clean());
        assert_eq!(imported.solids.len(), 1);
        let b = &imported.solids[0];
        let raw = write_step_to_buffer(b).unwrap();
        assert!(write_step_to_buffer(b).unwrap() == raw);
        println!(
            "{kind} faces={} bytes={}",
            b.topology.faces.len(),
            raw.len()
        );
        std::fs::write(output.join(file), raw).unwrap();
    }
}
