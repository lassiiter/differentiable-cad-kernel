//! A construction record is optional for all ordinary B-rep consumers.
use solidgrad::solidgrad_step::{read_step_from_buffer, write_step_to_buffer_checked};
use solidgrad_brep::BRepSolid;
use solidgrad_core::Program;
use solidgrad_primitives::BRepSolid as LegacySolid;

#[test]
fn both_paths_name_the_same_solid() {
    let original: LegacySolid = solidgrad_primitives::make_cube(1., 2., 3.);
    let shared: &BRepSolid = &original;
    let old: &LegacySolid = shared;
    assert!(std::ptr::eq(old, &original));
    let BRepSolid {
        topology,
        geometry,
        solid_id,
    } = original;
    let rebuilt = LegacySolid {
        topology,
        geometry,
        solid_id,
    };
    assert_eq!(rebuilt.topology.solid_faces(rebuilt.solid_id).count(), 6);
}

#[test]
fn selection_mesh_and_step_survive_discarding_history() {
    let fixture = include_str!("fixtures/shared_tool.json");
    let program = Program::from_json(fixture).unwrap();
    let serialized = serde_json::to_string(program.spec()).unwrap();
    let replay = Program::from_json(&serialized).unwrap();
    assert_eq!(serialized, serde_json::to_string(replay.spec()).unwrap());
    let output = program.spec().output;
    for theta in [[1.5, 4.], [1.2, 5.5]] {
        let recorded = replay.build_with_history(&theta).unwrap();
        let cap = recorded
            .rims(output)
            .unwrap()
            .into_iter()
            .find(|rim| rim.original.circle.center.z == 6.)
            .unwrap()
            .cap
            .key();
        let mut values = recorded.into_solids();
        let value = values.swap_remove(output);
        drop(values);
        let plain = program.build_solid(&theta).unwrap();
        assert_eq!(value.fidelity(), plain.fidelity());
        assert_eq!(value.resolve_face(Some("n3:top"), None, None).unwrap(), cap);
        for solid in [&plain, &value] {
            let top = solid.resolve_face(Some("n3:top"), None, None).unwrap();
            let body: &BRepSolid = solid.as_brep().unwrap();
            assert_eq!(body.topology.faces[top].inner_loops.len(), 2);
        }
        let a = plain.to_mesh(32);
        let b = value.to_mesh(32);
        assert_eq!(a.vertices, b.vertices);
        assert_eq!(a.indices, b.indices);
        assert_eq!(a.normals, b.normals);
        assert_eq!(a.face_ids, b.face_ids);
        let step = write_step_to_buffer_checked(value.as_brep().unwrap()).unwrap();
        assert_eq!(program.export_step_bytes(&theta).unwrap(), step);
        let imported: Vec<BRepSolid> = read_step_from_buffer(&step).unwrap();
        assert_eq!(imported.len(), 1);
        let body = &imported[0];
        assert_eq!(body.topology.solid_faces(body.solid_id).count(), 8);
    }
}
