//! Construction records on a rounded rectangular box. No derivative query
//! is needed to know which walls generated a face or a trim.
use solidgrad::Solid;
use solidgrad_core::{Expr, NodeOp, Program, ProgramSpec};
use solidgrad_fillet::history::{Generator, HistoryError, Space};
use solidgrad_geom::{Plane, SurfaceKind};
use solidgrad_tessellate::{
    frozen::{capture_plan, topology_signature},
    TessellationParams,
};
use std::collections::{HashMap, HashSet};

fn program() -> Program {
    let p = Expr::param;
    Program::from_spec(ProgramSpec {
        num_params: 10,
        param_names: vec![],
        output: 3,
        nodes: vec![
            NodeOp::Cube {
                sx: p(0),
                sy: p(1),
                sz: p(2),
            },
            NodeOp::Rotate {
                target: 0,
                x_deg: p(3),
                y_deg: p(4),
                z_deg: p(5),
            },
            NodeOp::Translate {
                target: 1,
                x: p(6),
                y: p(7),
                z: p(8),
            },
            NodeOp::Fillet {
                target: 2,
                radius: p(9),
            },
        ],
    })
    .unwrap()
}

#[test]
fn wall_corner_links_survive_rigid_poses_and_welding() {
    let program = program();
    let controls = [
        [10., 10., 10., 0., 0., 0., 0., 0., 0., 1.5],
        [12., 7., 9., 31., 51., -99., -4., 16., 3., 0.3],
        [1., 1., 1., 90., -90., 180., 2., 3., 4., 0.05],
        [100., 314., 200., 5., 22., 41., 200., -80., 40., 35.],
    ];
    let mut state = 0xa5_f111_u64;
    let mut random = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((state >> 32) as f64) / (1_u64 << 32) as f64
    };
    let seeded = (0..16).map(|_| {
        [
            5. + 10. * random(),
            5. + 10. * random(),
            5. + 10. * random(),
            360. * random() - 180.,
            360. * random() - 180.,
            360. * random() - 180.,
            20. * random() - 10.,
            20. * random() - 10.,
            20. * random() - 10.,
            0.1 + 2. * random(),
        ]
    });
    for (case, theta) in controls.into_iter().chain(seeded).enumerate() {
        let ordinary = program.build_all_solids(&theta).unwrap();
        let build = program.build_with_history(&theta).unwrap();
        let h = build.box_fillet(3).unwrap();
        let stock = build.solids()[2].as_brep().unwrap();
        let body = build.solids()[3].as_brep().unwrap();
        let other = ordinary[3].as_brep().unwrap();
        let t = &body.topology;
        assert_eq!(topology_signature(body), topology_signature(other));
        assert_eq!((h.patches().len(), h.trims().len()), (26, 24));
        assert_eq!(h.radius(), theta[9]);
        let span = theta[0].min(theta[1]).min(theta[2]) - 2. * theta[9];
        assert!((h.minimum_span() - span).abs() < 1e-10);
        assert_eq!(build.box_fillet(2).unwrap_err(), HistoryError::Unsupported);
        let mut unique = HashSet::new();
        let mut incidence = HashMap::new();
        for patch in h.patches() {
            assert!(unique.insert(patch.output));
            assert_eq!(patch.output.space(), Space::Output);
            assert_eq!(h.origin(patch.output), Some(patch.generator));
            let face = &t.faces[patch.output.key()];
            let (kind, slot) = match patch.generator {
                Generator::Wall(wall) => {
                    assert_eq!(wall.space(), Space::Stock);
                    assert_eq!(h.origin(wall), None);
                    (SurfaceKind::Plane, 0)
                }
                Generator::Strip { edge, walls, .. } => {
                    assert_eq!(
                        stock.topology.edge_faces(edge),
                        (Some(walls[0].key()), Some(walls[1].key()))
                    );
                    (SurfaceKind::Cylinder, 1)
                }
                Generator::Corner { vertex, walls } => {
                    let keys = walls.map(|w| h.trim(w, vertex).unwrap());
                    assert_eq!(t.loop_vertices(face.outer_loop), keys);
                    (SurfaceKind::Sphere, 2)
                }
            };
            assert_eq!(
                body.geometry.surfaces[face.surface_index].surface_type(),
                kind
            );
            for v in t.loop_vertices(face.outer_loop) {
                let counts = incidence.entry(v).or_insert([0; 3]);
                counts[slot] += 1;
            }
        }
        let mut worst = 0_f64;
        for trim in h.trims() {
            assert_eq!(incidence.remove(&trim.output), Some([1, 2, 1]));
            // A trim lies in its own stock plane and one radius inward
            // from the other two planes incident at the source corner.
            let point = t.vertices[trim.output].point;
            let mut incident = 0;
            for (id, f) in &stock.topology.faces {
                if !stock
                    .topology
                    .loop_vertices(f.outer_loop)
                    .contains(&trim.corner)
                {
                    continue;
                }
                incident += 1;
                let plane = stock.geometry.surfaces[f.surface_index]
                    .as_any()
                    .downcast_ref::<Plane>()
                    .unwrap();
                let distance = (point - plane.origin).dot(*plane.normal_dir.as_ref());
                let expected = if id == trim.wall.key() { 0. } else { -theta[9] };
                worst = worst.max((distance - expected).abs());
            }
            assert_eq!(incident, 3);
        }
        assert!(incidence.is_empty() && worst < 1e-10);
        let params = TessellationParams {
            circle_segments: 24,
            height_segments: 2,
            ..Default::default()
        };
        let plan = capture_plan(body, &params).unwrap();
        let reference = capture_plan(other, &params).unwrap();
        assert_eq!(plan.base_positions, reference.base_positions);
        assert_eq!(plan.triangles, reference.triangles);
        assert_eq!(plan.corners, reference.corners);
        assert_eq!(plan.triangle_faces, reference.triangle_faces);
        assert_eq!(plan.attr_triangles, reference.attr_triangles);
        println!(
            "history,{case},{},{},{},{worst:e},{}",
            theta[9],
            h.minimum_span(),
            plan.nodes.len(),
            plan.triangles.len()
        );
    }
}

#[test]
fn keys_are_scoped_and_unsupported_shapes_keep_their_solid() {
    let p = program();
    let theta = [10., 10., 10., 0., 0., 0., 0., 0., 0., 1.5];
    let a = p.build_with_history(&theta).unwrap();
    let b = p.build_with_history(&theta).unwrap();
    let old = a.box_fillet(3).unwrap();
    let new = b.box_fillet(3).unwrap();
    for patch in old.patches() {
        assert!(new.origin(patch.output).is_none());
    }
    for t in old.trims() {
        assert!(new.trim(t.wall, t.corner).is_none());
    }
    let cylinder = Solid::cylinder(4., 8., 32);
    let (body, record) = cylinder.fillet_recorded(0.5).unwrap();
    assert_eq!(record.unwrap_err(), HistoryError::Unsupported);
    assert_eq!(
        topology_signature(body.as_brep().unwrap()),
        topology_signature(cylinder.fillet(0.5).unwrap().as_brep().unwrap())
    );
}

#[test]
fn radius_contact_does_not_issue_a_partial_history() {
    for angle in [0., 23.] {
        let stock = Solid::cube(10., 10., 10.).rotate(angle, angle, angle);
        for r in [4.9999, 5., 5.0001] {
            let plain = stock.fillet(r);
            let recorded = stock.fillet_recorded(r);
            assert_eq!(plain.is_ok(), recorded.is_ok());
            assert_eq!(plain.is_ok(), r < 5.);
            match recorded {
                Ok((_, h)) => {
                    let span = h.unwrap().minimum_span();
                    assert!((span - 0.0002).abs() < 1e-10);
                    println!("limit,{angle},{r},accepted,{span:e}");
                }
                Err(e) => {
                    assert_eq!(plain.err().unwrap().to_string(), e.to_string());
                    println!("limit,{angle},{r},refused,");
                }
            }
        }
    }
}
