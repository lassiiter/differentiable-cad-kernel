//! Distances, extents and walls on exact surfaces.

mod common;
use common::build;
use solidgrad_kernel::{Body, Solid, Var};

fn part(name: &str, values: &[f64]) -> Solid {
    build(name, &Var::parameters(values)).unwrap()
}

/// Points just off a surface are that far from it. Beside a curved rim the flat
/// pieces of the search leave parts of a face out.
#[test]
fn points_just_off_a_face_find_it() {
    let parts: [(&str, &[f64]); 4] = [
        ("drilled_sharp_cone", &[10.0, 25.0, 2.0]),
        ("blended_boss", &[20.0, 8.0, 3.0]),
        ("pointed_ball", &[3.0, 0.0, 9.0, 360.0]),
        ("spring", &[1.0, 6.0, 10.0, 2.3]),
    ];
    let off = 1e-5;
    for (name, values) in parts {
        let solid = part(name, values);
        let body = Body::new(&solid).unwrap();
        let mesh = solid.mesh(150).unwrap();
        let count = mesh.triangles.len();
        for t in (0..count).step_by(count / 100 + 1) {
            let corners = mesh.triangles[t].map(|i| mesh.positions[i as usize]);
            let middle = [0, 1, 2].map(|i| corners.iter().map(|c| c[i]).sum::<f64>() / 3.0);
            let face = &solid.faces[mesh.triangle_faces[t] as usize];
            let foot = solid.surfaces[face.surface].shape.project(&middle);
            for side in [off, -off] {
                let step = side * face.sense - foot.distance;
                let p = [0, 1, 2].map(|i| middle[i] + step * foot.normal[i]);
                let got = body.signed(&p).unwrap().size;
                assert!((got - side).abs() < 1e-8, "{name} at {p:?}: {got}");
            }
        }
    }
}

/// The wire of a spring is round, so its thickness has endless equal lines.
#[test]
fn wall_of_a_spring_is_its_wire() {
    let solid = part("spring", &[1.0, 6.0, 10.0, 2.3]);
    let wall = Body::new(&solid).unwrap().thinnest(0.5).unwrap().unwrap();
    assert!((wall.size - 2.0).abs() < 1e-9);
    let rates: Vec<f64> = wall.rates.iter().map(|r| r.unwrap()).collect();
    assert!((rates[0] - 2.0).abs() < 1e-7, "{rates:?}");
    assert!(rates[1..].iter().all(|r| r.abs() < 1e-7), "{rates:?}");
}
