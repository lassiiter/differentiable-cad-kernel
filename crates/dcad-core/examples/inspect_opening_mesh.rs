//! Measure signed chart areas on ordinary f32 meshes after a rigid rotation.
//! Matches the fixtures in scripts/probe_opening_widths.py.
use dcad_core::{Expr, NodeOp, Program, ProgramSpec};
use serde_json::{json, Value};
use vcad_kernel_math::{Point2, Point3};
use vcad_kernel_tessellate::{tessellate_brep_with, tessellate_solid, TessellationParams};
use vcad_kernel_topo::Orientation;

fn measure(width: f64, gap: f64, circle: bool, n: u32, details: bool) -> Value {
    let c = Expr::constant;
    let tool = if circle {
        NodeOp::Cylinder {
            radius: c(2.),
            height: c(30.),
            segments: 32,
        }
    } else {
        NodeOp::Cube {
            sx: c(4.),
            sy: c(4.),
            sz: c(30.),
        }
    };
    let program = Program::from_spec(ProgramSpec {
        num_params: 1,
        param_names: vec!["x".into()],
        nodes: vec![
            NodeOp::BicubicBlock {
                sx: c(width),
                sy: c(10.),
                sz: c(8.),
                offsets: std::array::from_fn(|_| c(2.)),
            },
            tool,
            NodeOp::Translate {
                target: 1,
                x: Expr::param(0),
                y: c(if circle { 5. } else { 3. }),
                z: c(-5.),
            },
            NodeOp::Difference { a: 0, b: 2 },
            NodeOp::Rotate {
                target: 3,
                x_deg: c(25.),
                y_deg: c(0.),
                z_deg: c(-30.),
            },
        ],
        output: 4,
    })
    .unwrap();
    let x = width - 2. - gap;
    let b = program
        .build_brep(&[if circle { x } else { x - 2. }])
        .unwrap();
    let top = b.topology.trimmed_patch.unwrap();
    let face = &b.topology.faces[top];
    let id = b
        .topology
        .solid_faces(b.solid_id)
        .position(|f| f == top)
        .unwrap() as u32;
    let roof = &b.geometry.surfaces[face.surface_index];
    let ((u0, u1), (v0, v1)) = roof.domain();
    let origin = roof.evaluate(Point2::new(u0, v0));
    let u = roof.evaluate(Point2::new(u1, v0)) - origin;
    let v = roof.evaluate(Point2::new(u0, v1)) - origin;
    let mut axis = u.cross(v).normalize();
    if face.orientation == Orientation::Reversed {
        axis = -axis;
    }
    let params = TessellationParams::from_segments(n);
    let plain = tessellate_solid(&b, &params);
    let mesh = tessellate_brep_with(&b, params);
    let point = |i: u32| {
        let p = &mesh.vertices[3 * i as usize..];
        Point3::new(p[0] as f64, p[1] as f64, p[2] as f64)
    };
    assert_eq!(mesh.num_triangles(), mesh.face_ids.len());
    // On a graph block the original six support surfaces are copied
    // first, then the opening walls are appended. Tag roof nodes by
    // the side walls sharing them, independently of triangle order.
    let surfaces: Vec<_> = b
        .topology
        .solid_faces(b.solid_id)
        .map(|f| b.topology.faces[f].surface_index)
        .collect();
    let mut shared = vec![0; mesh.num_vertices()];
    for (t, &owner) in mesh.indices.chunks_exact(3).zip(&mesh.face_ids) {
        if owner == id {
            continue;
        }
        let kind = if surfaces[owner as usize] < 6 { 1 } else { 2 };
        for &i in t {
            shared[i as usize] |= kind;
        }
    }
    let mut counts = [0; 4];
    let mut areas = Vec::new();
    for (t, &owner) in mesh.indices.chunks_exact(3).zip(&mesh.face_ids) {
        if owner != id {
            continue;
        }
        let (a, b, c) = (point(t[0]), point(t[1]), point(t[2]));
        let area = (b - a).cross(c - a).dot(axis) / 2.;
        if area <= 0. {
            let region = t.iter().fold(0, |tags, &i| tags | shared[i as usize]);
            counts[region] += 1;
        }
        areas.push(area);
    }
    assert!(!areas.is_empty());
    let mut row = json!({
        "width_mm": width, "gap_mm": gap, "circle": circle, "segments": n,
        "same_buffers": mesh.vertices == plain.vertices && mesh.indices == plain.indices,
        "boundary": mesh.boundary_edges().len(), "nonmanifold":mesh.non_manifold_edges().len(),
        "roof_triangles": areas.len(),
        "nonpositive": areas.iter().filter(|&&a| a <= 0.).count(),
        "min_projected_mm2": areas.into_iter().reduce(f64::min).unwrap(),
    });
    if details {
        row["nonpositive_by_boundary"] = json!({
            "interior": counts[0], "outer": counts[1], "rim": counts[2], "both": counts[3]
        });
    }
    row
}

fn main() {
    let details = std::env::args().any(|a| a == "--details");
    let mut rows = vec![];
    for width in [8., 12., 20., 24., 30., 40., 60.] {
        for gap in [3.1e-5, 1.1e-5] {
            for circle in [false, true] {
                for n in [24, 48] {
                    rows.push(measure(width, gap, circle, n, details));
                }
            }
        }
    }
    println!("{}", serde_json::to_string_pretty(&rows).unwrap());
}
