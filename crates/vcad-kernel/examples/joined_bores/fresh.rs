//! Read back the two rail chains from the placed solid, including
//! both uses of each junction. Preserve actual indices for comparison.
use super::*;
use vcad_kernel_geom::CylinderSurface;
use vcad_kernel_topo::Orientation;

pub(super) fn sample(part: &Solid) -> Value {
    let b = part.as_brep().unwrap();
    let t = &b.topology;
    let mut walls = Vec::new();
    for face in t.solid_faces(b.solid_id) {
        let f = &t.faces[face];
        if f.orientation != Orientation::Reversed {
            continue;
        }
        let Some(c) = b.geometry.surfaces[f.surface_index]
            .as_any()
            .downcast_ref::<CylinderSurface>()
        else {
            continue;
        };
        let axis = *c.axis.as_ref();
        let fields: Vec<_> = t
            .loop_vertices(f.outer_loop)
            .into_iter()
            .map(|v| {
                let p = t.vertices[v].point;
                let d = p - c.center;
                let n = (axis * d.dot(axis) - d).normalize();
                [p.x, p.y, p.z, n.x, n.y, n.z]
            })
            .collect();
        walls.push(fields);
    }
    let mut row = json!({"walls":walls});
    for n in [24, 48] {
        let m = part.to_mesh(n);
        let q = vcad_kernel_booleans::mesh_report(&m);
        row[n.to_string()] = json!({"indices":m.indices,"faces":m.face_ids,
            "vertices":m.vertices.len()/3,"open":q.open_edges,"overused":q.overused_edges,"mass":q.signed_volume});
    }
    row
}
