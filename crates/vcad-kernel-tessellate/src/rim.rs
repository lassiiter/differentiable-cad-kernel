//! Two circular rails bounded by the intersections of neighboring tori.
//! The endpoints change longitude with the tube angle. Constant-u columns
//! would leave a gap along every shared trim.
use super::*;
use vcad_kernel_geom::{RimIntersection, TorusSurface};

pub(super) fn grid(
    topo: &Topology,
    geom: &GeometryStore,
    id: FaceId,
    n_v: usize,
    reversed: bool,
    precise: Option<&mut Vec<Point3>>,
) -> Option<TriangleMesh> {
    let face = &topo.faces[id];
    let torus = |f: FaceId| {
        geom.surfaces[topo.faces[f].surface_index]
            .as_any()
            .downcast_ref::<TorusSurface>()
    };
    let a = torus(id)?;
    let count = topo.loop_len(face.outer_loop);
    if count < 6 || count % 2 != 0 || !face.inner_loops.is_empty() {
        return None;
    }
    let n = count / 2;
    let he: Vec<_> = topo.loop_half_edges(face.outer_loop).collect();
    let pt = |i: usize| topo.vertices[topo.half_edges[he[i]].origin].point;
    let seam = |i: usize| {
        let other = topo.half_edges[he[i]].twin?;
        let b = torus(topo.loops[topo.half_edges[other].loop_id?].face?)?;
        RimIntersection::between(a, b, pt(i), pt((i + 1) % count))
    };
    let (left, from_cap) = seam(count - 1)?;
    let (right, other) = seam(n - 1)?;
    if from_cap == other {
        return None;
    }
    // The last half-edge goes from the second rail back to the first.
    let mut rows = Vec::with_capacity(n_v + 1);
    for j in 0..=n_v {
        let f = if from_cap { j } else { n_v - j } as f64 / n_v as f64;
        let l = left.sample(f).0;
        let r = right.sample(f).0;
        let u = torus_uv(a, &l).0;
        let span = (torus_uv(a, &r).0 - u + PI).rem_euclid(2. * PI) - PI;
        rows.push((l, r, u, span, f * PI * 0.5));
    }
    let mut mesh = TriangleMesh::new();
    let mut points = Vec::with_capacity(n * (n_v + 1));
    for i in 0..n {
        for (j, &(l, r, u, span, v)) in rows.iter().enumerate() {
            let uv = Point2::new(u + span * i as f64 / (n - 1) as f64, v);
            let candidate = a.evaluate(uv);
            let point = if j == 0 || j == n_v {
                let anchor = pt(if j == 0 { i } else { count - 1 - i });
                // Require the equal-angle rails made by the rim builder.
                if (anchor - candidate).norm() > 1e-7 {
                    return None;
                }
                anchor
            } else if i == 0 {
                l
            } else if i + 1 == n {
                r
            } else {
                candidate
            };
            points.push(point);
            let mut normal = *a.normal(uv);
            if reversed {
                normal = -normal;
            }
            mesh.vertices
                .extend([point.x as f32, point.y as f32, point.z as f32]);
            mesh.normals
                .extend([normal.x as f32, normal.y as f32, normal.z as f32]);
        }
    }
    if let Some(output) = precise {
        output.extend(points);
    }
    torus_grid_indices(a, mesh, n, n_v, reversed)
}
