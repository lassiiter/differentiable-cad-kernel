//! Resolve proximity before filtering for edges the planar loft can build.
//! A through cut represents each circular rim by a chain of short arcs.
//! Distances to chords (or to their endpoints) can reverse the winner.

use super::blend_loft::ResolvedEdge;
use super::topology::EdgeInfo;
use vcad_kernel_geom::{CylinderSurface, Plane, Surface};
use vcad_kernel_math::{Point3, Vec3};
use vcad_kernel_primitives::BRepSolid;

fn segment(p: Point3, a: Point3, b: Point3) -> f64 {
    let d = b - a;
    let t = ((p - a).dot(d) / d.norm_squared()).clamp(0., 1.);
    (p - (a + d * t)).norm()
}

/// A perpendicular section is circular. A parallel cut traces a straight
/// generator. An oblique plane cuts an ellipse and needs a separate solver.
fn section(
    plane: &Plane,
    cylinder: &CylinderSurface,
    p: Point3,
    a: Point3,
    b: Point3,
    closed: bool,
) -> Option<f64> {
    let axis = *cylinder.axis.as_ref();
    let normal = *plane.normal_dir.as_ref();
    if normal.cross(axis).norm() > 1e-10 {
        return (!closed
            && normal.dot(axis).abs() < 1e-10
            && (b - a).cross(axis).norm() <= 1e-9 * (b - a).norm())
        .then(|| segment(p, a, b));
    }
    let center = cylinder.center + axis * (a - cylinder.center).dot(axis);
    let (u, v) = (a - center, b - center);
    let radius = cylinder.radius.abs();
    if v.dot(axis).abs() > 1e-7
        || (u.norm() - radius).abs() > 1e-7
        || (v.norm() - radius).abs() > 1e-7
    {
        return None;
    }
    arc_distance(center, axis, p, a, b, closed)
}

fn arc_distance(
    center: Point3,
    axis: Vec3,
    p: Point3,
    a: Point3,
    b: Point3,
    closed: bool,
) -> Option<f64> {
    let (u, v) = (a - center, b - center);
    let radius = u.norm();
    let w = p - center;
    let h = w.dot(axis);
    let radial = w - axis * h;
    if !closed {
        // As in edge sampling, use the bounded minor arc. Opposite
        // endpoints cannot establish which semicircle was intended.
        let sense = u.cross(v).dot(axis);
        if sense.abs() <= 1e-12 * radius * radius {
            return None;
        }
        if u.cross(radial).dot(axis) * sense < 0. || radial.cross(v).dot(axis) * sense < 0. {
            return Some((p - a).norm().min((p - b).norm()));
        }
    }
    Some(h.hypot(radial.norm() - radius))
}

pub(super) fn planar_near(
    brep: &BRepSolid,
    edges: &[EdgeInfo],
    point: Point3,
) -> Result<Vec<ResolvedEdge>, &'static str> {
    let (best, distance, curved) = nearest(brep, edges, point, None)?;
    if curved.is_finite() && curved <= distance + 1e-9 {
        return Err("near selection reaches a curved boundary at least as close as any planar edge. This blend cannot finish that boundary");
    }
    Ok(best.into_iter().collect())
}

/// Ignore the two rims of a certified bore when comparing them with
/// the exterior. All remaining candidates obey the same distance rule.
pub(super) fn nearest(
    brep: &BRepSolid,
    edges: &[EdgeInfo],
    point: Point3,
    skip_wall: Option<usize>,
) -> Result<(Option<ResolvedEdge>, f64, f64), &'static str> {
    const UNKNOWN: &str = "near selection cannot certify the distance to a curved boundary";
    let t = &brep.topology;
    if edges.len() != t.edges.len() || 2 * edges.len() != t.half_edges.len() {
        return Err("near selection requires paired manifold edges");
    }
    let surface = |face| -> &dyn Surface { &*brep.geometry.surfaces[t.faces[face].surface_index] };
    let mut best = None;
    let mut distance = f64::INFINITY;
    let mut curved = f64::INFINITY;
    for e in edges {
        if e.face_a == e.face_b
            || [e.face_a, e.face_b]
                .iter()
                .any(|&face| Some(t.faces[face].surface_index) == skip_wall)
        {
            continue; // periodic seam
        }
        let a = t.vertices[e.v_start].point;
        let b = t.vertices[e.v_end].point;
        // A certified band has two complete circular rails. Distances
        // to their chords can pick a different opening. The periodic
        // seam was excluded above. This also applies when selecting a planar edge.
        let pair = [
            t.faces[e.face_a].surface_index,
            t.faces[e.face_b].surface_index,
        ];
        if let Some([_, wall, _]) = t.bore_finishes().find(|f| pair.contains(&f[2])) {
            let c = brep.geometry.surfaces[wall]
                .as_any()
                .downcast_ref::<CylinderSurface>()
                .ok_or(UNKNOWN)?;
            let axis = *c.axis.as_ref();
            let v = point - a;
            let r = (a - c.center).cross(axis).norm();
            curved = curved.min(v.dot(axis).hypot((point - c.center).cross(axis).norm() - r));
            continue;
        }
        if let Some(chain) = t.drilled_chain {
            // Both longitudinal rails and round transitions are bounded
            // quarter circles. Use the same centers as STEP and meshing.
            let he = t.edges[e.edge_id].half_edge;
            if let Some((center, _)) =
                vcad_kernel_primitives::drilled_quarter(t, &brep.geometry, he)
            {
                let axis = (a - center).cross(b - center).normalize();
                curved = curved.min(arc_distance(center, axis, point, a, b, false).ok_or(UNKNOWN)?);
                continue;
            }
            // Between a planar bevel and its corner cone the common
            // generator is straight. It competes but cannot be selected.
            if pair.iter().all(|i| (chain.base..chain.base + 8).contains(i))
                && brep.geometry.surfaces[chain.base].as_any().is::<Plane>()
            {
                curved = curved.min(segment(point, a, b));
                continue;
            }
        }
        let (left, right) = (surface(e.face_a), surface(e.face_b));
        let planes = (
            left.as_any().downcast_ref::<Plane>(),
            right.as_any().downcast_ref::<Plane>(),
        );
        let (plane, other) = match planes {
            (Some(_), Some(_)) => {
                if (b - a).norm_squared() < 1e-18 {
                    continue;
                }
                let d = segment(point, a, b);
                if d < distance {
                    distance = d;
                    best = Some(ResolvedEdge {
                        edge_id: e.edge_id,
                        flip: (point - b).norm_squared() < (point - a).norm_squared(),
                    });
                }
                continue;
            }
            (Some(plane), None) => (plane, right),
            (None, Some(plane)) => (plane, left),
            _ => return Err(UNKNOWN),
        };
        let d = other
            .as_any()
            .downcast_ref::<CylinderSurface>()
            .and_then(|c| section(plane, c, point, a, b, e.v_start == e.v_end))
            .ok_or(UNKNOWN)?;
        curved = curved.min(d);
    }
    Ok((best, distance, curved))
}
