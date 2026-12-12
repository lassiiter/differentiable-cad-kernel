//! Planar stock and convex polygonal through openings. Use the cap
//! cycles as profiles only after proving every connecting side quad.
use super::{append_ring, convex, Arc, Piece, EPS};
use crate::BlendError;
use std::collections::{HashMap, HashSet};
use vcad_kernel_geom::{GeometryStore, Plane};
use vcad_kernel_math::Vec3;
use vcad_kernel_primitives::BRepSolid;
use vcad_kernel_topo::{FaceId, Orientation, ShellType, Topology, VertexId};

struct Section {
    axis: Vec3,
    height: f64,
    outer: Vec<Piece>,
    openings: Vec<Vec<Piece>>,
}

fn section(b: &BRepSolid) -> Option<Section> {
    let t = &b.topology;
    let solid = &t.solids[b.solid_id];
    if !solid.void_shells.is_empty() {
        return None;
    }
    let faces = &t.shells[solid.outer_shell].faces;
    let mut caps = Vec::new();
    let mut sides = HashMap::new();
    let plane = |id: FaceId| {
        b.geometry.surfaces[t.faces[id].surface_index]
            .as_any()
            .downcast_ref::<Plane>()
    };
    let normal = |id: FaceId| -> Option<Vec3> {
        let n = *plane(id)?.normal_dir.as_ref();
        Some(if t.faces[id].orientation == Orientation::Reversed {
            -n
        } else {
            n
        })
    };
    let edge = |u: VertexId, v: VertexId| (u.min(v), u.max(v));
    for &id in faces {
        let f = &t.faces[id];
        if !f.inner_loops.is_empty() {
            caps.push(id);
            continue;
        }
        if t.loop_len(f.outer_loop) != 4 {
            return None;
        }
        for he in t.loop_half_edges(f.outer_loop) {
            let e = &t.half_edges[he];
            sides
                .entry(edge(e.origin, t.half_edge_dest(he)))
                .or_insert_with(Vec::new)
                .push((id, he));
        }
    }
    let &[top, bottom] = caps.as_slice() else {
        return None;
    };
    let axis = normal(top)?;
    let hi = &t.faces[top];
    let lo = &t.faces[bottom];
    let height = (plane(top)?.origin - plane(bottom)?.origin).dot(axis);
    if height <= EPS
        || (axis + normal(bottom)?).norm() > 1e-9
        || hi.inner_loops.len() != lo.inner_loops.len()
    {
        return None;
    }
    let mut lower = HashMap::new();
    for ring in std::iter::once(lo.outer_loop).chain(lo.inner_loops.iter().copied()) {
        for he in t.loop_half_edges(ring) {
            let e = &t.half_edges[he];
            if lower
                .insert(edge(e.origin, t.half_edge_dest(he)), ring)
                .is_some()
            {
                return None;
            }
        }
    }
    let mut used = HashSet::new();
    let mut profiles = Vec::new();
    for ring in std::iter::once(hi.outer_loop).chain(hi.inner_loops.iter().copied()) {
        let outer = ring == hi.outer_loop;
        let mut opposite = None;
        let mut profile = Vec::new();
        for he in t.loop_half_edges(ring) {
            let u = t.half_edges[he].origin;
            let v = t.half_edge_dest(he);
            // A Boolean can leave the cap edge unpaired. Match by exact
            // vertex IDs and check the wall orientation independently.
            let &[(id, side)] = sides.get(&edge(u, v))?.as_slice() else {
                return None;
            };
            if !used.insert(id) {
                return None;
            }
            let a = t.half_edges[side].next?;
            let back = t.half_edges[a].next?;
            let p = t.vertices[u].point - axis * height;
            let q = t.vertices[v].point - axis * height;
            let (mut s, mut z) = (t.half_edges[back].origin, t.half_edge_dest(back));
            if t.half_edges[side].origin == u {
                std::mem::swap(&mut s, &mut z);
            }
            let low = lower.remove(&edge(s, z))?;
            if (low == lo.outer_loop) != outer
                || *opposite.get_or_insert(low) != low
                || (t.vertices[s].point - p).norm() > 1e-8
                || (t.vertices[z].point - q).norm() > 1e-8
                || (p - plane(bottom)?.origin).dot(axis).abs() > 1e-8
                || (q - p).norm() <= EPS
            {
                return None;
            }
            let n = (q - p).cross(axis).normalize();
            if (normal(id)? - n).norm() > 1e-9 || (p - plane(id)?.origin).dot(n).abs() > 1e-8 {
                return None;
            }
            profile.push(Piece::Line {
                start: p,
                normal: if outer { n } else { -n },
            });
        }
        if profile.len() < 3 || t.loop_len(opposite?) != profile.len() {
            return None;
        }
        profiles.push(profile);
    }
    if !lower.is_empty() || used.len() + 2 != faces.len() {
        return None;
    }
    Some(Section {
        axis,
        height,
        outer: profiles.remove(0),
        openings: profiles,
    })
}

fn gap(a: &[Piece], b: &[Piece]) -> f64 {
    // Require a separating axis before measuring the Euclidean distance.
    let separates = |p: &[Piece], q: &[Piece]| {
        p.iter().any(|line| {
            let v = line.start();
            q.iter()
                .all(|other| (other.start() - v).dot(line.normal(v)) > 0.)
        })
    };
    if !separates(a, b) && !separates(b, a) {
        return 0.;
    }
    let distance = |p: &[Piece], q: &[Piece]| {
        let mut d = f64::INFINITY;
        for i in 0..p.len() {
            let v = p[i].start();
            let e = p[(i + 1) % p.len()].start() - v;
            for other in q {
                let x = other.start() - v;
                d = d.min((x - e * (x.dot(e) / e.norm_squared()).clamp(0., 1.)).norm());
            }
        }
        d
    };
    distance(a, b).min(distance(b, a))
}

pub(crate) fn build(b: &BRepSolid, r: f64) -> Option<Result<BRepSolid, BlendError>> {
    let Section {
        axis,
        height,
        outer,
        openings,
    } = section(b)?;
    if r <= EPS {
        return None;
    }
    let rounded = convex(&outer, axis, r)?;
    // The void at the cap is the eroded polygon expanded by a disk
    // of radius 2r. Opposite diagonal corners can clear even when the
    // original tips have less than 2r between them.
    let mut clearance = height - 2. * r;
    let mut cores = Vec::<Vec<Piece>>::new();
    let mut rims = Vec::new();
    for profile in &openings {
        let void = convex(profile, -axis, r)?;
        let core: Vec<_> = void
            .iter()
            .filter_map(|&piece| match piece {
                Piece::Line { start, normal } => Some(Piece::Line {
                    start: start - normal * r,
                    normal,
                }),
                Piece::Curve(_) => None,
            })
            .collect();
        for point in &core {
            for line in &outer {
                let p = line.start();
                clearance = clearance.min((p - point.start()).dot(line.normal(p)) - 3. * r);
            }
        }
        for other in &cores {
            clearance = clearance.min(gap(other, &core) - 4. * r);
        }
        cores.push(core);
        rims.push(void);
    }
    if clearance <= EPS {
        return Some(Err(BlendError::DoesNotFit(format!(
            "fillet radius {r} mm leaves insufficient clearance around polygonal openings. \
             The remaining gap is {clearance:.6} mm and must exceed {EPS:.6} mm"
        ))));
    }
    let mut t = Topology::new();
    let mut g = GeometryStore::new();
    let mut faces = Vec::new();
    let mut caps = [None; 2];
    append_ring(
        &rounded, axis, height, r, &mut t, &mut g, &mut faces, &mut caps,
    )?;
    for void in rims {
        // Round the void as a positive polygon in the opposite frame.
        // In the material frame the side normals point into the void,
        // and the corner arcs sweep clockwise. The cap rail expands.
        let rim: Vec<_> = void
            .into_iter()
            .map(|piece| match piece {
                Piece::Line { start, normal } => Piece::Line {
                    start,
                    normal: -normal,
                },
                Piece::Curve(a) => Piece::Curve(Arc {
                    sweep: -a.sweep,
                    ..a
                }),
            })
            .collect();
        append_ring(&rim, axis, height, r, &mut t, &mut g, &mut faces, &mut caps)?;
    }
    let shell = t.add_shell(faces, ShellType::Outer);
    let solid_id = t.add_solid(shell);
    Some(Ok(BRepSolid {
        topology: t,
        geometry: g,
        solid_id,
    }))
}

#[cfg(test)]
mod tests {
    use crate::{BlendError, Solid};
    use vcad_kernel_tessellate::{
        frozen::{capture_plan, evaluate_plan},
        manifold::check_manifold,
        tessellate_brep, TessellationParams,
    };

    fn pair(x: f64, y: f64) -> Solid {
        let plate = Solid::cube(48., 32., 12.).translate(-24., -16., 0.);
        let tool = Solid::cube(10., 8., 16.).translate(x - 5., y - 4., -2.);
        let other = Solid::cube(8., 12., 16.).translate(6., -8., -2.);
        plate
            .try_difference(&tool)
            .unwrap()
            .try_difference(&other)
            .unwrap()
    }

    #[test]
    fn polygonal_openings_keep_cap_topology_and_volume() {
        let raw = pair(-7., 2.);
        let before = &raw.as_brep().unwrap().topology;
        assert_eq!(before.edges.len(), 36);
        for (h, e) in &before.half_edges {
            let twin = e.twin.unwrap();
            assert_eq!(before.half_edges[twin].twin, Some(h));
            assert_eq!(before.half_edge_dest(twin), e.origin);
        }
        let (result, report) = raw.fillet_reported(1.);
        let rounded = result.unwrap();
        assert_eq!(report.requested, 36);
        assert_eq!(report.requested, report.applied);
        let v = rounded.signed_volume();
        assert!((v - 16230.617040).abs() < 8., "rounded volume {v}");
        let b = rounded.as_brep().unwrap();
        let t = &b.topology;
        assert_eq!(
            t.faces
                .values()
                .filter(|f| f.inner_loops.len() == 2)
                .count(),
            2
        );
        for (h, e) in &t.half_edges {
            let twin = e.twin.unwrap();
            assert_eq!(t.half_edges[twin].twin, Some(h));
            assert_eq!(t.half_edge_dest(twin), e.origin);
        }
        for n in [32, 96] {
            assert!(check_manifold(&tessellate_brep(b, n)).is_manifold());
            let plan = capture_plan(b, &TessellationParams::from_segments(n)).unwrap();
            assert_eq!(evaluate_plan(b, &plan).unwrap().open_edge_count(), 0);
        }
    }

    #[test]
    fn rotated_cut_keeps_split_cap_edges_without_slivers() {
        use vcad_kernel_math::{Dir3, Point3, Transform, Vec3};

        let axis = Dir3::new_normalize(Vec3::new(1., -2., 3.));
        let stock = Solid::cube(48., 32., 12.).translate(-24., -16., 0.);
        let tool = Solid::cube(10., 8., 16.).translate(-12., -2., -2.);
        for angle in [
            1e-5_f64, -1e-4, 31., 48.5, 90., 115.2, 144.3, -44.9, 179.999, 180.,
        ] {
            let rot = Transform::rotation_about_axis(&axis, angle.to_radians());
            let part = stock
                .apply_transform(&rot)
                .try_difference(&tool.apply_transform(&rot))
                .unwrap();
            let b = part.as_brep().unwrap();
            let plan = capture_plan(b, &TessellationParams::from_segments(128)).unwrap();
            // One rim starts on z=0. Even a small tilt moves the points
            // off that plane and must survive the Boolean split.
            for x in [-12., -2.] {
                for y in [-2., 6.] {
                    for z in [0., 12.] {
                        let p = rot.apply_point(&Point3::new(x, y, z));
                        assert!(
                            plan.base_positions.iter().any(|q| (*q - p).norm() < 1e-9),
                            "angle {angle}, missing rim corner {p:?}"
                        );
                    }
                }
            }
            for tri in &plan.triangles {
                let [a, b, c] = tri.map(|i| plan.base_positions[i as usize]);
                let area = (b - a).cross(c - a).norm() / 2.;
                assert!(area > 1e-12, "angle {angle}, area {area}, indices {tri:?}");
            }
            assert_eq!(evaluate_plan(b, &plan).unwrap().open_edge_count(), 0);
        }
    }

    #[test]
    fn polygonal_openings_retain_dense_corner_samples() {
        let rounded = pair(-7., 2.).fillet(1.).unwrap();
        let b = rounded.as_brep().unwrap();
        for n in [192, 256] {
            let plan = capture_plan(b, &TessellationParams::from_segments(n)).unwrap();
            // At 256 segments the first ring has neighbors only 0.00060 mm apart.
            let theta = std::f64::consts::TAU / n as f64;
            let count = plan
                .base_positions
                .iter()
                .filter(|p| {
                    p.x >= 23. - 1e-8
                        && p.y >= 15. - 1e-8
                        && (p.z - 11. - theta.cos()).abs() < 1e-8
                        && ((p.x - 23.).hypot(p.y - 15.) - theta.sin()).abs() < 1e-8
                })
                .count();
            assert_eq!(count, n as usize / 4 + 1);
        }
    }

    #[test]
    fn polygonal_openings_measure_rounded_diagonal_clearance() {
        // Sharp tips are sqrt(2)*d apart. The two cap corner centers
        // are sqrt(2)*(d+2) apart and each cap arc has radius 2.
        let diagonal = |d: f64| pair(1. - d, 8. + d).fillet(1.);
        assert!(diagonal(0.95).is_ok());
        for d in [0.75, 2. * std::f64::consts::SQRT_2 - 2.] {
            assert!(matches!(diagonal(d), Err(BlendError::DoesNotFit(_))));
        }
        assert!(matches!(
            pair(-1., 2.).fillet(1.),
            Err(BlendError::DoesNotFit(_))
        ));
    }
}
