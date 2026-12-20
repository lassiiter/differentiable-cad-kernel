//! Closed tangent chain of a rounded rectangular plate. Replace the cap
//! perimeter only. Each new strip shares its two end rails with its neighbors.
use vcad_kernel_geom::{ConeSurface, CylinderSurface, Plane, TorusSurface};
use vcad_kernel_math::{Dir3, Vec3};
use vcad_kernel_primitives::BRepSolid;
use vcad_kernel_topo::{DrilledChain, FaceId, Orientation};

const BAD: &str = "expected a closed tangent chain on a vertically rounded drilled plate";
const EPS: f64 = 1e-8;

pub(super) fn build(
    body: &BRepSolid,
    cap_id: FaceId,
    d: f64,
    round: bool,
) -> Result<BRepSolid, &'static str> {
    let old = &body.topology;
    let cap = &old.faces[cap_id];
    let surfaces = &body.geometry.surfaces;
    let plane = |i: usize| surfaces[i].as_any().downcast_ref::<Plane>();
    let cylinder = |i: usize| surfaces[i].as_any().downcast_ref::<CylinderSurface>();
    let top = plane(cap.surface_index).ok_or(BAD)?;
    let n = *top.normal_dir.as_ref();
    let walls = || {
        old.rounded_bore.or_else(|| old.bore_finish.map(|f| f[1]))
            .into_iter()
            .chain(old.additional_rounded_bores.iter().copied())
    };
    if old.faces.len() != 10 + walls().count() + old.bore_finishes().count()
        || cap.orientation != Orientation::Forward
        || old.exterior_blend.is_some()
        || old.drilled_chain.is_some()
        || old.prior_bore_finish.is_some()
    {
        return Err(BAD);
    }
    if !d.is_finite() || d <= EPS {
        return Err("tangent chain requires a positive finite setback");
    }
    let opposite = old
        .faces
        .iter()
        .find(|(id, f)| *id != cap_id && !f.inner_loops.is_empty())
        .and_then(|(_, f)| plane(f.surface_index))
        .ok_or(BAD)?;
    if (top.origin - opposite.origin).dot(n) <= d + EPS {
        return Err("tangent chain reaches the opposite cap");
    }
    let mut rails = Vec::new();
    for h in old.loop_half_edges(cap.outer_loop) {
        let twin = old.half_edges[h].twin.ok_or(BAD)?;
        let face = old.loops[old.half_edges[twin].loop_id.ok_or(BAD)?]
            .face
            .ok_or(BAD)?;
        let side = &old.faces[face];
        if old.loop_len(side.outer_loop) != 4 || side.orientation != Orientation::Forward {
            return Err(BAD);
        }
        rails.push((h, twin, side.surface_index));
    }
    if rails.len() != 8 {
        return Err(BAD);
    }
    // Stable band indexing even when the chosen straight edge changes.
    let first = (0..8)
        .filter(|&i| plane(rails[i].2).is_some())
        .min_by_key(|&i| rails[i].2)
        .ok_or(BAD)?;
    rails.rotate_left(first);
    let sides = std::array::from_fn(|i| rails[i].2);
    let points: [_; 8] =
        std::array::from_fn(|i| old.vertices[old.half_edges[rails[i].0].origin].point);
    let mut outward = [Vec3::zeros(); 8];
    let mut radius = 0.;
    for i in (0..8).step_by(2) {
        let wall = plane(sides[i]).ok_or(BAD)?;
        let normal = *wall.normal_dir.as_ref();
        let next = (i + 1) % 8;
        let edge = points[next] - points[i];
        if edge.norm() <= EPS || (edge.normalize().cross(n) - normal).norm() > EPS {
            return Err(BAD);
        }
        outward[i] = normal;
        outward[next] = normal;
        for j in walls() {
            let c = cylinder(j).ok_or(BAD)?;
            let reach = crate::drilled_edge::opening_radius(body, j, c).ok_or(BAD)?;
            if (wall.origin - c.center).dot(normal) <= d + reach + EPS {
                return Err("tangent chain reaches a drilled opening");
            }
        }
    }
    for i in (1..8).step_by(2) {
        let c = cylinder(sides[i]).ok_or(BAD)?;
        if i == 1 {
            radius = c.radius;
        }
        if radius <= d + EPS {
            return Err("tangent chain collapses a corner radius");
        }
        let next = (i + 1) % 8;
        if (radius - c.radius).abs() > EPS
            || c.axis.as_ref().cross(n).norm() > EPS
            || (outward[i].cross(outward[next]) - n).norm() > EPS
        {
            return Err(BAD);
        }
        let center = c.center + n * (top.origin - c.center).dot(n);
        for j in [i, next] {
            if (points[j] - center - outward[j] * radius).norm() > EPS {
                return Err(BAD);
            }
        }
        // A wall near a rounded corner may clear both straight
        // supports but cross the inset quarter circle.
        for j in walls() {
            let hole = cylinder(j).ok_or(BAD)?;
            let delta = hole.center - center;
            let x = delta.dot(outward[i]);
            let y = delta.dot(outward[next]);
            let reach = crate::drilled_edge::opening_radius(body, j, hole).ok_or(BAD)?;
            if x > 0. && y > 0. && x.hypot(y) + reach + d + EPS >= radius {
                return Err("tangent chain reaches a drilled opening at a corner");
            }
        }
    }
    let mut result = body.clone();
    let t = &mut result.topology;
    let shell = t.solids[result.solid_id].outer_shell;
    let base = surfaces.len();
    let mut inner = Vec::new();
    let mut outer = Vec::new();
    for (i, &(h, _, _)) in rails.iter().enumerate() {
        let v = old.half_edges[h].origin;
        let w = t.add_vertex(points[i] - outward[i] * d);
        t.vertices[v].point = points[i] - n * d;
        t.vertices[v].half_edge = t.half_edges[rails[i].1].next;
        t.vertices[w].half_edge = Some(h);
        t.half_edges[h].origin = w;
        inner.push(w);
        outer.push(v);
    }
    let mut ends = Vec::new();
    for (i, &(h, twin, side)) in rails.iter().enumerate() {
        let j = (i + 1) % 8;
        let geom = &mut result.geometry;
        let surface = if i % 2 == 0 {
            let axis = points[i] - points[j];
            let bisector = n + outward[i];
            if round {
                geom.add_surface(Box::new(CylinderSurface {
                    center: points[j] + axis * 0.5 - bisector * d,
                    axis: Dir3::new_normalize(axis),
                    ref_dir: Dir3::new_normalize(n),
                    radius: d,
                }))
            } else {
                geom.add_surface(Box::new(Plane::new(
                    t.vertices[inner[j]].point,
                    axis,
                    bisector.cross(axis),
                )))
            }
        } else {
            let c = cylinder(side).ok_or(BAD)?;
            let center = c.center + n * (top.origin - c.center).dot(n);
            let ref_dir = Dir3::new_normalize(outward[i]);
            if round {
                geom.add_surface(Box::new(TorusSurface {
                    center: center - n * d,
                    axis: Dir3::new_normalize(n),
                    ref_dir,
                    major_radius: radius - d,
                    minor_radius: d,
                }))
            } else {
                geom.add_surface(Box::new(ConeSurface {
                    apex: center + n * (radius - d),
                    axis: Dir3::new_normalize(-n),
                    ref_dir,
                    half_angle: std::f64::consts::FRAC_PI_4,
                }))
            }
        };
        let mut strip = [inner[j], inner[i], outer[i], outer[j]].map(|v| t.add_half_edge(v));
        t.edges
            .remove(old.half_edges[h].edge.ok_or(BAD)?)
            .ok_or(BAD)?;
        t.add_edge(h, strip[0]);
        t.add_edge(twin, strip[2]);
        ends.push((strip[1], strip[3]));
        if round && i % 2 == 0 {
            strip.rotate_left(1);
        }
        let boundary = t.add_loop(&strip);
        let face = t.add_face(boundary, surface, Orientation::Forward);
        t.faces[face].shell = Some(shell);
        t.shells[shell].faces.push(face);
    }
    for i in 0..8 {
        t.add_edge(ends[i].1, ends[(i + 1) % 8].0);
    }
    t.rounded_bore = old.rounded_bore;
    t.bore_finish = old.bore_finish;
    t.additional_rounded_bores
        .clone_from(&old.additional_rounded_bores);
    t.drilled_chain = Some(DrilledChain {
        cap: cap.surface_index,
        sides,
        base,
    });
    Ok(result)
}
