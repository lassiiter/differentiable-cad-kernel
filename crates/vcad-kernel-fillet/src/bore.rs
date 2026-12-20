//! Finish one circular opening of a certified through bore. Keep the
//! cylinder, the opposite opening and all exterior surfaces in place.
//! A new seam and two paired circular rails bound one analytic face.
use crate::{near::nearest, topology::extract_edges, BlendKey, EdgeQuery};
use vcad_kernel_geom::{ConeSurface, CylinderSurface, Plane, TorusSurface};
use vcad_kernel_math::{Dir3, Point3, Vec3};
use vcad_kernel_primitives::BRepSolid;
use vcad_kernel_topo::{FaceId, LoopId, Orientation};

struct Rim {
    face: FaceId,
    ring: LoopId,
    wall: usize,
    center: Point3,
    normal: Vec3,
    distance: f64,
}

pub(super) fn try_finish(
    b: &BRepSolid,
    query: &EdgeQuery,
    keys: &[BlendKey],
) -> Option<Result<BRepSolid, &'static str>> {
    let (EdgeQuery::Near { point }, [key]) = (query, keys) else {
        return None;
    };
    let section = key.section;
    if section.shape != 0. && section.shape != 1. {
        return None;
    }
    let t = &b.topology;
    let first = t.rounded_bore.or_else(|| t.bore_finish.map(|f| f[1]))?;
    if t.bore_finishes().count() >= 1 + t.additional_rounded_bores.len() {
        return None;
    }
    // Every intact wall contributes one ring per cap. Resolve by
    // surface identity even when sewing has permuted the loops.
    let walls = std::iter::once(first).chain(t.additional_rounded_bores.iter().copied());
    let mut rims = Vec::new();
    for (id, face) in &t.faces {
        if face.inner_loops.is_empty() {
            continue;
        }
        if face.inner_loops.len() != walls.clone().count() {
            return None;
        }
        let plane = b.geometry.surfaces[face.surface_index]
            .as_any()
            .downcast_ref::<Plane>()?;
        let mut normal = *plane.normal_dir.as_ref();
        if face.orientation == Orientation::Reversed {
            normal = -normal;
        }
        for &ring in &face.inner_loops {
            // Sewing may rotate or permute the rings on each cap.
            // The twin determines which cylinder owns this opening.
            let twin = t.half_edges[t.loops[ring].half_edge].twin?;
            let side = t.loops[t.half_edges[twin].loop_id?].face?;
            let wall = t.faces[side].surface_index;
            // An existing finish has a transition on one end and an
            // unmodified circle on the far end. Neither is a candidate.
            // Both still compete in the exact nearest-boundary test.
            if t.bore_finishes()
                .any(|[_, old, band]| wall == old || wall == band)
            {
                continue;
            }
            if !walls.clone().any(|i| i == wall) {
                return None;
            }
            let cyl = b.geometry.surfaces[wall]
                .as_any()
                .downcast_ref::<CylinderSurface>()?;
            let axis = *cyl.axis.as_ref();
            if axis.cross(normal).norm() > 1e-10 || t.loop_len(ring) < 3 {
                return None;
            }
            let center = cyl.center + axis * (plane.origin - cyl.center).dot(axis);
            let v = *point - center;
            let distance = v.dot(axis).hypot(v.cross(axis).norm() - cyl.radius);
            rims.push(Rim {
                face: id,
                ring,
                wall,
                center,
                normal,
                distance,
            });
        }
    }
    rims.sort_by(|a, b| a.distance.total_cmp(&b.distance));
    let [rim, next, ..] = rims.as_slice() else {
        return None;
    };
    let wall = rim.wall;
    let cyl = b.geometry.surfaces[wall]
        .as_any()
        .downcast_ref::<CylinderSurface>()?;
    let opposite = rims.iter().find(|r| r.wall == wall && r.face != rim.face)?;
    // Compare against the perimeter and every other bore. At the
    // selected center this gives the exact available expansion radius.
    let edges = extract_edges(b);
    let exterior = |p| {
        let (_, flat, curved) = nearest(b, &edges, p, Some(wall)).ok()?;
        Some(flat.min(curved))
    };
    let outside = exterior(*point)?;
    if outside + 1e-9 < rim.distance {
        return None;
    }
    if rim.distance + 1e-9 >= outside.min(next.distance) {
        return Some(Err("ambiguous near selection at a curved boundary"));
    }
    let size = section.size;
    let depth = (rim.center - opposite.center).dot(rim.normal);
    if !size.is_finite() || size <= 1e-8 || size >= depth - 1e-8 {
        return Some(Err("bore finish must leave a positive cylindrical wall"));
    }
    if cyl.radius + size >= exterior(rim.center)? - 1e-8 {
        return Some(Err(
            "bore finish reaches the stock perimeter or another bore",
        ));
    }
    // An expanded opening on the opposite end need not limit this
    // rim if the setbacks are axially separated. Otherwise require
    // disjoint projected envelopes, including both cylindrical stems.
    for [cap, old, band] in t.bore_finishes() {
        let other = b.geometry.surfaces[old]
            .as_any()
            .downcast_ref::<CylinderSurface>()?;
        let patch = b.geometry.surfaces[band].as_any();
        let setback = if let Some(torus) = patch.downcast_ref::<TorusSurface>() {
            torus.minor_radius
        } else {
            let plane = b.geometry.surfaces[cap].as_any().downcast_ref::<Plane>()?;
            let cone = patch.downcast_ref::<ConeSurface>()?;
            (plane.origin - cone.apex).dot(*cone.axis.as_ref()) - other.radius
        };
        let overlap = cap == t.faces[rim.face].surface_index || size + setback >= depth - 1e-8;
        let reach = other.radius + if overlap { setback } else { 0. };
        if (rim.center - other.center).cross(rim.normal).norm() <= cyl.radius + size + reach + 1e-8
        {
            return Some(Err("bore finish reaches the other finished opening"));
        }
    }
    let mut result = b.clone();
    let t = &mut result.topology;
    let cap = t.faces[rim.face].surface_index;
    let ring = rim.ring;
    // Match the cylinder seam. Starting the new seam at the arbitrary
    // cap loop origin can isolate a single edge between two meridians.
    // STEP then sees a chord instead of a pair of circular arcs.
    let mut hs: Vec<_> = t.loop_half_edges(ring).collect();
    let seam = hs.iter().position(|&h| {
        let Some(twin) = t.half_edges[h].twin else {
            return false;
        };
        let side = &t.half_edges[twin];
        side.next
            .and_then(|next| t.half_edges[next].twin)
            .is_some_and(|back| t.half_edges[back].loop_id == side.loop_id)
    })?;
    hs.rotate_left(seam);
    // A through cut can insert a cutter seam between world-grid
    // samples. The two complete circles are shared by cap and wall.
    // Once a transition is added, use equal material angles on both
    // rings so each meridian of the new band follows the same frame.
    // Keep the original seam, counts and all coedge identities.
    let axis = *cyl.axis.as_ref();
    let x = *cyl.ref_dir.as_ref();
    let y = axis.cross(x);
    let seam_edge = t.half_edges[t.half_edges[hs[0]].twin?].next?;
    let far_seam = t.half_edge_dest(seam_edge);
    for (end, start) in [(rim, t.half_edges[hs[0]].origin), (opposite, far_seam)] {
        let mut ids = t.loop_vertices(end.ring);
        let first = ids.iter().position(|&v| v == start)?;
        ids.rotate_left(first);
        let sense = -end.normal.dot(axis).signum();
        let step = sense * std::f64::consts::TAU / ids.len() as f64;
        for (i, v) in ids.into_iter().enumerate() {
            let (s, c) = (step * i as f64).sin_cos();
            t.vertices[v].point = end.center + (x * c + y * s) * cyl.radius;
        }
    }
    let mut lower = Vec::new();
    let mut upper = Vec::new();
    for &h in &hs {
        let old = t.half_edges[h].origin;
        let p = t.vertices[old].point;
        let radial = (p - rim.center) / cyl.radius;
        let new = t.add_vertex(p + radial * size);
        t.vertices[old].point = p - rim.normal * size;
        t.vertices[new].half_edge = Some(h);
        t.half_edges[h].origin = new;
        lower.push(t.add_half_edge(old));
        t.vertices[old].half_edge = lower.last().copied();
        upper.push(new);
    }
    let mut band = lower.clone();
    let up = t.add_half_edge(t.half_edges[lower[0]].origin);
    let down = t.add_half_edge(upper[0]);
    t.add_edge(up, down);
    band.push(up);
    for i in (0..hs.len()).rev() {
        let h = hs[i];
        let wall_h = t.half_edges[h].twin?;
        t.edges.remove(t.half_edges[h].edge?)?;
        t.add_edge(lower[i], wall_h);
        let new = t.add_half_edge(upper[(i + 1) % hs.len()]);
        t.add_edge(h, new);
        band.push(new);
    }
    band.push(down);
    let edge_loop = t.add_loop(&band);
    let axis = Dir3::new_normalize(rim.normal);
    let radius = cyl.radius + size;
    let (surface, orientation) = if section.shape == 0. {
        (
            result.geometry.add_surface(Box::new(ConeSurface {
                apex: rim.center - rim.normal * radius,
                axis,
                ref_dir: cyl.ref_dir,
                half_angle: std::f64::consts::FRAC_PI_4,
            })),
            Orientation::Reversed,
        )
    } else {
        (
            result.geometry.add_surface(Box::new(TorusSurface {
                center: rim.center - rim.normal * size,
                axis,
                ref_dir: cyl.ref_dir,
                major_radius: radius,
                minor_radius: size,
            })),
            Orientation::Forward,
        )
    };
    let face = t.add_face(edge_loop, surface, orientation);
    let shell = t.solids[b.solid_id].outer_shell;
    t.shells[shell].faces.push(face);
    t.faces[face].shell = Some(shell);
    // Splicing the inner loop leaves all exterior rails untouched.
    t.drilled_chain = b.topology.drilled_chain;
    t.exterior_blend = b.topology.exterior_blend;
    t.earlier_bore_finishes.clone_from(&b.topology.earlier_bore_finishes);
    t.earlier_bore_finishes.extend(b.topology.prior_bore_finish);
    t.prior_bore_finish = b.topology.bore_finish;
    t.bore_finish = Some([cap, wall, surface]);
    t.additional_rounded_bores = walls.filter(|&i| i != wall).collect();
    Some(Ok(result))
}
