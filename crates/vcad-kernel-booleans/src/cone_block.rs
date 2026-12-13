//! Intersection of a frustum with a block entering one side of the wall.
//! In the block frame the retained region is a graph over a rectangle.
//! Complete circular and hyperbolic trim chains survive STEP reconstruction.
use crate::BooleanOp;
use std::collections::HashMap;
use vcad_kernel_geom::{ConeSurface, GeometryStore, Plane};
use vcad_kernel_math::Vec3;
use vcad_kernel_primitives::BRepSolid;
use vcad_kernel_topo::{Orientation, ShellType, Topology};

const CLEAR: f64 = 1e-5;
const PARALLEL: f64 = 32. * f64::EPSILON;

// Recognize the unsplit positive nappe with a periodic seam and two
// full, outward-facing caps. Measure height from the apex in both tapers.
fn frustum(s: &BRepSolid) -> Option<(&ConeSurface, [f64; 2])> {
    let t = &s.topology;
    if t.solids.len() != 1
        || t.shells.len() != 1
        || t.faces.len() != 3
        || t.vertices.len() != 2
        || t.edges.len() != 3
        || t.faces
            .values()
            .any(|f| f.orientation != Orientation::Forward || !f.inner_loops.is_empty())
    {
        return None;
    }
    let wall = t
        .faces
        .values()
        .find(|f| t.loop_vertices(f.outer_loop).len() == 4)?;
    let c = s.geometry.surfaces[wall.surface_index]
        .as_any()
        .downcast_ref::<ConeSurface>()?;
    let axis = *c.axis.as_ref();
    let slope = c.half_angle.tan();
    if !slope.is_finite() || slope <= 0. {
        return None;
    }
    let mut caps = [0.; 2];
    for f in t.faces.values().filter(|f| f.outer_loop != wall.outer_loop) {
        let p = s.geometry.surfaces[f.surface_index]
            .as_any()
            .downcast_ref::<Plane>()?;
        let vs = t.loop_vertices(f.outer_loop);
        if vs.len() != 1 {
            return None;
        }
        let d = t.vertices[vs[0]].point - c.apex;
        let h = d.dot(axis);
        let n = *p.normal_dir.as_ref();
        let positive = n.dot(axis) > 0.;
        if (n - if positive { axis } else { -axis }).norm() > PARALLEL
            || ((p.origin - c.apex).dot(axis) - h).abs() > 1e-8
            || ((d - axis * h).norm() - slope * h).abs() > 1e-8
            || slope * h < CLEAR
        {
            return None;
        }
        caps[usize::from(positive)] = h;
    }
    (caps[0] > 0. && caps[1] > caps[0] + CLEAR).then_some((c, caps))
}

pub(super) fn intersection(
    a: &BRepSolid,
    b: &BRepSolid,
    op: BooleanOp,
    segments: u32,
) -> Option<BRepSolid> {
    if op != BooleanOp::Intersection {
        return None;
    }
    let (stock, block) = match (a.topology.faces.len(), b.topology.faces.len()) {
        (3, 6) => (a, b),
        (6, 3) => (b, a),
        _ => return None,
    };
    let (cone, caps) = frustum(stock)?;
    let z = *cone.axis.as_ref();
    let planes = block
        .topology
        .faces
        .values()
        .map(|f| {
            if f.orientation != Orientation::Forward {
                return None;
            }
            block.geometry.surfaces[f.surface_index]
                .as_any()
                .downcast_ref::<Plane>()
        })
        .collect::<Option<Vec<_>>>()?;
    for p in &planes {
        let x = *p.normal_dir.as_ref();
        if x.dot(z).abs() > PARALLEL {
            continue;
        }
        let y = z.cross(x);
        let axes = [x, y, z];
        let Some((low, high)) = crate::roof::block_bounds(block, cone.apex, axes) else {
            continue;
        };
        let [u, v0, h0] = low;
        let [end, v1, h1] = high;
        let slope = cone.half_angle.tan();
        // Strict containment of the inner rectangle follows from the
        // smallest radius. The outer plane misses even the largest circle.
        if h0 <= caps[0] + CLEAR
            || h1 >= caps[1] - CLEAR
            || u <= CLEAR
            || end <= slope * h1 + CLEAR
            || u.hypot(v0.abs().max(v1.abs())) >= slope * h0 - CLEAR
            || v0.abs().min(v1.abs()) <= CLEAR
        {
            continue;
        }
        let find = |n: Vec3| {
            planes
                .iter()
                .copied()
                .find(|p| (*p.normal_dir.as_ref() - n).norm() <= PARALLEL)
        };
        let sides = [find(-z)?, find(z)?, find(-y)?, find(y)?, find(-x)?];
        return build(cone, axes, low, high, sides, segments);
    }
    None
}

fn build(
    cone: &ConeSurface,
    axes: [Vec3; 3],
    low: [f64; 3],
    high: [f64; 3],
    planes: [&Plane; 5],
    segments: u32,
) -> Option<BRepSolid> {
    let mut t = Topology::new();
    let mut geometry = GeometryStore::new();
    let [x, y, z] = axes;
    let [u, v0, h0] = low;
    let [_, v1, h1] = high;
    let world = |a: f64, b: f64, h: f64| cone.apex + x * a + y * b + z * h;
    let wall = |v: f64, h: f64| {
        let r = h * cone.half_angle.tan();
        world(((r - v) * (r + v)).sqrt(), v, h)
    };
    // Keep material coordinates constant under edits. Each interior
    // sample has two incident faces plus an interpolated support plane.
    // Match construction resolution while bounding the cost of
    // topology and downstream STEP reconstruction.
    let across = segments.clamp(64, 256) as usize;
    let along = across / 4;
    let mut back = Vec::new();
    let mut arcs = Vec::new();
    let mut loops = Vec::new();
    for h in [h0, h1] {
        let a = t.add_vertex(world(u, v0, h));
        let b = t.add_vertex(world(u, v1, h));
        back.extend([a, b]);
        let arc: Vec<_> = (0..=across)
            .map(|j| t.add_vertex(wall(v0 + (v1 - v0) * (j as f64 / across as f64), h)))
            .collect();
        let mut ring = vec![a];
        ring.extend(&arc);
        ring.push(b);
        loops.push(ring);
        arcs.push(arc);
    }
    loops[0].reverse();
    for (i, v) in [v0, v1].into_iter().enumerate() {
        let mut side = vec![back[i], arcs[0][across * i]];
        for j in 1..along {
            side.push(t.add_vertex(wall(v, h0 + (h1 - h0) * (j as f64 / along as f64))));
        }
        side.extend([arcs[1][across * i], back[i + 2]]);
        loops.push(side);
    }
    let mut patch = arcs[0].clone();
    patch.extend_from_slice(&loops[3][2..along + 1]);
    patch.extend(arcs[1].iter().rev().copied());
    patch.extend(loops[2][2..along + 1].iter().rev().copied());
    loops[3].reverse();
    loops.push(vec![back[0], back[2], back[3], back[1]]);
    loops.push(patch);

    // Keep the original parameter frames so surface derivatives can be
    // inherited from the two input features.
    let mut supports: Vec<_> = planes
        .iter()
        .map(|p| geometry.add_surface(Box::new((*p).clone())))
        .collect();
    supports.push(geometry.add_surface(Box::new(cone.clone())));
    let mut edges = HashMap::new();
    let mut faces = Vec::new();
    for (vs, s) in loops.iter().zip(supports) {
        let mut path = Vec::new();
        for (&a, &b) in vs.iter().zip(vs.iter().cycle().skip(1)) {
            let e = t.add_half_edge(a);
            path.push(e);
            if let Some(mate) = edges.remove(&(b, a)) {
                t.add_edge(mate, e);
            } else if edges.insert((a, b), e).is_some() {
                return None;
            }
        }
        let l = t.add_loop(&path);
        faces.push(t.add_face(l, s, Orientation::Forward));
    }
    if !edges.is_empty() {
        return None;
    }
    for arc in &arcs {
        for (j, &v) in arc.iter().enumerate().take(across).skip(1) {
            t.trim_stations
                .insert(v, ([faces[2], faces[3]], j as f64 / across as f64));
        }
    }
    loops[3].reverse();
    for side in &loops[2..4] {
        for j in 1..along {
            t.trim_stations
                .insert(side[j + 1], ([faces[0], faces[1]], j as f64 / along as f64));
        }
    }
    let shell = t.add_shell(faces, ShellType::Outer);
    let solid_id = t.add_solid(shell);
    Some(BRepSolid {
        topology: t,
        geometry,
        solid_id,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use vcad_kernel_math::Transform;
    use vcad_kernel_primitives::{make_cone, make_cube};

    fn tab(x: f64, y: f64, z: f64) -> BRepSolid {
        let mut s = make_cube(14., 5., 7.);
        let tr = Transform::translation(x, y, z);
        for v in s.topology.vertices.values_mut() {
            v.point = tr.apply_point(&v.point);
        }
        for surf in &mut s.geometry.surfaces {
            *surf = surf.transform(&tr);
        }
        s
    }

    #[test]
    fn off_center_either_order() {
        for (a, b) in [(10., 20.), (20., 10.)] {
            let c = make_cone(a, b, 30., 48);
            let t = tab(9., 1., 10.);
            for (left, right) in [(&c, &t), (&t, &c)] {
                let r = intersection(left, right, BooleanOp::Intersection, 64).unwrap();
                let topo = &r.topology;
                assert_eq!(topo.faces.len(), 6);
                assert_eq!(topo.vertices.len() + topo.faces.len(), topo.edges.len() + 2);
                assert_eq!(topo.trim_stations.len() + 8, topo.vertices.len());
                for v in topo.vertices.values() {
                    let p = v.point;
                    let radius = a + (b - a) * p.z / 30.;
                    assert!((p.x - 9.).abs() < 1e-9 || (p.x.hypot(p.y) - radius).abs() < 1e-9);
                }
            }
        }
    }

    #[test]
    fn strip_uses_material_nodes_only() {
        use vcad_kernel_tessellate::{
            frozen::{capture_plan, evaluate_plan},
            TessellationParams,
        };
        let params = TessellationParams::from_segments(128);
        for (a, b) in [(10., 20.), (20., 10.)] {
            for y in [-6., -2., 1.] {
                let c = make_cone(a, b, 30., 64);
                let r = intersection(&c, &tab(9., y, 10.), BooleanOp::Intersection, 64).unwrap();
                let plan = capture_plan(&r, &params).unwrap();
                let mesh = evaluate_plan(&r, &plan).unwrap();
                assert_eq!(mesh.positions.len(), r.topology.vertices.len());
                assert_eq!(mesh.open_edge_count(), 0);
                assert!(mesh.volume() > 0.);
            }
        }
    }

    #[test]
    fn respects_domain() {
        let c = make_cone(10., 20., 30., 48);
        for t in [
            tab(9., 1., 0.),
            tab(9., 1., 23.),
            tab(13., 1., 10.),
            tab(-1., 1., 10.),
            tab(9., 0., 10.),
        ] {
            assert!(intersection(&c, &t, BooleanOp::Intersection, 64).is_none());
        }
        for op in [BooleanOp::Difference, BooleanOp::Union] {
            assert!(intersection(&c, &tab(9., 1., 10.), op, 64).is_none());
        }
    }
}
