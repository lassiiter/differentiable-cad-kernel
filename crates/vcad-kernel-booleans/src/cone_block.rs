//! Boolean operations on a frustum and a block entering one side of the wall.
//! In the block frame the retained region is a graph over a rectangle.
//! Complete circular and hyperbolic trim chains survive STEP reconstruction.
use crate::BooleanOp;
use std::collections::HashMap;
use vcad_kernel_geom::{ConeSurface, GeometryStore, Plane};
use vcad_kernel_math::Vec3;
use vcad_kernel_primitives::BRepSolid;
use vcad_kernel_topo::{FaceId, LoopId, Orientation, ShellType, Topology};

const CLEAR: f64 = 1e-5;
const PARALLEL: f64 = 32. * f64::EPSILON;

// Recognize the unsplit positive nappe with a periodic seam and two
// full, outward-facing caps. Measure height from the apex in both tapers.
struct Band<'a> {
    cone: &'a ConeSurface,
    caps: [f64; 2],
    planes: [&'a Plane; 2],
}

fn frustum(s: &BRepSolid) -> Option<Band<'_>> {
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
    let mut planes = [None; 2];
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
        planes[usize::from(positive)] = Some(p);
    }
    (caps[0] > 0. && caps[1] > caps[0] + CLEAR).then_some(Band {
        cone: c,
        caps,
        planes: [planes[0]?, planes[1]?],
    })
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Region {
    Common,
    Union,
    Pocket,
    Outside,
}

pub(super) fn apply(
    a: &BRepSolid,
    b: &BRepSolid,
    op: BooleanOp,
    segments: u32,
) -> Option<BRepSolid> {
    let (stock, block, cut) = match (a.topology.faces.len(), b.topology.faces.len()) {
        (3, 6) => (a, b, Region::Pocket),
        (6, 3) => (b, a, Region::Outside),
        _ => return None,
    };
    let region = match op {
        BooleanOp::Union => Region::Union,
        BooleanOp::Difference => cut,
        BooleanOp::Intersection => Region::Common,
    };
    let band = frustum(stock)?;
    let (cone, caps) = (band.cone, band.caps);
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
        let mut low = low;
        let radial = if matches!(region, Region::Union | Region::Outside) {
            low[0] = end;
            x
        } else {
            -x
        };
        let sides = [find(-z)?, find(z)?, find(-y)?, find(y)?, find(radial)?];
        return build(&band, axes, low, high, sides, segments, region);
    }
    None
}

fn build(
    band: &Band,
    axes: [Vec3; 3],
    low: [f64; 3],
    high: [f64; 3],
    planes: [&Plane; 5],
    segments: u32,
    region: Region,
) -> Option<BRepSolid> {
    let cone = band.cone;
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
    // A complete cone wall extends these angular stations to the cap.
    let minimum = if matches!(region, Region::Pocket | Region::Union) {
        128
    } else {
        64
    };
    let across = segments.clamp(minimum, 256) as usize;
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
    for (idx, (vs, s)) in loops.iter_mut().zip(supports).enumerate() {
        // The retained patch and the boundary of its complement run in
        // opposite directions. Keep the station arrays in material order.
        if region != Region::Common {
            vs.reverse();
        }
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
        if region != Region::Common {
            vs.reverse();
        }
        if idx == 5 && matches!(region, Region::Union | Region::Pocket) {
            exterior(&mut t, &mut geometry, &mut faces, band, x, s, l)?;
        } else {
            let reverse = if idx == 5 {
                region == Region::Outside
            } else {
                region == Region::Pocket
            };
            let orientation = if reverse {
                Orientation::Reversed
            } else {
                Orientation::Forward
            };
            faces.push(t.add_face(l, s, orientation));
        }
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

// Both circular meshes start opposite the opening. An axial spin of
// the uncut stock cannot change this material direction.
fn exterior(
    t: &mut Topology,
    geometry: &mut GeometryStore,
    faces: &mut Vec<FaceId>,
    band: &Band,
    x: Vec3,
    surface: usize,
    opening: LoopId,
) -> Option<()> {
    let c = band.cone;
    let radial = -x;
    let mut outer = Vec::new();
    for p in band.planes {
        let axis = *c.axis.as_ref();
        let d = p.origin - c.apex;
        let h = d.dot(axis);
        if (d - axis * h).norm() > 1e-8 {
            return None;
        }
        let v = t.add_vertex(p.origin + radial * (h * c.half_angle.tan()));
        let cap = t.add_half_edge(v);
        let circle = t.add_half_edge(v);
        outer.extend([circle, t.add_half_edge(v)]);
        t.add_edge(cap, circle);
        let l = t.add_loop(&[cap]);
        faces.push(t.add_face(
            l,
            geometry.add_surface(Box::new(p.clone())),
            Orientation::Forward,
        ));
    }
    t.add_edge(outer[1], outer[3]);
    let l = t.add_loop(&outer);
    let wall = t.add_face(l, surface, Orientation::Forward);
    t.add_inner_loop(wall, opening);
    faces.push(wall);
    Some(())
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
                let r = apply(left, right, BooleanOp::Intersection, 64).unwrap();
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
                let r = apply(&c, &tab(9., y, 10.), BooleanOp::Intersection, 64).unwrap();
                let plan = capture_plan(&r, &params).unwrap();
                let mesh = evaluate_plan(&r, &plan).unwrap();
                assert_eq!(mesh.positions.len(), r.topology.vertices.len());
                assert_eq!(mesh.open_edge_count(), 0);
                assert!(mesh.volume() > 0.);
            }
        }
    }

    #[test]
    fn closed_complements() {
        use vcad_kernel_tessellate::{
            frozen::{capture_plan, evaluate_plan},
            TessellationParams,
        };
        for params in [
            TessellationParams::from_segments(96),
            TessellationParams::from_tolerances(Some(0.01), None),
            TessellationParams::from_tolerances(None, Some(0.05)),
            TessellationParams::from_tolerances(Some(0.002), Some(0.03)),
        ] {
            for (a, b) in [(13., 19.), (19., 13.), (15., 17.)] {
                for y in [-6., -2., 1.] {
                    let c = make_cone(a, b, 30., 64);
                    let t = tab(9., y, 10.);
                    let volume = |left, right, op| {
                        let r = apply(left, right, op, 64).unwrap();
                        let plan = capture_plan(&r, &params).unwrap();
                        let mesh = evaluate_plan(&r, &plan).unwrap();
                        assert_eq!(mesh.open_edge_count(), 0, "a={a} b={b} y={y} op={op:?}");
                        let v = mesh.volume();
                        assert!(v > 0.);
                        v
                    };
                    let common = volume(&c, &t, BooleanOp::Intersection);
                    let outside = volume(&t, &c, BooleanOp::Difference);
                    let pocket = volume(&c, &t, BooleanOp::Difference);
                    let joined = volume(&t, &c, BooleanOp::Union);
                    let tool = 14. * 5. * 7.;
                    let stock = std::f64::consts::PI * (a * a + a * b + b * b) * 10.;
                    assert!((joined - pocket - tool).abs() < 1e-6);
                    assert!((common + outside - tool).abs() < 1e-6);
                    assert!(((pocket + common) / stock - 1.).abs() < 0.002);
                }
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
            assert!(apply(&c, &t, BooleanOp::Intersection, 64).is_none());
        }
        for op in [BooleanOp::Difference, BooleanOp::Union] {
            assert!(apply(&c, &tab(9., 1., 0.), op, 64).is_none());
        }
    }
}
