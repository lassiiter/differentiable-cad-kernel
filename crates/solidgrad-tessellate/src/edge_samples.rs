//! Shared edge sampling: every B-rep edge is discretized ONCE, and every
//! face bounded by it reads the same points.
//!
//! The topology stores no curve on an edge — a half-edge is just two
//! vertices — so a curved rim reaches the tessellator either as a dense
//! vertex chain (boolean results, frozen onto the canonical arc grid) or as
//! a coarse one (a sketch extrude stores each arc as an 8-point chain).
//! Faces then disagreed about what lies between two chain vertices: a
//! planar cap rendered the chord, while the curved wall beside it resampled
//! the true arc at the tessellation density. Every such edge opened a
//! sag-wide crack — 144 open edges on an arc-extruded D at 128 segments.
//!
//! This module recovers the edge's curve from the two surfaces that meet
//! along it and samples it on the canonical arc grid booleans use (so an
//! untouched face and a boolean imprint of the same circle agree too). Both
//! faces call
//! [`loop_points`], so they insert the identical points (computed in one
//! canonical direction, reversed for the twin) and stay watertight by
//! construction. Where the curve cannot be decided — two planes, a pair of
//! surfaces with no shared circle, an arc whose endpoints don't say which
//! way round — the edge stays straight, exactly as before. An edge already
//! sampled at grid density gets nothing inserted, so dense (frozen)
//! boundaries come through unchanged.

use std::cell::RefCell;
use std::collections::HashMap;
use std::f64::consts::PI;

use solidgrad_geom::{
    ConeSurface, CylinderSurface, GeometryStore, Plane, SphereSurface, Surface,
};
use solidgrad_math::{Point3, Vec3};
use solidgrad_topo::{FaceId, HalfEdgeId, LoopId, Topology};

use crate::TessellationParams;

/// Angular stations shared by the two corner rails, the shortened
/// upright and the opposite cap. An inscribed chord can cut into a
/// circular opening even when the two exact trims are disjoint.
/// Split just those intervals whose inward half-plane fails to
/// contain the entire lip. Angles stay dyadic within each interval.
pub(crate) fn plate_corner(
    topo: &Topology,
    geom: &GeometryStore,
    k: usize,
    n: usize,
) -> Option<(Vec3, Vec<f64>)> {
    let chain = topo.drilled_chain?;
    let surface = |i: usize| geom.surfaces[i].as_any();
    let normal = |i| Some(*surface(i).downcast_ref::<Plane>()?.normal_dir.as_ref());
    let x = normal(chain.sides[k - 1])?;
    let y = normal(chain.sides[(k + 1) % 8])?;
    let corner = surface(chain.sides[k]).downcast_ref::<CylinderSurface>()?;
    let cap = surface(chain.cap).downcast_ref::<Plane>()?;
    let radius = |idx| {
        let band = surface(idx);
        if let Some(t) = band.downcast_ref::<solidgrad_geom::TorusSurface>() {
            return Some(t.major_radius);
        }
        let c = band.downcast_ref::<ConeSurface>()?;
        Some((cap.origin - c.apex).dot(*c.axis.as_ref()).abs())
    };
    let inset = radius(chain.base + k)?;
    let mut holes = Vec::new();
    for [id, wall, band] in topo.bore_finishes() {
        if id != chain.cap {
            continue;
        }
        let delta = surface(wall).downcast_ref::<CylinderSurface>()?.center - corner.center;
        holes.push((delta.dot(x), delta.dot(y), radius(band)?));
    }
    if holes.is_empty() {
        return None;
    }
    Some((x, refine_quarter(n, inset, &holes)))
}

fn refine_quarter(n: usize, inset: f64, holes: &[(f64, f64, f64)]) -> Vec<f64> {
    let mut angles = vec![0.];
    let mut stack = Vec::new();
    for i in 1..=n {
        stack.push((0.5 * PI * i as f64 / n as f64, 0));
        while let Some((b, depth)) = stack.pop() {
            let a = angles[angles.len() - 1];
            let mid = (a + b) * 0.5;
            let (s, c) = mid.sin_cos();
            let bound = inset * ((b - a) * 0.5).cos();
            if depth < 16 && holes.iter().any(|&(u, v, r)| u * c + v * s + r >= bound) {
                stack.push((b, depth + 1));
                stack.push((mid, depth + 1));
            } else {
                angles.push(b);
            }
        }
    }
    angles
}

/// These histories retain the two original cap boundaries. A drilled
/// exterior chain uses the separate inset-corner schedule above.
pub(crate) fn bore_grid(t: &Topology) -> bool {
    t.rounded_bore.is_some()
        || (t.bore_finish.is_some() && t.drilled_chain.is_none() && t.exterior_blend.is_none())
}

/// Recover the two radial directions of a certified corner in positive
/// angular order. The same frame describes both cap arcs, even if the
/// edge keys or the first half-edge change when rebuilding.
pub(crate) fn bore_corner(
    topo: &Topology,
    geom: &GeometryStore,
    wall: FaceId,
    n: usize,
) -> Option<(Vec3, Vec<f64>)> {
    let face = topo.faces.get(wall)?;
    let surface = |k: usize| geom.surfaces.get(k)?.as_any().downcast_ref::<CylinderSurface>();
    let corner = surface(face.surface_index)?;
    if !bore_grid(topo) || !topo.follows_rounded_stock(face.surface_index)
        || topo.loop_len(face.outer_loop) != 4
    {
        return None;
    }
    let r = corner.radius;
    let axis = *corner.axis.as_ref();
    let ang_tol = (16.0 * f64::EPSILON * corner.center.coords().norm() / r.max(1e-6))
        .min(1e-5)
        .max(1e-9);
    let radial = |h| {
        let d = topo.vertices[topo.half_edges[h].origin].point - corner.center;
        axis.cross(d.cross(axis)) / r
    };
    let (u, v) = topo.loop_half_edges(face.outer_loop).find_map(|h| {
        let (a, b) = (radial(h), radial(topo.half_edges[h].next?));
        (a.dot(b).abs() < ang_tol && (axis.dot(a.cross(b)) - 1.).abs() < ang_tol).then_some((a, b))
    })?;
    let sag = r * (1. - (0.25 * PI / n as f64).cos());
    let mut holes = Vec::new();
    let mut include = |c: &CylinderSurface, radius: f64| {
        let d = c.center - corner.center;
        let (x, y) = (u.dot(d), v.dot(d));
        let reach = if x > 0. && y > 0. { x.hypot(y) } else { x.max(y) };
        let gap = r - reach - radius;
        if gap > 0. && gap <= 2. * sag {
            // Leave at least half the clearance between each chord and
            // the full bore disk, independently of the tool seam.
            holes.push((x, y, radius + 0.5 * gap));
        }
    };
    for &i in topo.rounded_bore.iter().chain(&topo.additional_rounded_bores) {
        let c = surface(i)?;
        include(c, c.radius);
    }
    // Both rails of the upright follow the wider opening. Its band
    // is a quarter torus or a 45-degree cone ending at the cap.
    for [cap, wall, band] in topo.bore_finishes() {
        let patch = geom.surfaces.get(band)?.as_any();
        let radius = if let Some(t) = patch.downcast_ref::<solidgrad_geom::TorusSurface>() {
            t.major_radius
        } else {
            let c = patch.downcast_ref::<ConeSurface>()?;
            let plane = geom.surfaces.get(cap)?.as_any().downcast_ref::<Plane>()?;
            (plane.origin - c.apex).dot(*c.axis.as_ref()).abs()
        };
        include(surface(wall)?, radius);
    }
    let mut angles = Vec::new();
    if !holes.is_empty() {
        angles = refine_quarter(n, r, &holes);
        if angles.len() == n + 1 {
            angles.clear();
        }
    }
    Some((u, angles))
}

/// Reproduce the uniform base grid used by the differentiable capture.
/// A dense inner ring may have raised the density on the entire plate.
pub(crate) fn corner_intervals(wall: FaceId, radius: f64, params: &TessellationParams) -> usize {
    let mut sampling = *params;
    UNIFORM_ARC_GRID.with(|grid| {
        if let Some(floor) = grid.borrow().as_ref().and_then(|m| m.get(&wall)) {
            sampling.circle_segments = sampling.circle_segments.max(*floor);
        }
    });
    sampling.circle_segments_for_radius(radius).div_ceil(4).max(1) as usize
}


/// Distance (mm) within which an endpoint counts as lying on a candidate
/// circle. Far below any feature, far above f64 construction noise.
const ON_CURVE_TOL: f64 = 1e-6;

/// Widest arc (radians) a single edge may span and still be resampled. An
/// edge's two endpoints only say which way round the arc goes when it is
/// the short way; a half circle or more stays straight (fail closed) — the
/// paths that build full rings already handle those edges themselves.
const MAX_EDGE_ARC: f64 = 0.9 * PI;

/// The loop's boundary points: each half-edge's origin followed by the
/// interior samples of its edge, in loop order.
pub(crate) fn loop_points(
    topo: &Topology,
    geom: &GeometryStore,
    loop_id: LoopId,
    params: &TessellationParams,
) -> Vec<Point3> {
    let mut out = Vec::new();
    for he in topo.loop_half_edges(loop_id) {
        out.push(topo.vertices[topo.half_edges[he].origin].point);
        out.extend(edge_interior_samples(topo, geom, he, params));
    }
    out
}

/// A circle in 3-D: centre and radius (its plane is implied by the two
/// endpoints it is sampled between).
#[derive(Clone, Copy)]
struct Circle {
    center: Point3,
    radius: f64,
}

/// Surfaces of revolution reduce to an axis plus a radius profile; that is
/// all circle inference needs.
#[derive(Clone, Copy)]
enum Carrier {
    Plane {
        origin: Point3,
        normal: Vec3,
    },
    /// Axis through `origin` along unit `dir`. `sphere` marks a sphere, whose
    /// axis is free: any line through its centre.
    Revolution {
        origin: Point3,
        dir: Vec3,
        sphere: Option<f64>,
    },
}

fn carrier(surface: &dyn Surface) -> Option<Carrier> {
    let any = surface.as_any();
    if let Some(p) = any.downcast_ref::<Plane>() {
        return Some(Carrier::Plane {
            origin: p.origin,
            normal: *p.normal_dir.as_ref(),
        });
    }
    if let Some(c) = any.downcast_ref::<CylinderSurface>() {
        return Some(Carrier::Revolution {
            origin: c.center,
            dir: *c.axis.as_ref(),
            sphere: None,
        });
    }
    if let Some(c) = any.downcast_ref::<ConeSurface>() {
        return Some(Carrier::Revolution {
            origin: c.apex,
            dir: *c.axis.as_ref(),
            sphere: None,
        });
    }
    // Apart from the certified bore handled in edge_interior_samples,
    // tori are deliberately absent: the torus paths build their own rings
    // (two-chain blends, full tubes) and do not read `loop_points`, so a
    // neighbour that threaded samples into a shared edge would open it.
    // An edge on a torus therefore stays as its chain.
    if let Some(s) = any.downcast_ref::<SphereSurface>() {
        return Some(Carrier::Revolution {
            origin: s.center,
            dir: *s.axis.as_ref(),
            sphere: Some(s.radius.abs()),
        });
    }
    None
}

/// Circle about axis (`origin`, unit `dir`) through `a`, if `b` lies on it.
fn axial_circle(origin: Point3, dir: Vec3, a: Point3, b: Point3) -> Option<Circle> {
    let ha = (a - origin).dot(dir);
    let hb = (b - origin).dot(dir);
    if (ha - hb).abs() > ON_CURVE_TOL {
        return None;
    }
    let center = origin + dir * ha;
    let (ra, rb) = ((a - center).norm(), (b - center).norm());
    // The two subtractions can each lose several ulps of a large
    // absolute placement. Bound the extra allowance by the original
    // linear tolerance, even if the caller supplies huge coordinates.
    let rounding = (2.0 * f64::EPSILON * center.coords().norm()).min(ON_CURVE_TOL);
    if (ra - rb).abs() > ON_CURVE_TOL + rounding || ra < 1e-9 {
        return None;
    }
    Some(Circle { center, radius: ra })
}

/// The circle two surfaces share along the edge `a`–`b`, if there is one.
fn shared_circle(c1: Carrier, c2: Carrier, a: Point3, b: Point3) -> Option<Circle> {
    use Carrier::*;
    match (c1, c2) {
        (Plane { .. }, Plane { .. }) => None,
        (
            Plane { origin, normal },
            Revolution {
                origin: o,
                dir,
                sphere,
            },
        )
        | (
            Revolution {
                origin: o,
                dir,
                sphere,
            },
            Plane { origin, normal },
        ) => {
            // Both endpoints must lie in the plane.
            if (a - origin).dot(normal).abs() > ON_CURVE_TOL
                || (b - origin).dot(normal).abs() > ON_CURVE_TOL
            {
                return None;
            }
            if sphere.is_some() {
                // Plane ∩ sphere: a circle about the plane-normal axis
                // through the sphere's centre, at any plane orientation.
                return axial_circle(o, normal, a, b);
            }
            // Plane ∩ surface of revolution is a circle only when the plane
            // is perpendicular to the axis.
            if normal.cross(dir).norm() > 1e-9 {
                return None;
            }
            axial_circle(o, dir, a, b)
        }
        (
            Revolution {
                origin: o1,
                dir: d1,
                sphere: s1,
            },
            Revolution {
                origin: o2,
                dir: d2,
                sphere: s2,
            },
        ) => {
            // Coaxial surfaces of revolution meet in circles about the
            // common axis. A sphere is coaxial with anything whose axis
            // passes through its centre.
            let on_axis = |p: Point3, o: Point3, d: Vec3| {
                let v = p - o;
                (v - d * v.dot(d)).norm() <= ON_CURVE_TOL
            };
            let (origin, dir) = match (s1, s2) {
                (Some(_), Some(_)) => {
                    // Two spheres: circle about the line of centres.
                    let d = o2 - o1;
                    let l = d.norm();
                    if l < 1e-9 {
                        return None;
                    }
                    (o1, d / l)
                }
                (Some(_), None) => {
                    if !on_axis(o1, o2, d2) {
                        return None;
                    }
                    (o2, d2)
                }
                (None, Some(_)) => {
                    if !on_axis(o2, o1, d1) {
                        return None;
                    }
                    (o1, d1)
                }
                (None, None) => {
                    if d1.cross(d2).norm() > 1e-9 || !on_axis(o2, o1, d1) {
                        return None;
                    }
                    (o1, d1)
                }
            };
            axial_circle(origin, dir, a, b)
        }
    }
}

/// A tilted, distant STEP circle may have endpoints a few ulps off both
/// supports. Only retry a rejected plane/cylinder pair. Use the true
/// section of the two surfaces, and require both endpoints to agree
/// with its height and radius. Never expand the allowance past 2 nm.
fn rounded_section(
    s1: &dyn Surface,
    s2: &dyn Surface,
    a: Point3,
    b: Point3,
) -> Option<Circle> {
    let (plane, cyl) = if let Some(p) = s1.as_any().downcast_ref::<Plane>() {
        (p, s2.as_any().downcast_ref::<CylinderSurface>()?)
    } else {
        (s2.as_any().downcast_ref::<Plane>()?, s1.as_any().downcast_ref::<CylinderSurface>()?)
    };
    let axis = *cyl.axis.as_ref();
    let normal = *plane.normal_dir.as_ref();
    if normal.cross(axis).norm() > 1e-9 {
        return None;
    }
    let height = (plane.origin - cyl.center).dot(normal) / axis.dot(normal);
    let center = cyl.center + axis * height;
    let tol = (4. * f64::EPSILON * center.coords().norm())
        .min(2. * ON_CURVE_TOL)
        .min(1e-5 * cyl.radius);
    if tol <= ON_CURVE_TOL || (b - a).dot(axis).abs() > tol {
        return None;
    }
    let radius = |p: Point3| {
        let v = p - cyl.center;
        let h = v.dot(axis);
        let r = (v - axis * h).norm();
        ((p - plane.origin).dot(normal).abs() <= tol
            && (h - height).abs() <= tol
            && (r - cyl.radius).abs() <= tol)
            .then_some(r)
    };
    if (radius(a)? - radius(b)?).abs() > tol {
        return None;
    }
    Some(Circle { center, radius: cyl.radius })
}

/// Interior samples of half-edge `he`, from its origin toward its
/// destination (endpoints excluded). Empty when the edge is straight, its
/// curve is undecidable, or it is already as dense as the target spacing.
pub(crate) fn edge_interior_samples(
    topo: &Topology,
    geom: &GeometryStore,
    he: HalfEdgeId,
    params: &TessellationParams,
) -> Vec<Point3> {
    // Every lookup is fallible: the boolean pipeline tessellates its
    // operands between splitting and sewing, when a twin can still name a
    // half-edge, loop or face the split has since removed. Such an edge
    // simply stays straight.
    let Some(h) = topo.half_edges.get(he) else {
        return Vec::new();
    };
    let Some(twin) = h.twin else {
        return Vec::new();
    };
    let Some(t) = topo.half_edges.get(twin) else {
        return Vec::new();
    };
    let face_of = |h: &solidgrad_topo::HalfEdge| {
        let l = topo.loops.get(h.loop_id?)?;
        let f = l.face?;
        topo.faces.get(f).map(|face| (f, face.surface_index))
    };
    let (Some((f1, i1)), Some((f2, i2))) = (face_of(h), face_of(t)) else {
        return Vec::new();
    };
    let (va, vb) = (h.origin, t.origin);
    if va == vb {
        return Vec::new();
    }
    for (id, edge, flip) in [(f1, he, false), (f2, twin, true)] {
        if let Some(n) = crate::opening::outer_steps(topo, id, params) {
            let face = &topo.faces[id];
            if let Some(side) = topo.loop_half_edges(face.outer_loop).position(|e| e == edge) {
                let surface = &geom.surfaces[face.surface_index];
                let ((u0, u1), (v0, v1)) = surface.domain();
                return (1..n)
                    .map(|i| {
                        let t = crate::opening::edge_uv(side, if flip { n - i } else { i }, n);
                        surface.evaluate(solidgrad_math::Point2::new(
                            u0 + (u1 - u0) * t.x,
                            v0 + (v1 - v0) * t.y,
                        ))
                    })
                    .collect();
            }
        }
    }
    if let Some((id, side, flip)) = topo.bezier_side(he) {
        let face = &topo.faces[id];
        let n = crate::patch_steps(face.bezier_grid.unwrap(), params, face.helical_panel)[side % 2];
        let surface = &geom.surfaces[face.surface_index];
        return (1..n)
            .map(|i| {
                let k = if (side >= 2) ^ flip { n - i } else { i };
                let t = k as f64 / n as f64;
                let (u, v) = match side {
                    0 => (t, 0.),
                    1 => (1., t),
                    2 => (t, 1.),
                    _ => (0., t),
                };
                surface.evaluate(solidgrad_math::Point2::new(u, v))
            })
            .collect();
    }
    // Canonical direction: always sample from the lower vertex key, so the
    // two faces sharing this edge compute bit-identical points.
    let (lo, hi, flip) = if va < vb {
        (va, vb, false)
    } else {
        (vb, va, true)
    };
    let (Some(a), Some(b)) = (topo.vertices.get(lo), topo.vertices.get(hi)) else {
        return Vec::new();
    };
    let (a, b) = (a.point, b.point);
    // The opposite cap must use the same angular stations as the
    // shortened vertical corners, including adaptive tessellation.
    let opposite = || {
        let chain = topo.drilled_chain?;
        for (i, j) in [(i1, i2), (i2, i1)] {
            if (1..8).step_by(2).any(|k| chain.sides[k] == i) && j < chain.base && !chain.sides.contains(&j) {
                let c = geom.surfaces.get(i)?.as_any().downcast_ref::<CylinderSurface>()?;
                let axis = *c.axis.as_ref();
                return Some((c.center + axis * (a - c.center).dot(axis), c.radius));
            }
        }
        None
    };
    if let Some((center, radius)) = solidgrad_primitives::drilled_quarter(topo, geom, he).or_else(opposite) {
        let n = params.circle_segments_for_radius(radius).div_ceil(4).max(1);
        if let Some(chain) = topo.drilled_chain {
            // The meridian between adjacent treatments has its own
            // tube radius and must retain the ordinary cross-section.
            let pair = [i1, i2];
            let corner = (1..8).step_by(2).find(|&k| {
                pair.contains(&chain.sides[k])
                    || (pair.contains(&(chain.base + k)) && pair.contains(&chain.cap))
            });
            if let Some((x, angles)) = corner.and_then(|k| plate_corner(topo, geom, k, n as usize)) {
                let (u, v) = (a - center, b - center);
                let reverse = v.dot(x) > u.dot(x);
                let (u, v) = if reverse { (v, u) } else { (u, v) };
                let mut pts: Vec<_> = angles[1..angles.len()-1].iter().map(|theta| {
                    let (s, c) = theta.sin_cos();
                    center + u * c + v * s
                }).collect();
                if reverse != flip {
                    pts.reverse();
                }
                return pts;
            }
        }
        return (1..n).map(|i| {
            let t = (if flip { n - i } else { i }) as f64 / n as f64;
            let (sin, cos) = (t * std::f64::consts::FRAC_PI_2).sin_cos();
            center + (a - center) * cos + (b - center) * sin
        }).collect();
    }
    // A finished hole has three coaxial circles. Use the expanded
    // radius to choose the same angular subdivisions for all three,
    // including a tangent torus where generic carrier inference fails.
    for [_, wall, band] in topo.bore_finishes() {
        if i1 != i2 && [i1, i2].iter().any(|&i| i == wall || i == band) {
            if let Some(torus) = geom.surfaces[band].as_any().downcast_ref::<solidgrad_geom::TorusSurface>() {
                if let Some(circle) = axial_circle(torus.center, *torus.axis.as_ref(), a, b) {
                    let mut sampling = *params;
                    sampling.circle_segments = params.circle_segments_for_radius(torus.major_radius);
                    let mut pts = sample_arc_grid(circle, a, b, &sampling, Some(0));
                    if flip {
                        pts.reverse();
                    }
                    return pts;
                }
            }
        }
    }
    // Order the face pair canonically too: the carrier match is symmetric,
    // but the float path through it should not depend on which side asks.
    let (ia, ib) = if f1 < f2 { (i1, i2) } else { (i2, i1) };
    let (Some(s1), Some(s2)) = (geom.surfaces.get(ia), geom.surfaces.get(ib)) else {
        return Vec::new();
    };
    let (s1, s2) = (s1.as_ref(), s2.as_ref());
    // A rolling corner can meet a torus at one end and a cylinder at
    // the other. Both rims must use the same uniform angular schedule
    // as the torus grid, even outside a frozen capture.
    let (sphere, band, cap) = if s1.as_any().is::<SphereSurface>() {
        (s1, s2, f1.min(f2))
    } else {
        (s2, s1, f1.max(f2))
    };
    if let Some(s) = sphere.as_any().downcast_ref::<SphereSurface>() {
        if topo.loop_len(topo.faces[cap].outer_loop) == 3 && s.contact_arc(band, a, b) {
            let circle = Circle { center: s.center, radius: s.radius };
            let (u, v) = (a - s.center, b - s.center);
            let theta = u.cross(v).norm().atan2(u.dot(v));
            let mut pts = sample_arc_uniform(circle, u, v, theta, params, 0.);
            if flip {
                pts.reverse();
            }
            return pts;
        }
    }
    let (Some(c1), Some(c2)) = (carrier(s1), carrier(s2)) else {
        return Vec::new();
    };
    let Some(circle) = shared_circle(c1, c2, a, b)
        .or_else(|| rounded_section(s1, s2, a, b))
    else {
        return Vec::new();
    };
    let floor = UNIFORM_ARC_GRID.with(|grid| {
        let grid = grid.borrow();
        let map = grid.as_ref()?;
        Some(map.get(&f1).or_else(|| map.get(&f2)).copied().unwrap_or(0))
    });
    // A world-anchored grid moves relative to the outside fillet when
    // the part rotates. For the intact outer arc of a joined cap, use
    // the same sag density but measure the steps from the shared ends.
    #[cfg(feature = "joined-bore-study")]
    let floor = floor.or_else(|| {
        use solidgrad_topo::Orientation;
        for (plane, wall, edge) in [(f1, f2, h), (f2, f1, t)] {
            let cap = &topo.faces[plane];
            let side = &topo.faces[wall];
            if edge.loop_id == Some(cap.outer_loop)
                && cap.inner_loops.len() == 1
                && side.orientation == Orientation::Forward
                && geom.surfaces[cap.surface_index].as_any().is::<Plane>()
                && geom.surfaces[side.surface_index].as_any().is::<CylinderSurface>()
                && crate::convex_ring::joined::root(topo, geom, cap.inner_loops[0]).is_some()
            {
                return Some(crate::canonical_arc::arc_segments(
                    circle.radius, params.circle_segments_for_radius(circle.radius),
                ));
            }
        }
        None
    });
    if floor.is_some() && topo.split_arc_opening {
        for (wall, cap) in [(f1, f2), (f2, f1)] {
            if let Some(direction) = crate::paired_chords::crossing(topo, geom, wall, cap) {
                let Some(c) = geom.surfaces[topo.faces[wall].surface_index]
                    .as_any().downcast_ref::<CylinderSurface>() else { continue };
                let axis = *c.axis.as_ref();
                let (u, v) = (a - circle.center, b - circle.center);
                let sweep = axis.dot(u.cross(v)).atan2(u.dot(v));
                let n = params.circle_segments_for_radius(circle.radius);
                let pair = crate::paired_chords::ChordPair::for_rail(topo, wall, sweep, n, direction);
                let mut pts = pair.points(circle.center, axis, u, sweep);
                if flip { pts.reverse(); }
                return pts;
            }
        }
    }
    let mut pts = sample_arc_grid(circle, a, b, params, floor);
    if bore_grid(topo) {
        let wall = if geom.surfaces[i1].as_any().is::<Plane>() { f2 } else { f1 };
        let (u, v) = (a - circle.center, b - circle.center);
        let ang_tol = (16.0 * f64::EPSILON * circle.center.coords().norm() / circle.radius.max(1e-6))
            .min(1e-5)
            .max(1e-9);
        if u.dot(v).abs() < ang_tol * circle.radius * circle.radius {
            if let Some((x, angles)) = bore_corner(topo, geom, wall, pts.len() + 1) {
                if !angles.is_empty() {
                    let reverse = v.dot(x) > u.dot(x);
                    let (u, v) = if reverse { (v, u) } else { (u, v) };
                    pts = angles[1..angles.len() - 1].iter().map(|a| {
                        let (s, c) = a.sin_cos();
                        circle.center + u * c + v * s
                    }).collect();
                    if reverse {
                        pts.reverse();
                    }
                }
            }
        }
    }
    if flip {
        pts.reverse();
    }
    pts
}

/// Points strictly between `a` and `b` on the short arc of `circle`, on the
/// canonical arc grid ([`crate::canonical_arc`]) — the grid booleans freeze
/// split rims onto. Sampling arcs there is what lets an untouched extrude
/// wall meet a boolean's imprint of the same circle on its neighbour (the
/// K1 wrist flange ∪ D union: a sparse wall rail against a dense imprinted
/// hole, 202 open edges) with identical points.
///
/// An edge spanning under [`MIN_GRID_SPAN`] steps is left alone, where the
/// step is the coarser of the grid step and the requested tessellation
/// step: the edge is already sampled at grid density (a frozen rim, an SSI
/// polyline) or at least as finely as the caller asked for (a STEP import's
/// 64-per-turn arcs at a 16-segment request), and threading more points
/// into it would only add triangles, not close anything.
#[cfg(test)]
fn sample_arc(circle: Circle, a: Point3, b: Point3, params: &TessellationParams) -> Vec<Point3> {
    sample_arc_grid(circle, a, b, params, None)
}

fn sample_arc_grid(
    circle: Circle,
    a: Point3,
    b: Point3,
    params: &TessellationParams,
    floor: Option<u32>,
) -> Vec<Point3> {
    let u = a - circle.center;
    let vb = b - circle.center;
    // Rounded endpoints can have slightly different radii. atan2
    // cancels both lengths and stays well conditioned on short arcs.
    let theta = u.cross(vb).norm().atan2(u.dot(vb));
    if !(1e-9..=MAX_EDGE_ARC).contains(&theta) {
        return Vec::new();
    }
    if let Some(n) = floor {
        let mut sampling = *params;
        sampling.circle_segments = sampling.circle_segments.max(n);
        return sample_arc_uniform(circle, u, vb, theta, &sampling, ON_CURVE_TOL);
    }
    // Travel the short way: counterclockwise about u × vb.
    let normal = u.cross(vb);
    if normal.norm() < 1e-12 {
        return Vec::new();
    }
    let segments = params.circle_segments_for_radius(circle.radius);
    let n = crate::canonical_arc::arc_segments(circle.radius, segments);
    // Fill only an edge coarser than BOTH the canonical grid and the
    // requested density. A STEP import already carries arcs at 64 per turn;
    // filling those onto the sag-1e-3 grid at a coarse request tripled the
    // mesh (an imported annulus: 578 → 1830 tris) without closing anything.
    // `segments` is the request at this radius (tolerance-driven params
    // raise it there), so chord/angular tolerances still decide.
    let step = (2.0 * PI / n as f64).max(2.0 * PI / segments.max(3) as f64);
    if theta < MIN_GRID_SPAN * step {
        return Vec::new();
    }
    let mut pts = crate::canonical_arc::canonical_arc_points(
        circle.center,
        circle.radius,
        normal,
        a,
        b,
        segments,
    );
    // [start, interior…, end] → interior only.
    pts.pop();
    if !pts.is_empty() {
        pts.remove(0);
    }
    pts
}

/// Grid steps an edge must span before arc samples are threaded into it.
const MIN_GRID_SPAN: f64 = 1.5;

// A Boolean can freeze a full rim on a fine grid but leave sketch arcs
// coarse. Match the angular density for sparse cylindrical rails. Use
// only existing topology counts so changing the radius within a fixed
// topology doesn't change the schedule of a frozen plan.
fn rim_density(topo: &Topology, geom: &GeometryStore, requested: u32) -> HashMap<FaceId, u32> {
    let mut seeds = Vec::new();
    let adjacent = |e: HalfEdgeId| {
        let t = topo.half_edges.get(topo.half_edges[e].twin?)?;
        let id = topo.loops.get(t.loop_id?)?.face?;
        topo.faces.get(id).map(|f| (id, f.surface_index))
    };
    let rings = |id: FaceId| {
        let face = &topo.faces[id];
        std::iter::once(face.outer_loop).chain(face.inner_loops.iter().copied())
    };
    for (id, face) in &topo.faces {
        let Some(plane) = geom.surfaces[face.surface_index]
            .as_any()
            .downcast_ref::<Plane>()
        else {
            continue;
        };
        for ring in rings(id) {
            let n = topo.loop_len(ring).min(crate::EXPLICIT_SEG_CEIL as usize) as u32;
            if n <= requested {
                continue;
            }
            let Some((_, wall)) = adjacent(topo.loops[ring].half_edge) else {
                continue;
            };
            let Some(cyl) = geom.surfaces[wall]
                .as_any()
                .downcast_ref::<CylinderSurface>()
            else {
                continue;
            };
            if plane.normal_dir.as_ref().cross(*cyl.axis.as_ref()).norm() < 1e-9
                && topo
                    .loop_half_edges(ring)
                    .all(|e| adjacent(e).is_some_and(|(_, s)| s == wall))
            {
                seeds.push((n, id));
            }
        }
    }
    // A disjoint union can share a shell ID. Walk actual twin links,
    // starting at the densest ring, to keep independent components local.
    seeds.sort_unstable_by_key(|s| std::cmp::Reverse(s.0));
    let mut density = HashMap::new();
    let mut pending = Vec::new();
    for (n, seed) in seeds {
        pending.push(seed);
        while let Some(id) = pending.pop() {
            let std::collections::hash_map::Entry::Vacant(slot) = density.entry(id) else {
                continue;
            };
            slot.insert(n);
            for ring in rings(id) {
                pending.extend(
                    topo.loop_half_edges(ring)
                        .filter_map(|e| adjacent(e).map(|(other, _)| other)),
                );
            }
        }
    }
    // Only propagate to cylindrical patches with two axial generators
    // and transverse planar caps. Complete rings already have their own
    // schedule. Resampling them independently edge by edge could insert
    // points on just one rim when angular spans differ by roundoff.
    density.retain(|&id, _| {
        let face = &topo.faces[id];
        let Some(cyl) = geom.surfaces[face.surface_index]
            .as_any()
            .downcast_ref::<CylinderSurface>()
        else {
            return false;
        };
        if !face.inner_loops.is_empty() {
            return false;
        }
        let mut generators = 0;
        for e in topo.loop_half_edges(face.outer_loop) {
            let Some((_, side)) = adjacent(e) else {
                return false;
            };
            let Some(plane) = geom.surfaces[side].as_any().downcast_ref::<Plane>() else {
                return false;
            };
            let normal = plane.normal_dir.as_ref();
            if normal.dot(*cyl.axis.as_ref()).abs() < 1e-9 {
                generators += 1;
            } else if normal.cross(*cyl.axis.as_ref()).norm() > 1e-9 {
                return false;
            }
        }
        generators == 2
    });
    density
}

type RimDensity = Option<HashMap<FaceId, u32>>;
thread_local! {
    static UNIFORM_ARC_GRID: RefCell<RimDensity> = const { RefCell::new(None) };
}

/// Run `f` with arc edges sampled on a uniform per-edge subdivision at the
/// tessellation step instead of the canonical grid.
///
/// The frozen tessellation of the differentiable seam needs this: its FD
/// oracles re-capture a plan at θ ± h, and the canonical grid's count and
/// angles move with the radius, so the two sides of a stencil would carry
/// different discretizations. A uniform split of each edge into
/// `ceil(arc / step)` spans keeps the count fixed while the geometry moves.
/// Scoped to the calling thread and restored on exit (including unwind).
pub(crate) fn with_uniform_arc_grid<R>(
    topo: &Topology,
    geom: &GeometryStore,
    requested: u32,
    f: impl FnOnce() -> R,
) -> R {
    struct Restore(RimDensity);
    impl Drop for Restore {
        fn drop(&mut self) {
            UNIFORM_ARC_GRID.with(|c| c.replace(self.0.take()));
        }
    }
    let grid = rim_density(topo, geom, requested);
    let _restore = Restore(UNIFORM_ARC_GRID.with(|c| c.replace(Some(grid))));
    f()
}

/// Uniform subdivision of an arc of `theta` from `u` toward `vb` (both
/// relative to the centre) into spans no wider than the tessellation step.
fn sample_arc_uniform(
    circle: Circle,
    u: Vec3,
    vb: Vec3,
    theta: f64,
    params: &TessellationParams,
    projection_tol: f64,
) -> Vec<Point3> {
    let w_raw = vb - u * (vb.dot(u) / u.dot(u));
    let w_len = w_raw.norm();
    if w_len < 1e-12 {
        return Vec::new();
    }
    let w = w_raw * (circle.radius / w_len);
    let n = params.circle_segments_for_radius(circle.radius).max(3) as f64;
    let step = 2.0 * PI / n;
    // Subtracting a translated centre loses up to a few world-space
    // ulps at each end. Convert that uncertainty to a fraction of a
    // segment so an integer span doesn't gain a sample on translation.
    // Never suppress a resolved excess of even 0.001 of a segment.
    // The same arc may come from rounded STEP endpoints, including
    // coordinates subsequently translated back into a local frame.
    let noise = (4.0 * f64::EPSILON * circle.center.coords().norm())
        .max(projection_tol.min(1e-6 * circle.radius));
    let slack = (noise / (circle.radius * step)).clamp(1e-9, 1e-3);
    let k = (theta / step - slack).ceil() as usize;
    if k <= 1 {
        return Vec::new();
    }
    (1..k)
        .map(|i| {
            let t = theta * i as f64 / k as f64;
            circle.center + u * t.cos() + w * t.sin()
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn circle_z(r: f64) -> Circle {
        Circle {
            center: Point3::origin(),
            radius: r,
        }
    }

    #[test]
    fn distant_section_requires_two_consistent_supports() {
        let base = Point3::new(1e9, -2e9, 3e9);
        let z = Vec3::z();
        let plane = Plane::from_normal(base, z);
        let cylinder = CylinderSurface::with_axis(base - z, z, 3.);
        let a = base + Vec3::x() * 3.;
        let b = base + Vec3::y() * 3. + z * 1.5e-6;
        assert!(shared_circle(carrier(&plane).unwrap(), carrier(&cylinder).unwrap(), a, b).is_none());
        for arc in [
            rounded_section(&plane, &cylinder, a, b),
            rounded_section(&cylinder, &plane, b, a),
        ] {
            let circle = arc.unwrap();
            assert_eq!(circle.center, base);
            assert_eq!(circle.radius, 3.);
        }
        assert!(rounded_section(&plane, &cylinder, a, b + z * 2e-6).is_none());
        assert!(rounded_section(&plane, &cylinder, a, b + Vec3::y() * 3e-6).is_none());
        let oblique = Plane::from_normal(base, z + Vec3::x() * 1e-6);
        assert!(rounded_section(&oblique, &cylinder, a, b).is_none());
        let origin = Point3::origin();
        let local = Plane::from_normal(origin, z);
        let c = CylinderSurface::with_axis(origin, z, 3.);
        assert!(rounded_section(&local, &c, origin + (a - base), origin + (b - base)).is_none());
    }

    #[test]
    fn rounded_projected_arcs_ignore_only_sub_tolerance_phase_error() {
        let params = TessellationParams::from_segments(192);
        let circle = circle_z(1.25);
        let point = |a: f64| Point3::new(1.25 * a.cos(), 1.25 * a.sin(), 0.);
        let count = |extra| {
            sample_arc_grid(circle, point(0.), point(PI / 32. + extra), &params, Some(0)).len()
        };
        assert_eq!(count(2e-7), 2);
        assert_eq!(count(2e-6), 3);
        let o = Point3::new(1e9, -2e9, 3e9);
        let a = o + Vec3::x();
        assert!(axial_circle(o, Vec3::z(), a, o + Vec3::y() * 1.000004).is_none());
    }

    #[test]
    fn distant_integer_arc_preserves_uniform_sample_count() {
        let params = TessellationParams::from_segments(96);
        let center = Point3::new(1e9, -2e9, 3e9);
        let point = |t: f64| center + Vec3::new(t.cos(), t.sin(), 0.) * 1.25;
        for i in 0..32 {
            let start = i as f64 * PI / 16. + 0.54;
            let a = point(start);
            let circle = Circle {
                center,
                radius: (a - center).norm(),
            };
            for (extra, count) in [(0., 2), (0.001, 3)] {
                let b = point(start + PI / 16. + extra);
                let samples = sample_arc_grid(circle, a, b, &params, Some(0));
                assert_eq!(samples.len(), count);
            }
        }
    }

    #[test]
    fn sparse_rim_uses_existing_density_without_subdividing_dense_edges() {
        let circle = circle_z(20.);
        let p = TessellationParams::from_segments(64);
        let point = |t: f64| Point3::new(20. * t.cos(), 20. * t.sin(), 0.);
        let sample = |t, n| sample_arc_grid(circle, point(0.), point(t), &p, Some(n));
        assert_eq!(sample(PI / 8., 0).len(), 3);
        assert_eq!(sample(PI / 8., 400).len(), 24);
        assert!(sample(2. * PI / 400., 400).is_empty());
        assert_eq!(sample(3. * PI / 400., 400).len(), 1);
    }

    #[test]
    fn short_arc_takes_the_canonical_grid() {
        let r = 10.0;
        let a = Point3::new(r, 0.0, 0.0);
        let t = PI / 4.0;
        let b = Point3::new(r * t.cos(), r * t.sin(), 0.0);
        let p = TessellationParams::from_segments(64);
        let pts = sample_arc(circle_z(r), a, b, &p);
        let n = crate::canonical_arc::arc_segments(r, 64) as f64;
        let step = 2.0 * PI / n;
        // Every grid angle strictly inside (0, 45°).
        assert_eq!(pts.len(), ((t / step) - 1e-9).floor() as usize);
        let mut last = 0.0;
        for q in &pts {
            assert!(((q - Point3::origin()).norm() - r).abs() < 1e-9);
            let ang = q.y.atan2(q.x);
            assert!(ang > last && ang < t, "monotonic inside the arc");
            assert!(
                ((ang / step) - (ang / step).round()).abs() < 1e-6,
                "on the grid"
            );
            last = ang;
        }
        // The twin direction yields the same points, reversed.
        let mut back = sample_arc(circle_z(r), b, a, &p);
        back.reverse();
        assert_eq!(back.len(), pts.len());
        for (x, y) in back.iter().zip(&pts) {
            assert!((x - y).norm() < 1e-12);
        }
    }

    #[test]
    fn already_dense_edge_gets_nothing() {
        let r = 10.0;
        let n = crate::canonical_arc::arc_segments(r, 64) as f64;
        let a = Point3::new(r, 0.0, 0.0);
        let t = 2.0 * PI / n;
        let b = Point3::new(r * t.cos(), r * t.sin(), 0.0);
        let p = TessellationParams::from_segments(64);
        assert!(sample_arc(circle_z(r), a, b, &p).is_empty());
    }

    /// A STEP import samples arcs at 64 per turn. At a coarser request those
    /// edges are already fine enough: filling them onto the canonical grid
    /// tripled an imported annulus (578 → 1830 tris) and closed nothing.
    /// A finer request still fills them.
    #[test]
    fn edge_finer_than_the_request_gets_nothing() {
        let r = 20.0;
        let t = 2.0 * PI / 64.0;
        let a = Point3::new(r, 0.0, 0.0);
        let b = Point3::new(r * t.cos(), r * t.sin(), 0.0);
        let coarse = TessellationParams::from_segments(16);
        assert!(sample_arc(circle_z(r), a, b, &coarse).is_empty());
        let fine = TessellationParams::from_segments(256);
        assert!(!sample_arc(circle_z(r), a, b, &fine).is_empty());
    }

    #[test]
    fn half_circle_edge_fails_closed() {
        let r = 10.0;
        let p = TessellationParams::from_segments(64);
        let pts = sample_arc(
            circle_z(r),
            Point3::new(r, 0.0, 0.0),
            Point3::new(-r, 1e-3, 0.0),
            &p,
        );
        assert!(pts.is_empty());
    }
}
