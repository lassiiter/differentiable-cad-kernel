//! Paired cap and wall rails for through cuts with circular sketch arcs.
//! Retain the circular pieces on each side of the opening, including
//! their sketch supports, before any classification probe or gap repair.

mod tangent;

use crate::BooleanOp;
use std::collections::HashMap;
use std::f64::consts::{PI, TAU};
use solidgrad_geom::{CylinderSurface, GeometryStore, Plane, SurfaceKind};
use solidgrad_math::{Point3, Vec3};
use solidgrad_primitives::BRepSolid;
use solidgrad_topo::{Orientation, ShellType, Topology, VertexId};

const EPS: f64 = 1e-9;
const CLEAR: f64 = 1e-6;
// Stay outside the tangency exclusion in continuous section integrals.
const TANGENCY: f64 = 1e-8;

pub(crate) use self::tangent::resolved_step as resolved_arc_step;
pub(crate) use self::coord_excess as world_coord_excess;

/// Componentwise binary64 coordinate-quantization bound when projecting the
/// difference of two world points onto a unit direction.
#[inline]
pub(super) fn projected_roundoff(a: Point3, b: Point3, dir: Vec3) -> f64 {
    4. * f64::EPSILON
        * (dir.x.abs() * a.x.abs().max(b.x.abs())
            + dir.y.abs() * a.y.abs().max(b.y.abs())
            + dir.z.abs() * a.z.abs().max(b.z.abs()))
}

/// Residual of `err` after removing componentwise binary64 quantization noise
/// between two world points `a` and `b` plus an optional per-axis margin.
#[inline]
pub(super) fn coord_excess(err: Vec3, a: Point3, b: Point3, extra: Vec3) -> Vec3 {
    Vec3::new(
        (err.x.abs() - 4. * f64::EPSILON * a.x.abs().max(b.x.abs()) - extra.x).max(0.),
        (err.y.abs() - 4. * f64::EPSILON * a.y.abs().max(b.y.abs()) - extra.y).max(0.),
        (err.z.abs() - 4. * f64::EPSILON * a.z.abs().max(b.z.abs()) - extra.z).max(0.),
    )
}

struct Arc {
    surface: usize,
    start: f64,
    end: f64,
}

// A wall crossing belongs to an arc or to the straight closing
// segment. Only the latter needs a new intersection coordinate.
enum Crossing {
    Arc(usize),
    Chord(Point3),
}

enum Opening {
    Enclosed,
    Notch {
        lower: Crossing,
        upper: Crossing,
        beta: f64,
    },
}

struct Section {
    center: Point3,
    x: Vec3,
    y: Vec3,
    z: Vec3,
    radius: f64,
    low: [f64; 3],
    high: [f64; 3],
}

impl Section {
    fn point(&self, u: f64, v: f64) -> Point3 {
        self.center + self.x * u + self.y * v + self.z * self.low[2]
    }

    fn circle(&self, a: f64) -> Point3 {
        self.point(self.radius * a.cos(), self.radius * a.sin())
    }

    // At a single endpoint contact there is no new station on the
    // chord. Either the complete arc is inside, or the wall cuts off
    // a circular segment starting or ending at that very station.
    fn endpoint_contact(&self, arcs: &[Arc], d: f64) -> Option<Opening> {
        let r = self.radius;
        let start = arcs.first()?.start;
        let end = arcs.last()?.end;
        let scale = (self.center - Point3::origin()).norm() + r + d;
        let roundoff = (64. * f64::EPSILON * scale).min(EPS);
        let clearance = |q: f64| d - r * q.cos();
        let (a, b) = (clearance(start), clearance(end));
        let at_start = a.abs() <= roundoff && b > CLEAR;
        if !at_start && !(b.abs() <= roundoff && a > CLEAR) {
            return None;
        }
        let contact = if at_start { start } else { end };
        // At tangency the radial test loses first-order information.
        // Also require coincidence with the wall-facing generator.
        if (r - d).abs() <= TANGENCY {
            return ((r - d).abs() <= roundoff && r * contact.sin().abs() <= roundoff)
                .then_some(Opening::Enclosed);
        }
        // The unwrapped sweep starts in [-2π, 0]. With the other
        // endpoint strictly inside, only a sweep through zero clips.
        if end <= 0. {
            return Some(Opening::Enclosed);
        }
        let half = ((r - d) * (r + d)).sqrt();
        if half <= CLEAR {
            return None;
        }
        let beta = half.atan2(d);
        let q = if at_start { beta } else { -beta };
        if arcs
            .windows(2)
            .any(|pair| (pair[0].end - q).abs() * r <= CLEAR)
        {
            return None;
        }
        let owner = arcs.iter().position(|arc| arc.start < q && q < arc.end)?;
        let corner = Crossing::Chord(self.circle(contact));
        let crossing = Crossing::Arc(owner);
        let (lower, upper) = if at_start {
            (corner, crossing)
        } else {
            (crossing, corner)
        };
        Some(Opening::Notch { lower, upper, beta })
    }

    // The marked cylindrical rails are uniform samples of the original
    // sketch. Walk them from the end of the sole straight side, requiring
    // an intact extrusion with two planar caps and a single positive sweep.
    fn tool(&self, tool: &BRepSolid) -> Option<(usize, Vec<Arc>)> {
        let t = &tool.topology;
        if t.shells.len() != 1 || t.solids.len() != 1 || !crate::validate::paired_boundary(tool) {
            return None;
        }
        let z = self.z;
        let height = |p: Point3| (p - self.center).dot(z);
        let mut caps = [None; 2];
        let mut chord = None;
        let mut walls = HashMap::new();
        for f in t.faces.values() {
            if f.orientation != Orientation::Forward || !f.inner_loops.is_empty() {
                return None;
            }
            let i = f.surface_index;
            let surface = tool.geometry.surfaces[i].as_any();
            let vs = t.loop_vertices(f.outer_loop);
            if let Some(p) = surface.downcast_ref::<Plane>() {
                let n = *p.normal_dir.as_ref();
                if vs.iter().any(|&v| {
                    let pt = t.vertices[v].point;
                    (pt - p.origin).dot(n).abs() > EPS + projected_roundoff(pt, p.origin, n)
                }) {
                    return None;
                }
                if n.cross(z).norm() < 1e-12 {
                    let cap = &mut caps[usize::from(n.dot(z) > 0.)];
                    if cap
                        .replace((
                            height(p.origin),
                            vs.len(),
                            projected_roundoff(p.origin, self.center, z),
                        ))
                        .is_some()
                    {
                        return None;
                    }
                } else if n.dot(z).abs() > 1e-12
                    || vs.len() != 4
                    || chord.replace((i, vs)).is_some()
                {
                    return None;
                }
            } else {
                let c = surface.downcast_ref::<CylinderSurface>()?;
                let n = f.sketch_arc_steps?;
                if n < 2
                    || vs.len() != 2 * (n + 1)
                    || (c.radius - self.radius).abs() > EPS
                    || coord_excess(c.center - self.center, c.center, self.center, Vec3::zeros())
                        .norm()
                        > EPS
                    || (*c.axis.as_ref() - z).norm() > 1e-12
                    || walls.insert(vs[0], (i, vs)).is_some()
                {
                    return None;
                }
            }
        }
        let (bottom, count, bottom_tol) = caps[0]?;
        let (top, other, top_tol) = caps[1]?;
        if bottom >= self.low[2] - CLEAR
            || top <= self.high[2] + CLEAR
            || count != other
            || t.vertices.len() != 2 * count
            || walls.is_empty()
        {
            return None;
        }
        let (line, vs) = chord?;
        let lift = z * (top - bottom);
        let lift_extra = Vec3::new(z.x.abs(), z.y.abs(), z.z.abs()) * (top_tol + bottom_tol);
        let point = |v| t.vertices[v].point;
        let p = point(vs[1]);
        let q = point(vs[0]);
        let n = tool.geometry.surfaces[line]
            .as_any()
            .downcast_ref::<Plane>()?
            .normal_dir;
        if coord_excess(point(vs[2]) - p - lift, point(vs[2]), p, lift_extra).norm() > EPS
            || coord_excess(point(vs[3]) - q - lift, point(vs[3]), q, lift_extra).norm() > EPS
            || (p - q).cross(z).dot(*n.as_ref()) <= CLEAR
        {
            return None;
        }
        let mut v = vs[1];
        let d = p - self.center;
        let start = d.dot(self.y).atan2(d.dot(self.x)).rem_euclid(TAU) - TAU;
        let mut angle = start;
        let mut arcs = Vec::new();
        let mut samples = 1;
        while v != vs[0] {
            let (surface, ring) = walls.remove(&v)?;
            let steps = ring.len() / 2 - 1;
            let from = angle;
            let mut last = point(v) - self.center;
            for j in 0..=steps {
                let a = point(ring[j]);
                let b = point(ring[2 * steps + 1 - j]);
                let r = a - self.center;
                let r_norm = r.norm();
                let r_tol = if r_norm > 0. {
                    projected_roundoff(a, self.center, r / r_norm)
                } else {
                    0.
                };
                if height(a).abs() > EPS + projected_roundoff(a, self.center, z)
                    || coord_excess(b - a - lift, b, a, lift_extra).norm() > EPS
                    || (r_norm - self.radius).abs() > EPS + r_tol
                {
                    return None;
                }
                if j > 0 {
                    let turn = z.dot(last.cross(r)).atan2(last.dot(r));
                    if !(turn > 0. && turn < PI) {
                        return None;
                    }
                    angle += turn;
                }
                last = r;
            }
            arcs.push(Arc {
                surface,
                start: from,
                end: angle,
            });
            samples += steps;
            v = ring[steps];
        }
        if !walls.is_empty() || samples != count || angle - start >= TAU {
            return None;
        }
        Some((line, arcs))
    }
}

/// In an arc extrusion, count two straight rails in addition to the
/// planar caps. A circular segment closed by one chord is a separate
/// construction whose cap and wall may have different subdivisions.
pub(super) fn has_slot_walls(tool: &BRepSolid) -> bool {
    tool.topology
        .faces
        .values()
        .filter(|f| f.sketch_arc_steps.is_none())
        .nth(3)
        .is_some()
}

pub(super) fn apply(
    stock: &BRepSolid,
    tool: &BRepSolid,
    op: BooleanOp,
    segments: u32,
    history: Option<&mut crate::history::Draft>,
) -> Option<Result<BRepSolid, crate::ssi::SsiError>> {
    let (stock, tool) = match op {
        BooleanOp::Difference => (stock, tool),
        BooleanOp::Intersection
            if stock
                .topology
                .faces
                .values()
                .any(|f| f.sketch_arc_steps.is_some()) =>
        {
            (tool, stock)
        }
        BooleanOp::Intersection => (stock, tool),
        _ => return None,
    };
    if stock.topology.faces.len() != 6 {
        return None;
    }
    let first = tool
        .topology
        .faces
        .values()
        .find(|f| f.sketch_arc_steps.is_some())?;
    let c = tool.geometry.surfaces[first.surface_index]
        .as_any()
        .downcast_ref::<CylinderSurface>()?;
    let faces: Vec<_> = stock
        .topology
        .faces
        .values()
        .map(|f| f.surface_index)
        .collect();
    if op == BooleanOp::Difference {
        if let Some(result) = tangent::apply(stock, tool, c, &faces, history) {
            return Some(result);
        }
    }
    chord_opening(stock, tool, c, &faces, segments, op)
}

fn chord_opening(
    stock: &BRepSolid,
    tool: &BRepSolid,
    c: &CylinderSurface,
    faces: &[usize],
    segments: u32,
    op: BooleanOp,
) -> Option<Result<BRepSolid, crate::ssi::SsiError>> {
    let uncertain = || {
        Some(Err(crate::ssi::SsiError::Uncertified {
            a: SurfaceKind::Plane,
            b: SurfaceKind::Cylinder,
        }))
    };
    let z = *c.axis.as_ref();
    let r = c.radius;
    let plane = |i: usize| stock.geometry.surfaces[i].as_any().downcast_ref::<Plane>();
    for &id in faces {
        let x = *plane(id)?.normal_dir.as_ref();
        let d = (plane(id)?.origin - c.center).dot(x);
        // Subtraction uses the near-wall construction only. For
        // intersections, keep an enclosed profile on the same rails
        // as it moves farther inside the block. Choose the closest
        // lateral plane so a distant side cannot mask a near contact.
        let gap = d - r;
        let limit = PI / 16.;
        if x.dot(z).abs() > 1e-12
            || d <= CLEAR
            || (gap.abs() <= TANGENCY && op != BooleanOp::Intersection)
            || (op == BooleanOp::Difference && gap > r * (1. - (limit / 2.).cos()))
        {
            continue;
        }
        if op == BooleanOp::Intersection
            && gap > CLEAR
            && faces.iter().any(|&other| {
                plane(other).is_some_and(|p| {
                    let n = *p.normal_dir.as_ref();
                    n.dot(z).abs() <= 1e-12 && (p.origin - c.center).dot(n) < d
                })
            })
        {
            continue;
        }
        let y = z.cross(x);
        let (low, high) = crate::roof::block_bounds(stock, c.center, [x, y, z])?;
        let d_tol = 2. * projected_roundoff(plane(id)?.origin, c.center, x);
        if low[0] >= -r - CLEAR
            || low[1] >= -r - CLEAR
            || high[1] <= r + CLEAR
            || (high[0] - d).abs() > EPS + d_tol
        {
            continue;
        }
        let section = Section {
            center: c.center,
            x,
            y,
            z,
            radius: r,
            low,
            high,
        };
        let (line, mut arcs) = section.tool(tool)?;
        // The intersection contour is assembled by shared vertex IDs.
        // Use a signed distance bound for classification independently
        // of the space needed between surviving stations.
        let scale = (c.center - Point3::origin()).norm() + r + d;
        let margin = EPS + 64. * f64::EPSILON * scale;
        let side = |n: Vec3| {
            faces
                .iter()
                .copied()
                .find(|&i| plane(i).is_some_and(|p| (*p.normal_dir.as_ref() - n).norm() < 1e-12))
        };
        let walls = [side(-y)?, id, side(y)?, side(-x)?, side(-z)?, side(z)?];
        if op == BooleanOp::Intersection {
            if let Some(opening) = section.endpoint_contact(&arcs, d) {
                let mut result =
                    section.build(stock, tool, walls, line, &arcs, opening, segments, op)?;
                result.topology.arc_endpoint_contact = true;
                return Some(Ok(result));
            }
            // Exact contact has a separate topology. Inside the
            // unresolved band do not let the polygon classifier
            // choose between keeping and clipping the sketch.
            let a = d - r * arcs.first()?.start.cos();
            let b = d - r * arcs.last()?.end.cos();
            if a.min(b).abs() <= margin && a.max(b) > CLEAR {
                return uncertain();
            }
            if gap.abs() <= margin {
                continue;
            }
        }
        if arcs.last()?.end <= 0. {
            // A wall can cut the closing line without the arc passing
            // through angle zero. Select the turn containing the active
            // circular crossing. Retain the old domain for subtraction.
            if op != BooleanOp::Intersection {
                return None;
            }
            let a = d - r * arcs.first()?.start.cos();
            let b = d - r * arcs.last()?.end.cos();
            // Without the wall-facing extremum the maximum lies
            // at one of the endpoints, even for a major arc.
            if a.min(b) > margin {
                return section
                    .build(
                        stock,
                        tool,
                        walls,
                        line,
                        &arcs,
                        Opening::Enclosed,
                        segments,
                        op,
                    )
                    .map(Ok);
            }
            if a * b >= 0. {
                return None;
            }
            if a < 0. {
                for arc in &mut arcs {
                    arc.start += TAU;
                    arc.end += TAU;
                }
            }
        }
        // The entire supporting disk and its closing chord are
        // strictly inside all four lateral planes. Keep the two
        // contours separate even below the ordinary weld tolerance.
        if gap > 0. {
            return section
                .build(
                    stock,
                    tool,
                    walls,
                    line,
                    &arcs,
                    Opening::Enclosed,
                    segments,
                    op,
                )
                .map(Ok);
        }
        // Weld clearance applies to distinct intersection points. Even
        // a very shallow overlap can leave a wide gap between them.
        // Factor the difference of squares before rounding d/r near one.
        let half_width = ((r - d) * (r + d)).sqrt();
        if half_width <= CLEAR {
            return None;
        }
        let shallow = half_width.atan2(d);
        let narrow_mouth = 2. * shallow <= limit;
        let beta = if narrow_mouth {
            shallow
        } else {
            (d / r).acos()
        };
        if !narrow_mouth && r - d <= CLEAR {
            return None;
        }
        let start = arcs.first()?.start;
        let end = arcs.last()?.end;
        let clearance = |q: f64| d - r * q.cos();
        let (a, b) = (clearance(start), clearance(end));
        let chord_y = || r * (start.sin() + a / (a - b) * (end.sin() - start.sin()));
        if a.abs() <= CLEAR || b.abs() <= CLEAR {
            if op != BooleanOp::Intersection || a.max(b) <= CLEAR {
                return None;
            }
            if a.min(b) < 0. {
                // The exterior endpoint is discarded. Check the wall
                // between its replacement and the circular crossing.
                let width = if a < 0. {
                    half_width - chord_y()
                } else {
                    chord_y() + half_width
                };
                if width <= margin {
                    return uncertain();
                }
            }
        }
        // For internal arc junctions at a shallow cut, use the shorter
        // distance along the circle to either crossing. Radial clearance
        // can vanish to first order near tangency.
        for pair in arcs.windows(2) {
            let q = pair[0].end;
            let margin = if narrow_mouth {
                let angle = q.abs().min(TAU - q.abs());
                (angle - beta).abs() * r
            } else {
                clearance(q).abs()
            };
            if margin <= CLEAR {
                return None;
            }
        }
        let owner = |q| arcs.iter().position(|arc| arc.start < q && q < arc.end);
        // Opposite signs bracket the planar intersection strictly.
        // Interpolating along the chord excludes the unused continuation
        // of the cylinder from both the perimeter and its constraints.
        let chord = || Crossing::Chord(section.point(d, chord_y()));
        let (lower, upper) = match (a > 0., b > 0.) {
            (true, true) => {
                let lo = owner(-beta)?;
                let hi = owner(beta)?;
                // The difference contour also has to mesh the outside
                // corners of the stock. The intersection consists only
                // of the clipped circular segment, which stays convex.
                if op == BooleanOp::Difference
                    && !narrow_mouth
                    && (arcs[hi].end - beta).min(-beta - arcs[lo].start) > limit
                {
                    return None;
                }
                (Crossing::Arc(lo), Crossing::Arc(hi))
            }
            (false, true) if op == BooleanOp::Intersection || (start + beta).abs() <= limit => {
                (chord(), Crossing::Arc(owner(beta)?))
            }
            (true, false) if op == BooleanOp::Intersection || (end - beta).abs() <= limit => {
                (Crossing::Arc(owner(-beta)?), chord())
            }
            _ => return None,
        };
        return section
            .build(
                stock,
                tool,
                walls,
                line,
                &arcs,
                Opening::Notch { lower, upper, beta },
                segments,
                op,
            )
            .map(Ok);
    }
    None
}

impl Section {
    #[allow(clippy::too_many_arguments)]
    fn build(
        &self,
        stock: &BRepSolid,
        tool: &BRepSolid,
        walls: [usize; 6],
        line: usize,
        arcs: &[Arc],
        opening: Opening,
        segments: u32,
        op: BooleanOp,
    ) -> Option<BRepSolid> {
        let [bottom, right, top, left, base, lid] = walls;
        let [u, v, _] = self.low;
        let [w, d, _] = self.high;
        let mut geometry = GeometryStore::new();
        geometry.surfaces = stock.geometry.surfaces.clone();

        // Each run owns its first point and borrows the next run's start.
        let arc = |i: usize, from: f64, to: f64| {
            let delta = (from - to).abs();
            // Short rails on an opening can share a single chord with
            // the stock. A standalone segment needs interior samples
            // to separate the rim from its own closing line.
            let steps = if delta <= PI / 16.
                && (op == BooleanOp::Difference || delta * self.radius < 4. * CLEAR)
            {
                1
            } else {
                // Summed rail angles can put an exact integer count a
                // few ulps above the boundary after a radius edit. Do
                // not introduce a new vertex for that roundoff alone.
                let count = segments.clamp(64, 256) as f64 * delta / TAU;
                let nearest = count.round();
                let stable = if (count - nearest).abs() <= 64. * f64::EPSILON * count {
                    nearest
                } else {
                    count.ceil()
                };
                (stable as usize).max(4)
            };
            let points = (0..steps)
                .map(|j| self.circle(from - (from - to) * j as f64 / steps as f64))
                .collect::<Vec<_>>();
            (i, points)
        };
        let mut ids = HashMap::new();
        let mut surface = |i: usize| {
            *ids.entry(i)
                .or_insert_with(|| geometry.add_surface(tool.geometry.surfaces[i].clone()))
        };
        if op == BooleanOp::Intersection {
            // Walk the retained tool boundary CCW. One stock segment
            // bridges the discarded interval, even if both crossings
            // belong to the same original arc. The chord runs from
            // the final retained point to the contour's first station.
            let mut contour = Vec::new();
            let mut last = self.circle(arcs.last()?.end);
            match opening {
                Opening::Enclosed => {
                    for a in arcs {
                        contour.push(arc(surface(a.surface), a.start, a.end));
                    }
                }
                Opening::Notch { lower, upper, beta } => {
                    let from = match lower {
                        Crossing::Arc(lo) => {
                            for a in &arcs[..=lo] {
                                contour.push(arc(surface(a.surface), a.start, a.end.min(-beta)));
                            }
                            self.circle(-beta)
                        }
                        Crossing::Chord(p) => p,
                    };
                    contour.push((right, vec![from]));
                    match upper {
                        Crossing::Arc(hi) => {
                            for a in &arcs[hi..] {
                                contour.push(arc(surface(a.surface), a.start.max(beta), a.end));
                            }
                        }
                        Crossing::Chord(p) => last = p,
                    }
                }
            }
            contour.push((surface(line), vec![last]));
            if contour.iter().map(|(_, run)| run.len()).sum::<usize>() < 3 {
                return None;
            }
            // The intersection keeps every support facing outwards.
            let mut result = self.assemble(
                geometry.surfaces.len(),
                geometry,
                [base, lid],
                contour,
                Vec::new(),
            )?;
            result.topology.arc_clip = result
                .topology
                .faces
                .iter()
                .find_map(|(id, f)| (f.surface_index == right).then_some(id));
            return Some(result);
        }

        // The stock perimeter is CCW. Traverse the cutter in reverse.
        let mut path = vec![
            (bottom, vec![self.point(u, v)]),
            (right, vec![self.point(w, v)]),
        ];
        let mut hole = Vec::new();
        if let Opening::Notch { lower, upper, beta } = opening {
            let from = match lower {
                Crossing::Arc(lo) => {
                    for (i, a) in arcs.iter().enumerate().take(lo + 1).rev() {
                        path.push(arc(
                            surface(a.surface),
                            if i == lo { -beta } else { a.end },
                            a.start,
                        ));
                    }
                    self.circle(arcs[0].start)
                }
                Crossing::Chord(p) => p,
            };
            path.push((surface(line), vec![from]));
            let to = match upper {
                Crossing::Arc(hi) => {
                    for (i, a) in arcs.iter().enumerate().skip(hi).rev() {
                        path.push(arc(
                            surface(a.surface),
                            a.end,
                            if i == hi { beta } else { a.start },
                        ));
                    }
                    self.circle(beta)
                }
                Crossing::Chord(p) => p,
            };
            path.push((right, vec![to]));
        } else {
            hole.push((surface(line), vec![self.circle(arcs[0].start)]));
            for a in arcs.iter().rev() {
                // A uniform rail may skip the wall-facing extremum.
                // Share that generator between the two retained strips,
                // unless a sketch endpoint already occupies its station.
                let id = surface(a.surface);
                if a.start * self.radius < -CLEAR && a.end * self.radius > CLEAR {
                    hole.push(arc(id, a.end, 0.));
                    hole.push(arc(id, 0., a.start));
                } else {
                    hole.push(arc(id, a.end, a.start));
                }
            }
        }
        path.extend([
            (top, vec![self.point(w, d)]),
            (left, vec![self.point(u, d)]),
        ]);
        self.assemble(
            stock.geometry.surfaces.len(),
            geometry,
            [base, lid],
            path,
            hole,
        )
    }

    // Pair each cap edge with the same station on the adjacent wall.
    // The stock path is counterclockwise and the inner wire clockwise.
    fn assemble(
        &self,
        forward_surfaces: usize,
        geometry: GeometryStore,
        [base, lid]: [usize; 2],
        path: Vec<(usize, Vec<Point3>)>,
        hole: Vec<(usize, Vec<Point3>)>,
    ) -> Option<BRepSolid> {
        let lift = self.z * (self.high[2] - self.low[2]);
        let mut t = Topology::new();
        let mut loops = Vec::new();
        let mut inner = None;
        for (index, contour) in [path, hole].into_iter().enumerate() {
            if contour.is_empty() {
                continue;
            }
            let mut rails = Vec::new();
            let mut rings = [Vec::new(), Vec::new()];
            for (_, points) in &contour {
                let mut strip = Vec::new();
                for &p in points {
                    let pair = [t.add_vertex(p), t.add_vertex(p + lift)];
                    for j in 0..2 {
                        rings[j].push(pair[j]);
                    }
                    strip.push(pair);
                }
                rails.push(strip);
            }
            rings[0].reverse();

            if index == 0 {
                let [bottom_ring, top_ring] = rings;
                loops.push((base, bottom_ring, None));
                loops.push((lid, top_ring, None));
            } else {
                inner = Some(rings);
            }
            for (j, (s, _)) in contour.iter().enumerate() {
                let mut rail = rails[j].clone();
                rail.push(rails[(j + 1) % contour.len()][0]);
                let ring = rail
                    .iter()
                    .map(|p| p[0])
                    .chain(rail.iter().rev().map(|p| p[1]))
                    .collect();
                let steps = geometry.surfaces[*s]
                    .as_any()
                    .is::<CylinderSurface>()
                    .then_some(rail.len() - 1);
                loops.push((*s, ring, steps));
            }
        }
        let mut edges = HashMap::<(VertexId, VertexId), _>::new();
        let mut faces = Vec::new();
        let mut wire = |t: &mut Topology, ring: &[VertexId]| {
            let mut path = Vec::new();
            for (&a, &b) in ring.iter().zip(ring.iter().cycle().skip(1)) {
                let he = t.add_half_edge(a);
                path.push(he);
                if let Some(peer) = edges.remove(&(b, a)) {
                    t.add_edge(peer, he);
                } else if edges.insert((a, b), he).is_some() {
                    return None;
                }
            }
            Some(t.add_loop(&path))
        };
        for (s, ring, steps) in loops {
            let l = wire(&mut t, &ring)?;
            let orientation = if s < forward_surfaces {
                Orientation::Forward
            } else {
                Orientation::Reversed
            };
            let f = t.add_face(l, s, orientation);
            t.faces[f].sketch_arc_steps = steps;
            faces.push(f);
        }
        if let Some(rings) = inner {
            for (i, ring) in rings.iter().enumerate() {
                let l = wire(&mut t, ring)?;
                t.add_inner_loop(faces[i], l);
            }
        }
        if !edges.is_empty() {
            return None;
        }
        let shell = t.add_shell(faces, ShellType::Outer);
        let solid_id = t.add_solid(shell);
        t.split_arc_opening = true;
        Some(BRepSolid {
            topology: t,
            geometry,
            solid_id,
        })
    }
}

pub(super) fn paired_mesh(mesh: &solidgrad_tessellate::TriangleMesh) -> bool {
    let mut edges = std::collections::HashSet::with_capacity(mesh.indices.len());
    for tri in mesh.indices.chunks_exact(3) {
        for j in 0..3 {
            let (a, b) = (tri[j], tri[(j + 1) % 3]);
            if a == b || !edges.insert((a, b)) {
                return false;
            }
        }
    }
    !edges.is_empty() && edges.iter().all(|&(a, b)| edges.contains(&(b, a)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use solidgrad_math::Transform;
    use solidgrad_primitives::make_cube;

    fn translate_solid(solid: &mut BRepSolid, dx: f64, dy: f64, dz: f64) {
        let tr = Transform::translation(dx, dy, dz);
        for v in solid.topology.vertices.values_mut() {
            v.point = tr.apply_point(&v.point);
        }
        for surf in &mut solid.geometry.surfaces {
            *surf = surf.transform(&tr);
        }
    }

    #[test]
    fn componentwise_roundoff_bounds_ignore_untranslated_axes() {
        let a = Point3::new(1e8, 0.0, 0.0);
        let b = Point3::new(1e8 + 1.0, 0.0, 0.0);
        // X translation adds zero slack to a Z-normal cap or Y-normal wall.
        assert_eq!(projected_roundoff(a, b, Vec3::z()), 0.0);
        assert_eq!(projected_roundoff(a, b, Vec3::y()), 0.0);
        assert!(projected_roundoff(a, b, Vec3::x()) > 1e-8);
        assert!(projected_roundoff(a, b, Vec3::x()) < 1e-7);

        // An error along untranslated Y survives coord_excess unattenuated.
        let err = Vec3::new(1e-8, 5e-9, 0.0);
        let ex = coord_excess(err, a, b, Vec3::zeros());
        assert_eq!(ex.x, 0.0);
        assert!((ex.y - 5e-9).abs() < 1e-18);
        assert!(ex.norm() > EPS);

        // Warping a distant cube vertex by 1e-5 mm along an untranslated axis
        // still causes block_bounds to decline.
        let mut cube = make_cube(20.0, 15.0, 10.0);
        translate_solid(&mut cube, 1e8, 0.0, 0.0);
        let origin = Point3::new(1e8 + 10.0, 7.5, 0.0);
        assert!(crate::roof::block_bounds(&cube, origin, [Vec3::x(), Vec3::y(), Vec3::z()]).is_some());
        if let Some((_, v)) = cube.topology.vertices.iter_mut().next() {
            v.point.y += 1e-5;
        }
        assert!(crate::roof::block_bounds(&cube, origin, [Vec3::x(), Vec3::y(), Vec3::z()]).is_none());
    }
}
