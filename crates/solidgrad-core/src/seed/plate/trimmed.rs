//! Continuous section integrals for line-and-arc prisms and through operations.
//! The section boundary consists of straight segments and circular arcs.
//! Use the divergence theorem for values and normal boundary flux for
//! first variations. No triangulation or moving endpoint solve enters
//! these integrals.
pub(crate) mod inertia;
use super::{BRepSolid, CylinderSurface, Plane, SurfDeriv, Vec3, D};
use crate::{NodeOp, Program, SegmentSpec};
use solidgrad::solidgrad_booleans::history::{SlotHistory, Space};
use solidgrad::Solid;
use solidgrad_math::Point3;
use solidgrad_topo::Orientation;

const DIST: f64 = 1e-8;
const ANG: f64 = 1e-10;

#[inline]
fn projected_roundoff(a: Point3, b: Point3, dir: Vec3) -> f64 {
    4. * f64::EPSILON
        * (dir.x.abs() * a.x.abs().max(b.x.abs())
            + dir.y.abs() * a.y.abs().max(b.y.abs())
            + dir.z.abs() * a.z.abs().max(b.z.abs()))
}

#[inline]
fn coord_excess(err: Vec3, a: Point3, b: Point3) -> Vec3 {
    Vec3::new(
        (err.x.abs() - 4. * f64::EPSILON * a.x.abs().max(b.x.abs())).max(0.),
        (err.y.abs() - 4. * f64::EPSILON * a.y.abs().max(b.y.abs())).max(0.),
        (err.z.abs() - 4. * f64::EPSILON * a.z.abs().max(b.z.abs())).max(0.),
    )
}

#[derive(Clone, Copy, PartialEq)]
pub(crate) enum Trim {
    Cut,
    Retained,
    Prism,
}

/// Each frame was checked once on this immutable capture. Reversing
/// a trimmed face leaves the support velocity unchanged.
pub(in crate::seed) fn transfer(
    history: &SlotHistory,
    output: &BRepSolid,
    stock: (&BRepSolid, Option<&[SurfDeriv]>),
    tool: (&BRepSolid, Option<&[SurfDeriv]>),
) -> Result<Vec<SurfDeriv>, crate::CoreError> {
    let mut out = vec![SurfDeriv::default(); output.geometry.surfaces.len()];
    if let (Some(pair), Some(ds)) = (history.joined_arcs(), tool.1) {
        let [a, b] = pair.map(|key| tool.0.topology.faces[key.key()].surface_index);
        if !ds[a].approx_eq(&ds[b], 1e-10) {
            return Err(crate::CoreError::Diff("joined sketch arcs have different motion".into()));
        }
    }
    for face in history.faces() {
        let (parent, derivatives) = match face.source.space() {
            Space::Stock => stock,
            Space::Tool => tool,
            _ => return Err(crate::CoreError::Diff("invalid slot source".into())),
        };
        let src = parent.topology.faces[face.source.key()].surface_index;
        let dst = output.topology.faces[face.output.key()].surface_index;
        let mut d = derivatives.map_or_else(SurfDeriv::default, |ds| ds[src].clone());
        let surface = output.geometry.surfaces[dst].as_any();
        if let Some(c) = surface.downcast_ref::<CylinderSurface>() {
            d.tool_spin = d.omega.dot(*c.axis.as_ref());
        }
        out[dst] = d;
    }
    #[cfg(feature = "architecture-trace")]
    crate::trace::SLOT_TRANSFERS.fetch_add(history.faces().len(), std::sync::atomic::Ordering::Relaxed);
    Ok(out)
}

fn base(nodes: &[NodeOp], mut i: usize) -> usize {
    loop {
        match nodes[i] {
            NodeOp::Translate { target, .. }
            | NodeOp::Rotate { target, .. }
            | NodeOp::RotateAxis { target, .. } => i = target,
            _ => return i,
        }
    }
}

fn lines(segments: &[SegmentSpec]) -> usize {
    segments.iter().filter(|s| matches!(s, SegmentSpec::Line { .. })).count()
}

/// Request ownership for a possible tangent slot. The builder and
/// section checks still decide whether the actual cut is admissible.
pub(crate) fn slot_candidate(program: &Program) -> Option<usize> {
    let nodes = &program.spec().nodes;
    let cut = base(nodes, program.spec().output);
    let NodeOp::Difference { a, b } = nodes[cut] else {
        return None;
    };
    let NodeOp::Extrude { profile, holes, .. } = &nodes[base(nodes, b)] else {
        return None;
    };
    let n = lines(&profile.segments);
    (matches!(nodes[base(nodes, a)], NodeOp::Cube { .. })
        && holes.is_empty() && n >= 2 && n < profile.segments.len()).then_some(cut)
}

/// Recognize an intact extrusion or a through operation. Check the uncut operands
/// while available, also for inference captures which drop those solids.
pub(crate) fn classify(program: &Program, solids: &[Solid], result: &BRepSolid) -> Option<Trim> {
    let spec = program.spec();
    let source = |i| &spec.nodes[base(&spec.nodes, i)];
    let (a, b, trim) = match *source(spec.output) {
        NodeOp::Extrude {
            ref profile,
            ref holes,
            ..
        } if holes.is_empty() => {
            let n = lines(&profile.segments);
            // Oblique arcs are represented by panels, not cylindrical rails.
            return (n >= 2
                && n < profile.segments.len()
                && result.topology.faces.len() == profile.segments.len() + 2
                && result
                    .topology
                    .faces
                    .values()
                    .filter(|f| f.sketch_arc_steps.is_some())
                    .count()
                    == profile.segments.len() - n)
                .then_some(Trim::Prism);
        }
        NodeOp::Difference { a, b } => (a, b, Trim::Cut),
        // Only the shared-rail builder certifies the retained contour,
        // including a wall crossing and an isolated endpoint contact.
        NodeOp::Intersection { a, b } if result.topology.split_arc_opening => {
            if matches!(source(b), NodeOp::Cube { .. }) {
                (b, a, Trim::Retained)
            } else {
                (a, b, Trim::Retained)
            }
        }
        _ => return None,
    };
    let NodeOp::Extrude { profile, holes, .. } = source(b) else {
        return None;
    };
    if !matches!(source(a), NodeOp::Cube { .. }) || !holes.is_empty() {
        return None;
    }
    match lines(&profile.segments) {
        0 => return None,
        1 => {}
        // With multiple straight walls the shared-rail builder
        // checks the entire convex profile against stock and both
        // caps, including the two transverse roots of a side notch.
        // General sewing alone does not certify the section.
        n => {
            return (trim == Trim::Cut
                && n < profile.segments.len()
                && result.topology.split_arc_opening)
                .then_some(trim)
        }
    }
    let stock = solids[a].as_brep()?;
    let tool = solids[b].as_brep()?;
    let cylinder = tool
        .geometry
        .surfaces
        .iter()
        .find_map(|s| s.as_any().downcast_ref::<CylinderSurface>())?;
    let z = *cylinder.axis.as_ref();
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    for (_, v) in stock.topology.vertices.iter() {
        let h = (v.point - cylinder.center).dot(z);
        lo = lo.min(h);
        hi = hi.max(h);
    }
    let mut ends = [false; 2];
    for s in &tool.geometry.surfaces {
        if let Some(p) = s.as_any().downcast_ref::<Plane>() {
            let n = *p.normal_dir.as_ref();
            if n.cross(z).norm() < ANG {
                let h = (p.origin - cylinder.center).dot(z);
                ends[0] |= h < lo - DIST;
                ends[1] |= h > hi + DIST;
            } else if n.dot(z).abs() > ANG {
                return None;
            }
        } else {
            let c = s.as_any().downcast_ref::<CylinderSurface>()?;
            if z.cross(*c.axis.as_ref()).norm() > ANG
                || (c.radius - cylinder.radius).abs() > DIST
                || (c.center - cylinder.center).cross(z).norm() > DIST
            {
                return None;
            }
        }
    }
    // The retained contour already certifies separation or isolated
    // endpoint contact. Even at tangent contact the area swept by
    // creating a new short wall is O(displacement^1.5), so it adds
    // no first-order flux. Vertex motion remains undefined there.
    for s in &stock.geometry.surfaces {
        let p = s.as_any().downcast_ref::<Plane>()?;
        let n = *p.normal_dir.as_ref();
        if n.cross(z).norm() > ANG
            && (n.dot(z).abs() > ANG
                || (trim == Trim::Cut
                    && ((p.origin - cylinder.center).dot(n).abs() - cylinder.radius).abs() < DIST))
        {
            return None;
        }
    }
    (ends == [true, true]).then_some(trim)
}

pub(crate) fn closed(triangles: &[[u32; 3]]) -> bool {
    let mut directed = std::collections::HashSet::with_capacity(3 * triangles.len());
    for &[a, b, c] in triangles {
        for (x, y) in [(a, b), (b, c), (c, a)] {
            if x == y || !directed.insert((x, y)) {
                return false;
            }
        }
    }
    !directed.is_empty() && directed.iter().all(|&(x, y)| directed.contains(&(y, x)))
}

/// Integrals of a scalar normal speed and its product with position.
#[derive(Default)]
struct Flux<const SECOND: bool> {
    second: inertia::Second,
    area: f64,
    first: Vec3,
}

impl<const SECOND: bool> Flux<SECOND> {
    fn line(&mut self, a: Vec3, b: Vec3, u: f64, v: f64) {
        let length = (b - a).norm();
        if SECOND {
            self.second.line(a, b, length, u, v);
        }
        self.area += length * (u + v) * 0.5;
        self.first += (a * (2. * u + v) + b * (u + 2. * v)) * (length / 6.);
    }

    // At radial unit vector e the outward speed is sign * (k + w·e).
    // Integrate e and eeᵀ over the increasing angle interval.
    fn arc(&mut self, arc: &Arc, k: f64, w: Vec3) {
        let Arc {
            a,
            b,
            z,
            angle,
            r,
            center,
            sign,
        } = *arc;
        let e = z.cross(a - b);
        let ee_w =
            ((w - z * w.dot(z)) * angle + a * w.dot(z.cross(a)) - b * w.dot(z.cross(b))) * 0.5;
        let area = sign * r * (k * angle + w.dot(e));
        self.area += area;
        let relative = (e * k + ee_w) * (sign * r * r);
        self.first += center * area + relative;
        if SECOND {
            self.second.arc(arc, k, w, area, relative);
        }
    }
}

struct Arc {
    a: Vec3,
    b: Vec3,
    z: Vec3,
    angle: f64,
    r: f64,
    center: Vec3,
    sign: f64,
}

struct Frame {
    z: Vec3,
    origin: Point3,
    height: f64,
    rise: f64,
    velocity: Vec3,
    spin: Vec3,
}

impl Frame {
    fn project(&self, p: Point3) -> Vec3 {
        let q = p - self.origin;
        q - self.z * q.dot(self.z)
    }

    fn relative(&self, q: Vec3, anchor: Point3, d: &SurfDeriv) -> Vec3 {
        d.vel + d.omega.cross(self.origin - anchor + q) - self.velocity - self.spin.cross(q)
    }

    fn finish(&self, base: Flux<false>, rate: Flux<false>) -> Option<[D; 4]> {
        // In 2D, div(x) = 2 and div(x_i x) = 3 x_i.
        let area = base.area * 0.5;
        let first = base.first / 3.;
        let v = self.height * area;
        let dv = self.rise * area + self.height * rate.area;
        let m = self.origin.coords() * v + first * self.height;
        let dm = self.velocity * v
            + self.origin.coords() * dv
            + first * self.rise
            + (rate.first + self.spin.cross(first)) * self.height;
        Some([
            D::new(v, dv),
            D::new(m.x, dm.x),
            D::new(m.y, dm.y),
            D::new(m.z, dm.z),
        ])
    }
}

fn frame(b: &BRepSolid, rates: &[SurfDeriv]) -> Option<Frame> {
    let t = &b.topology;
    let i = t.solid_faces(b.solid_id).find_map(|id| {
        let i = t.faces[id].surface_index;
        b.geometry.surfaces[i]
            .as_any()
            .is::<CylinderSurface>()
            .then_some(i)
    })?;
    let c = b.geometry.surfaces[i]
        .as_any()
        .downcast_ref::<CylinderSurface>()?;
    let z = *c.axis.as_ref();
    let spin = z.cross(rates[i].omega.cross(z));
    let mut caps = [None; 2];
    for id in t.solid_faces(b.solid_id) {
        let f = &t.faces[id];
        let j = f.surface_index;
        if let Some(p) = b.geometry.surfaces[j].as_any().downcast_ref::<Plane>() {
            let n = *p.normal_dir.as_ref();
            if n.cross(z).norm() > ANG {
                continue;
            }
            if f.orientation != Orientation::Forward
                || (rates[j].omega - spin).cross(z).norm() > ANG
            {
                return None;
            }
            let slot = usize::from(n.dot(z) > 0.);
            if caps[slot].replace(j).is_some_and(|k| k != j) {
                return None;
            }
        }
    }
    let cap = |j: usize| {
        let p = b.geometry.surfaces[j].as_any().downcast_ref::<Plane>()?;
        let d = &rates[j];
        Some((
            (p.origin - c.center).dot(z),
            (d.vel + d.omega.cross(c.center - p.origin)).dot(z),
        ))
    };
    let (lo, u) = cap(caps[0]?)?;
    let (hi, v) = cap(caps[1]?)?;
    (hi - lo > DIST).then_some(Frame {
        z,
        origin: c.center + z * ((hi + lo) * 0.5),
        height: hi - lo,
        rise: v - u,
        velocity: z * ((v + u) * 0.5),
        spin,
    })
}

/// Recover the two oriented rails between axial generators. Require a
/// single trip between the caps in each direction and coincident ends.
fn rails(frame: &Frame, mut points: Vec<Point3>) -> Option<[Vec<Vec3>; 2]> {
    let top = |p: Point3| (p - frame.origin).dot(frame.z) > 0.;
    let n = points.len();
    if n < 4
        || points.iter().any(|&p| {
            ((p - frame.origin).dot(frame.z).abs() - frame.height * 0.5).abs()
                > DIST + 2. * projected_roundoff(p, frame.origin, frame.z)
        })
    {
        return None;
    }
    let start = (0..n).find(|&i| !top(points[i]) && top(points[(i + n - 1) % n]))?;
    points.rotate_left(start);
    let mid = points.iter().position(|&p| top(p))?;
    if mid < 2 || mid > n - 2 || points[mid..].iter().any(|&p| !top(p)) {
        return None;
    }
    let project = |p: &Point3| frame.project(*p);
    let lo: Vec<_> = points[..mid].iter().map(project).collect();
    let hi: Vec<_> = points[mid..].iter().rev().map(project).collect();
    if coord_excess(lo[0] - hi[0], points[0], points[n - 1]).norm() > DIST
        || coord_excess(
            lo.last().copied()? - hi.last().copied()?,
            points[mid - 1],
            points[mid],
        )
        .norm()
            > DIST
    {
        return None;
    }
    Some([lo, hi])
}

fn sweep(frame: &Frame, points: &[Vec3], center: Vec3, z: Vec3, r: f64) -> Option<f64> {
    if points.iter().any(|&x| {
        let radial = x - center;
        let len = radial.norm();
        let dir = if len > 0. { radial / len } else { Vec3::zeros() };
        let tol = DIST + 2. * projected_roundoff(frame.origin + x, frame.origin + center, dir);
        (len - r).abs() > tol
    }) {
        return None;
    }
    let mut angle: f64 = 0.;
    for pair in points.windows(2) {
        let (a, b) = (pair[0] - center, pair[1] - center);
        let delta = z.dot(a.cross(b)).atan2(a.dot(b));
        if delta.abs() >= std::f64::consts::PI - ANG || delta * angle < -ANG {
            return None;
        }
        angle += delta;
    }
    (angle.abs() > ANG && angle.abs() < std::f64::consts::TAU - ANG).then_some(angle)
}

pub(super) fn integrate(b: &BRepSolid, rates: Option<&[SurfDeriv]>, trim: Trim) -> Option<[D; 4]> {
    let (frame, base, rate) = section::<false>(b, rates, trim, None)?;
    frame.finish(base, rate)
}

fn section<const SECOND: bool>(
    b: &BRepSolid,
    rates: Option<&[SurfDeriv]>,
    trim: Trim,
    mut record: Option<&mut Vec<inertia::Wall>>,
) -> Option<(Frame, Flux<SECOND>, Flux<SECOND>)> {
    let zeros;
    let rates = if let Some(r) = rates {
        r
    } else {
        zeros = vec![SurfDeriv::default(); b.geometry.surfaces.len()];
        &zeros
    };
    let frame = frame(b, rates)?;
    let z = frame.z;
    let mut base = Flux::default();
    let mut rate = Flux::default();
    let mut edges = Vec::new();
    let t = &b.topology;
    let retained = trim != Trim::Cut;
    // Standalone prisms have no Boolean clearance certificate. Verify
    // convexity from the oriented wall normals and total turning below.
    let mut normals = Vec::new();
    let mut turning = 0.;
    // Retained rails share actual topology vertices. Distinct stations
    // can be closer than the tolerance for testing surface membership.
    let joins = |a: Vec3, b: Vec3| {
        if retained {
            a == b
        } else {
            (a - b).norm() < DIST
        }
    };
    let mut has_line = false;
    for id in t.solid_faces(b.solid_id) {
        let f = &t.faces[id];
        let i = f.surface_index;
        let surface = b.geometry.surfaces[i].as_any();
        let d = &rates[i];
        let plane = surface.downcast_ref::<Plane>();
        if plane.is_some_and(|p| p.normal_dir.as_ref().cross(z).norm() < ANG) {
            continue;
        }
        if !f.inner_loops.is_empty() {
            return None;
        }
        let points = t
            .loop_vertices(f.outer_loop)
            .into_iter()
            .map(|v| t.vertices[v].point)
            .collect();
        let [lo, hi] = rails(&frame, points)?;
        let (mut a, mut end) = (lo[0], *lo.last()?);
        if joins(a, end) {
            return None;
        }
        if let Some(p) = plane {
            let mut n = *p.normal_dir.as_ref();
            if retained {
                if f.orientation != Orientation::Forward {
                    return None;
                }
                has_line |= t.arc_clip != Some(id);
            } else if f.orientation == Orientation::Reversed {
                n = -n;
                has_line = true;
            }
            if z.dot(n).abs() > ANG
                || (d.omega - frame.spin).cross(n).dot(z).abs() > ANG
                || lo.iter().chain(&hi).any(|&q| {
                    let pt = frame.origin + q;
                    (frame.origin - p.origin + q).dot(n).abs()
                        > DIST + 2. * projected_roundoff(pt, p.origin, n)
                })
            {
                return None;
            }
            if (end - a).dot(z.cross(n)) < 0. {
                std::mem::swap(&mut a, &mut end);
            }
            if trim == Trim::Prism {
                normals.push((n, n));
            }
            base.line(a, end, a.dot(n), end.dot(n));
            let speed = |q| frame.relative(q, p.origin, d).dot(n);
            rate.line(a, end, speed(a), speed(end));
            if let Some(walls) = &mut record {
                walls.push(inertia::Wall::Line(i, n, a, end));
            }
        } else {
            let c = surface.downcast_ref::<CylinderSurface>()?;
            if (f.orientation == Orientation::Forward) != retained
                || c.axis.as_ref().cross(z).norm() > ANG
                || (d.omega - frame.spin).cross(z).norm() > ANG
                || c.radius <= DIST
            {
                return None;
            }
            let center = frame.project(c.center);
            let angle = sweep(&frame, &lo, center, z, c.radius)?;
            let end_ang_tol = |pt: Vec3| {
                let rad = pt - center;
                let len = rad.norm();
                if len > 0. {
                    projected_roundoff(
                        frame.origin + pt,
                        frame.origin + center,
                        z.cross(rad / len),
                    ) / c.radius
                } else {
                    0.
                }
            };
            let sweep_tol =
                ANG + (2. * (end_ang_tol(a) + end_ang_tol(end))).min(1e-5);
            if (sweep(&frame, &hi, center, z, c.radius)? - angle).abs() > sweep_tol {
                return None;
            }
            // The primitive integrates increasing angles. Keep the
            // material boundary CCW on outer arcs and CW around voids.
            if (angle > 0.) != retained {
                std::mem::swap(&mut a, &mut end);
            }
            let (start, stop) = if retained { (a, end) } else { (end, a) };
            let arc = Arc {
                a: (start - center).normalize(),
                b: (stop - center).normalize(),
                sign: if retained { 1. } else { -1. },
                z,
                angle: angle.abs(),
                r: c.radius,
                center,
            };
            if trim == Trim::Prism {
                normals.push((arc.a, arc.b));
                turning += arc.angle;
            }
            base.arc(&arc, c.radius, center);
            rate.arc(&arc, d.cyl_r, frame.relative(center, c.center, d));
            if let Some(walls) = &mut record {
                walls.push(inertia::Wall::Circle(i, arc));
            }
        }
        edges.push((a, end));
    }
    // One predecessor and one successor at every junction. Reject open,
    // pinched and branching sections, including coincident endpoints.
    let count = |x: Vec3| edges.iter().filter(|(a, _)| joins(*a, x)).count();
    if !has_line
        || edges.iter().any(|&(a, b)| {
            count(a) != 1
                || count(b) != 1
                || edges.iter().filter(|(_, p)| joins(*p, a)).count() != 1
        })
    {
        return None;
    }
    if trim == Trim::Prism {
        // A simple convex wire turns by exactly one revolution. Arc
        // sweeps supply the smooth part. Match endpoints by incidence,
        // independently of the order in which faces were enumerated.
        for (i, &(_, end)) in edges.iter().enumerate() {
            let j = edges.iter().position(|&(start, _)| start == end)?;
            let (a, b) = (normals[i].1, normals[j].0);
            let angle = z.dot(a.cross(b)).atan2(a.dot(b));
            if angle < -ANG || angle >= std::f64::consts::PI - ANG {
                return None;
            }
            turning += angle;
        }
        if (turning - std::f64::consts::TAU).abs() > ANG {
            return None;
        }
    }
    Some((frame, base, rate))
}
