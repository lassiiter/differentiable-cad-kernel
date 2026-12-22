//! Union, difference and intersection of solids.
//!
//! Every curve that could bound the result is cut wherever anything changes
//! along it. On each piece, both solids are described by the wedges of material
//! around the curve. Combining the wedges says what the result looks like
//! there, whether faces cross, lie flush or continue smoothly.

use crate::curve::{meet, Curve};
use crate::error::{Error, Result};
use crate::intersect::{crossings, intersect_where, Bound, Path};
use crate::primitive::CURVE_TOL;
use crate::solid::{Coedge, Edge, Face, Kink, Place, Solid, Tolerance, Vertex};
use crate::surface::{Kind, Surface};
use crate::vec3::{add, along, cross, dist, dot, norm, scale, solve3, unit, Bounds, P};
use std::cmp::Ordering;
use std::collections::{BTreeMap, HashMap};
use std::f64::consts::TAU;
use std::sync::Arc;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Op {
    Union,
    Difference,
    Intersection,
}

impl Op {
    fn apply(self, a: bool, b: bool) -> bool {
        match self {
            Op::Union => a || b,
            Op::Difference => a && !b,
            Op::Intersection => a && b,
        }
    }
}

/// A side of a surface, by index and whether its normal points out.
type Side = (usize, bool);

/// A face leaving the curve, seen in the plane across it.
#[derive(Clone, Copy)]
struct Ray {
    angle: f64,
    surface: usize,
    /// Direction into the face, and the outward normal.
    dir: P,
    normal: P,
    /// Whether material lies on the side of increasing angle.
    material_after: bool,
    /// Curvature towards increasing angle, to order tangent faces.
    bend: f64,
}

/// Rays closer than this point the same way. Rays that differ by more, but
/// less than `UNCLEAR_ANGLE`, are refused.
const SAME_ANGLE: f64 = 1e-7;
const UNCLEAR_ANGLE: f64 = 1e-5;

impl Ray {
    /// Position around the curve. Tangent faces are ordered by how they bend.
    fn order(&self, o: &Ray) -> Ordering {
        if (self.angle - o.angle).abs() > SAME_ANGLE {
            self.angle.total_cmp(&o.angle)
        } else if self.surface == o.surface {
            Ordering::Equal
        } else {
            self.bend.total_cmp(&o.bend)
        }
    }
}

/// One solid around a point of a curve.
struct Wedges {
    rays: Vec<Ray>,
    /// The state when there are no rays.
    full: bool,
}

/// A curve to examine, with the vertices found on it.
struct Carrier {
    on: [usize; 2],
    curve: Arc<Curve>,
    range: (f64, f64),
    /// Which faces it was made from, for a section curve.
    section: Option<[usize; 2]>,
    marks: Vec<(f64, usize)>,
}

/// An edge of the result and the two faces that use it.
#[derive(Clone)]
struct Piece {
    edge: Edge,
    uses: [(Side, bool); 2],
}

pub fn boolean(a: &Solid, b: &Solid, op: Op) -> Result<Solid> {
    let size = a.bounds.union(&b.bounds).diagonal();
    let tol = Tolerance::for_size(size);
    let (input, kinks) = share_surfaces(a, b, tol)?;
    let mut out = Solid {
        surfaces: input[0].surfaces.clone(),
        vertices: vec![],
        edges: vec![],
        faces: vec![],
        bounds: match op {
            Op::Union => a.bounds.union(&b.bounds),
            Op::Difference => a.bounds,
            Op::Intersection => a.bounds.overlap(&b.bounds, 0.0).unwrap_or(a.bounds),
        },
        kinks,
    };
    let mut points = Vec::new();
    for s in &input {
        for v in &s.vertices {
            add_point(&mut points, v.p, tol)?;
        }
    }
    let (mut carriers, junctions) = section(&input, op, size, tol)?;
    for p in junctions {
        add_point(&mut points, p, tol)?;
    }
    pierce(&input, &mut points, size, tol)?;
    for s in &input {
        carriers.extend(s.edges.iter().map(|e| Carrier {
            on: e.on,
            curve: e.curve.clone(),
            range: e.range,
            section: None,
            marks: vec![],
        }));
    }
    let mut pieces: Vec<Piece> = Vec::new();
    for c in &mut carriers {
        mark(&input, c, &points, tol)?;
        for s in stretches(c) {
            examine(&input, op, c, s, &mut out, &mut pieces, tol)?;
        }
    }
    let pieces = join_smooth(&out, pieces, &points, tol)?;
    assemble(&input, op, &mut out, pieces, &points, tol)?;
    compact(&mut out);
    out.check()?;
    Ok(out)
}

/// Put both solids on one surface table, and give surfaces that coincide where
/// the solids meet a single entry.
fn share_surfaces(a: &Solid, b: &Solid, tol: Tolerance) -> Result<([Solid; 2], Vec<Kink>)> {
    let (mut a, mut b) = (a.clone(), b.clone());
    let n = a.surfaces.len();
    let mut kinks = a.kinks.clone();
    kinks.extend(b.kinks.iter().cloned());
    a.surfaces.append(&mut b.surfaces);
    b.surfaces = a.surfaces.clone();
    for e in &mut b.edges {
        e.on = e.on.map(|s| s + n);
        e.between = e.between.map(|s| s + n);
    }
    b.vertices
        .iter_mut()
        .for_each(|v| v.on.iter_mut().for_each(|s| *s += n));
    b.faces.iter_mut().for_each(|f| f.surface += n);
    for theirs in n..a.surfaces.len() {
        for ours in 0..n {
            let meet = b.faces.iter().filter(|f| f.surface == theirs).any(|g| {
                let near = |f: &&Face| f.bounds.overlap(&g.bounds, 0.5 * tol.clear).is_some();
                a.faces
                    .iter()
                    .filter(|f| f.surface == ours)
                    .any(|f| near(&f))
            });
            if !meet {
                continue;
            }
            let Some(same_way) = coincide(&b, ours, theirs, tol)? else {
                continue;
            };
            kinks.extend(parting(&b, ours, theirs, same_way, true)?);
            let flip = if same_way { 1.0 } else { -1.0 };
            for f in b.faces.iter_mut().filter(|f| f.surface == theirs) {
                f.surface = ours;
                f.sense *= flip;
            }
            let swap = |s: usize| if s == theirs { ours } else { s };
            for e in &mut b.edges {
                e.between = e.between.map(swap);
                if !e.on.contains(&theirs) {
                    continue;
                }
                e.on = e.on.map(swap);
                let mut c = (*e.curve).clone();
                c.sign *= flip;
                e.curve = Arc::new(c);
            }
            for v in &mut b.vertices {
                v.on.iter_mut()
                    .filter(|s| **s == theirs)
                    .for_each(|s| *s = ours);
            }
            break;
        }
    }
    Ok(([a, b], kinks))
}

/// Points of a surface around the edges that use it, and off to their sides.
fn probes(s: &Solid, surface: usize) -> Result<Vec<P>> {
    let shape = &s.surfaces[surface].shape;
    let mut out = Vec::new();
    for e in s.edges.iter().filter(|e| e.between.contains(&surface)) {
        let reach = 0.05 * s.bounds.diagonal();
        for k in [0.0, 0.31, 0.67] {
            let x = s.sample(e, e.range.0 + k * (e.range.1 - e.range.0))?;
            let n = shape.project(&x.p).normal;
            for step in [0.0, reach, -reach] {
                let y = along(&x.p, step, &cross(&n, &x.tangent));
                let q = shape.project(&y);
                out.push(along(&y, -q.distance, &q.normal));
            }
        }
    }
    if out.is_empty() {
        for u in [0.0, 1.0, 2.5, 4.0] {
            out.extend([-1.0, 0.0, 1.0].map(|v| shape.point(u, v)));
        }
    }
    Ok(out)
}

/// Whether two surfaces are the same, and if so whether their normals agree.
fn coincide(s: &Solid, ours: usize, theirs: usize, tol: Tolerance) -> Result<Option<bool>> {
    let mut way = None;
    for p in probes(s, theirs)? {
        let q = s.surfaces[ours].shape.project(&p);
        let c = dot(&q.normal, &s.surfaces[theirs].shape.project(&p).normal);
        if q.distance.abs() > tol.on || c.abs() < 1.0 - 1e-12 {
            return Ok(None);
        }
        way = Some(c > 0.0);
    }
    Ok(way)
}

/// Parameters that move two coincident surfaces apart.
fn parting(s: &Solid, a: usize, b: usize, same_way: bool, volume: bool) -> Result<Vec<Kink>> {
    let mut apart = vec![false; s.parameters()];
    for p in probes(s, b)? {
        let (ra, rb) = (s.normal_rate(a, &p).1, s.normal_rate(b, &p).1);
        for (k, (x, y)) in ra.iter().zip(&rb).enumerate() {
            let y = if same_way { *y } else { -y };
            apart[k] |= (x - y).abs() > 1e-9 * (1.0 + x.abs());
        }
    }
    Ok(apart
        .iter()
        .enumerate()
        .filter(|(_, x)| **x)
        .map(|(parameter, _)| Kink {
            parameter,
            volume,
            between: [a, b].map(|i| s.surfaces[i].name.clone()),
        })
        .collect())
}

/// Add a vertex unless it is already there.
fn add_point(points: &mut Vec<P>, p: P, tol: Tolerance) -> Result<()> {
    for q in points.iter() {
        let d = dist(q, &p);
        if d <= tol.on {
            return Ok(());
        }
        if d <= tol.clear {
            let what = "two vertices almost meet";
            return Err(Error::Touching { what, at: p });
        }
    }
    points.push(p);
    Ok(())
}

/// Find where edges of one solid cross faces of the other.
fn pierce(input: &[Solid; 2], points: &mut Vec<P>, size: f64, tol: Tolerance) -> Result<()> {
    let known = points.clone();
    for side in 0..2 {
        let (this, other) = (&input[side], &input[1 - side]);
        for e in &this.edges {
            let (c, sa, sb) = this.bound(e);
            let path = Bound {
                curve: &c,
                a: sa,
                b: sb,
            };
            let ends = [this.sample(e, e.range.0)?.p, this.sample(e, e.range.1)?.p];
            for (i, f) in other.faces.iter().enumerate() {
                let s = &other.surfaces[f.surface].shape;
                if e.on.contains(&f.surface) || lies_in(&path, e.range, s, tol)? {
                    continue;
                }
                let range = clear_start(&path, e, s, tol)?;
                for range in between_contacts(&path, range, s, &known, size, tol)? {
                    for hit in crossings(&path, range, s, &f.bounds, size)? {
                        let at = hit.at.p;
                        // An edge may end on a face. That vertex is known already.
                        let ending = ends.iter().any(|p| dist(p, &at) < 1e-5 * size);
                        let skip = !hit.clean && e.ends.is_some() && ending;
                        if skip || other.place_on_face(i, &at, tol)? == Place::Outside {
                            continue;
                        }
                        if !hit.clean {
                            let what = "an edge grazes a face";
                            return Err(Error::Touching { what, at });
                        }
                        add_point(points, meet([sa, sb, s], at)?, tol)?;
                    }
                }
            }
        }
    }
    Ok(())
}

/// Cut out the surroundings of known vertices where a path touches a surface
/// without crossing it. Nothing else can meet the surface there, because the
/// gap grows with the square of the distance.
fn between_contacts(
    path: &Bound,
    range: (f64, f64),
    s: &Surface,
    known: &[P],
    size: f64,
    tol: Tolerance,
) -> Result<Vec<(f64, f64)>> {
    let mut cuts = Vec::new();
    for p in known {
        if s.project(p).distance.abs() > tol.on {
            continue;
        }
        let Some((t, d)) = path.curve.nearest(path.a, path.b, p, tol.clear)? else {
            continue;
        };
        let x = path.curve.eval(path.a, path.b, t)?;
        let slope = |x: &crate::curve::Sample| dot(&x.tangent, &s.project(&x.p).normal);
        if d > tol.on || slope(&x).abs() > 1e-7 {
            continue;
        }
        let h = 1e-4 * size;
        // Rate of the slope along the path. One side may be off the curve's end.
        let mut growth: f64 = 0.0;
        for step in [h, -h] {
            let u = t + step;
            if path.curve.closed || (0.0..=path.curve.length()).contains(&u) {
                let y = path.curve.eval(path.a, path.b, u)?;
                growth = growth.max(slope(&y).abs() / dist(&y.p, &x.p));
            }
        }
        let bend = (path.turn(p, h) + s.normal_change(p, h)) / h;
        if growth < 1e-3 * bend || growth == 0.0 {
            return Err(Error::Tangent { at: *p });
        }
        let reach = 0.2 * growth / (bend * bend);
        for lap in [-1.0, 0.0, 1.0] {
            let t = t + lap * path.curve.length();
            if lap == 0.0 || path.curve.closed {
                cuts.push((t - reach, t + reach));
            }
        }
    }
    cuts.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut out = Vec::new();
    let mut from = range.0;
    for (a, b) in cuts {
        if a > from && a < range.1 {
            out.push((from, a));
        }
        from = from.max(b);
    }
    if from < range.1 {
        out.push((from, range.1));
    }
    Ok(out)
}

/// Whether a whole path lies in a surface.
fn lies_in(path: &Bound, range: (f64, f64), s: &Surface, tol: Tolerance) -> Result<bool> {
    for k in [0.0, 0.13, 0.29, 0.41, 0.58, 0.77, 0.92, 1.0] {
        let t = range.0 + k * (range.1 - range.0);
        let p = path.curve.eval(path.a, path.b, t)?.p;
        if s.project(&p).distance.abs() > tol.on {
            return Ok(false);
        }
    }
    Ok(true)
}

/// A closed edge may start anywhere, so start it away from the surface.
fn clear_start(path: &Bound, e: &Edge, s: &Surface, tol: Tolerance) -> Result<(f64, f64)> {
    let len = path.curve.length();
    if e.ends.is_none() {
        for k in [0.0, 0.137, 0.291, 0.618] {
            let p = path.curve.eval(path.a, path.b, k * len)?.p;
            if s.project(&p).distance.abs() > tol.clear {
                return Ok((k * len, (k + 1.0) * len));
            }
        }
    }
    Ok(e.range)
}

/// Trace the curves where faces of the two solids cross, and find the points
/// where such curves cross each other.
fn section(
    input: &[Solid; 2],
    op: Op,
    size: f64,
    tol: Tolerance,
) -> Result<(Vec<Carrier>, Vec<P>)> {
    let mut out = Vec::new();
    let mut junctions = Vec::new();
    for (i, fa) in input[0].faces.iter().enumerate() {
        for (j, fb) in input[1].faces.iter().enumerate() {
            let room = fa.bounds.overlap(&fb.bounds, tol.clear);
            if fa.surface == fb.surface || room.is_none() {
                continue;
            }
            let room = fa.bounds.overlap(&fb.bounds, 1e-3 * size).unwrap();
            let on = [fa.surface, fb.surface];
            let [sa, sb] = on.map(|s| &input[0].surfaces[s].shape);
            let seams = contacts(input, on, size, tol)?;
            let matters = |c: &P, r: f64| {
                for (e, reach) in &seams {
                    if r < 0.5 * reach && input[0].nearest_on(e, c, reach - r)?.is_some() {
                        return Ok(false);
                    }
                }
                // Checking the faces costs more than splitting a box, so check
                // now and then only.
                let level = (0.002 * size / r).log2();
                Ok(level < 0.0
                    || level.rem_euclid(3.0) >= 1.0
                    || input[0].reaches(i, c, r)? && input[1].reaches(j, c, r)?)
            };
            let (curves, met) = intersect_where(sa, sb, &room, size, CURVE_TOL * size, matters)?;
            for touch in met.iter().filter(|m| m.arms.is_empty()) {
                check_touch(input, [i, j], op, &touch.p, tol)?;
            }
            let crossed = met.into_iter().filter(|m| !m.arms.is_empty());
            junctions.extend(crossed.map(|j| j.p));
            for curve in curves {
                out.push(Carrier {
                    on,
                    range: (0.0, curve.length()),
                    curve: Arc::new(curve),
                    section: Some([i, j]),
                    marks: vec![],
                });
            }
        }
    }
    Ok((out, junctions))
}

/// Refuse two faces that touch at one point if the result would be pinched
/// there. It is not if one solid lies within the other there and they are
/// joined, or if they lie side by side and are not.
fn check_touch(input: &[Solid; 2], faces: [usize; 2], op: Op, p: &P, tol: Tolerance) -> Result<()> {
    let mut out = [[0.0; 3]; 2];
    let mut inner = true;
    for k in 0..2 {
        match input[k].place_on_face(faces[k], p, tol)? {
            Place::Outside => return Ok(()),
            Place::Face(_) => {}
            _ => inner = false,
        }
        out[k] = input[k].outward(&input[k].faces[faces[k]], p);
    }
    let nested = dot(&out[0], &out[1]) > 0.0;
    if inner && op == Op::Intersection || inner && nested == (op == Op::Union) {
        return Ok(());
    }
    let what = "two faces touch at a single point";
    Err(Error::Touching { what, at: *p })
}

/// Existing edges along which two surfaces are tangent, with the distance
/// within which the gap between the surfaces only grows.
fn contacts(
    input: &[Solid; 2],
    on: [usize; 2],
    size: f64,
    tol: Tolerance,
) -> Result<Vec<(Edge, f64)>> {
    let table = &input[0];
    let [a, b] = on.map(|s| &table.surfaces[s].shape);
    let mut out = Vec::new();
    'edges: for e in input.iter().flat_map(|s| &s.edges) {
        let mut reach = f64::INFINITY;
        for k in [0.0, 0.13, 0.29, 0.5, 0.71, 0.88, 1.0] {
            let x = table.sample(e, e.range.0 + k * (e.range.1 - e.range.0))?;
            let (qa, qb) = (a.project(&x.p), b.project(&x.p));
            let off = qa.distance.abs().max(qb.distance.abs());
            if off > tol.on || norm(&cross(&qa.normal, &qb.normal)) > 1e-9 {
                continue 'edges;
            }
            // Compare how the surfaces bend across the edge.
            let h = 1e-4 * size;
            let across = unit(&cross(&qa.normal, &x.tangent));
            let [p, q] = [h, -h].map(|h| along(&x.p, h, &across));
            let bend = |s: &Surface| {
                let back = scale(&s.project(&q).normal, &-1.0);
                dot(&add(&s.project(&p).normal, &back), &across) / (2.0 * h)
            };
            let flip = dot(&qa.normal, &qb.normal).signum();
            let apart = (bend(a) - flip * bend(b)).abs();
            let most = (a.normal_change(&x.p, h) + b.normal_change(&x.p, h)) / h;
            if apart < 1e-3 * most {
                continue 'edges;
            }
            reach = reach.min(0.2 * apart / (most * most));
        }
        out.push((e.clone(), reach));
    }
    Ok(out)
}

/// Find the vertices that lie on a carrier.
fn mark(input: &[Solid; 2], c: &mut Carrier, points: &[P], tol: Tolerance) -> Result<()> {
    let edge = Edge {
        on: c.on,
        between: c.on,
        curve: c.curve.clone(),
        range: c.range,
        ends: None,
    };
    for (i, p) in points.iter().enumerate() {
        match input[0].nearest_on(&edge, p, tol.clear)? {
            Some((t, d)) if d <= tol.on => c.marks.push((t, i)),
            Some(_) => {
                // A section curve runs on past its faces. No edge comes of it there.
                if let Some([a, b]) = c.section {
                    let r = 4.0 * tol.clear;
                    if !(input[0].reaches(a, p, r)? && input[1].reaches(b, p, r)?) {
                        continue;
                    }
                }
                let what = "a vertex almost meets an edge";
                return Err(Error::Touching { what, at: *p });
            }
            None => {}
        }
    }
    c.marks.sort_by(|a, b| a.0.total_cmp(&b.0));
    Ok(())
}

struct Stretch {
    range: (f64, f64),
    ends: [Option<usize>; 2],
}

/// Stretches of a carrier between its vertices.
fn stretches(c: &Carrier) -> Vec<Stretch> {
    let whole = c.curve.closed && c.range.1 - c.range.0 >= c.curve.length() * (1.0 - 1e-12);
    let m = &c.marks;
    if m.is_empty() {
        return vec![Stretch {
            range: c.range,
            ends: [None; 2],
        }];
    }
    let mut out: Vec<Stretch> = m
        .windows(2)
        .map(|w| Stretch {
            range: (w[0].0, w[1].0),
            ends: [Some(w[0].1), Some(w[1].1)],
        })
        .collect();
    let (first, last) = (m[0], m[m.len() - 1]);
    if whole {
        // The start of a closed edge can be marked at both ends of its range.
        if m.len() == 1 || first.1 != last.1 {
            let range = (last.0, first.0 + c.curve.length());
            out.push(Stretch {
                range,
                ends: [Some(last.1), Some(first.1)],
            });
        }
    } else {
        out.push(Stretch {
            range: (c.range.0, first.0),
            ends: [None, Some(first.1)],
        });
        out.push(Stretch {
            range: (last.0, c.range.1),
            ends: [Some(last.1), None],
        });
    }
    let short = 1e-12 * c.curve.length();
    out.retain(|s| s.range.1 - s.range.0 > short);
    out
}

/// Work out what the result looks like along one stretch, and record an edge
/// if there is one.
fn examine(
    input: &[Solid; 2],
    op: Op,
    c: &Carrier,
    s: Stretch,
    out: &mut Solid,
    pieces: &mut Vec<Piece>,
    tol: Tolerance,
) -> Result<()> {
    let edge = Edge {
        on: c.on,
        between: c.on,
        curve: c.curve.clone(),
        range: s.range,
        ends: None,
    };
    let middle = out.sample(&edge, 0.5 * (s.range.0 + s.range.1))?.p;
    // Overlapping carriers give the same stretch twice.
    for p in pieces.iter() {
        let same = match (p.edge.ends, s.ends) {
            (Some([a, b]), [Some(c), Some(d)]) => (a, b) == (c, d) || (a, b) == (d, c),
            (None, [None, None]) => true,
            _ => false,
        };
        if same
            && matches!(out.nearest_on(&p.edge, &middle, tol.clear)?, Some((_, d)) if d <= tol.on)
        {
            return Ok(());
        }
    }
    let mut last = Error::Inconsistent("nothing to classify");
    for k in [0.5, 0.37, 0.71, 0.13] {
        let x = out.sample(&edge, s.range.0 + k * (s.range.1 - s.range.0))?;
        match wedges_at(input, c, &x.p, &x.tangent, tol) {
            Ok(None) => return Ok(()),
            Ok(Some(w)) => {
                return record(input, op, edge, s.ends, w, &x.p, &x.tangent, out, pieces)
            }
            Err(e @ Error::Touching { .. }) => last = e,
            Err(e) => return Err(e),
        }
    }
    Err(last)
}

/// Describe both solids around a point. `None` if a section curve has left one
/// of its faces there.
fn wedges_at(
    input: &[Solid; 2],
    c: &Carrier,
    p: &P,
    t: &P,
    tol: Tolerance,
) -> Result<Option<[Wedges; 2]>> {
    let mut out = [None, None];
    for (side, w) in out.iter_mut().enumerate() {
        let place = match c.section {
            Some(faces) => input[side].place_on_face(faces[side], p, tol)?,
            None => input[side].locate(p, tol)?,
        };
        if c.section.is_some() && place == Place::Outside {
            return Ok(None);
        }
        *w = Some(wedges(&input[side], place, p, t)?);
    }
    Ok(Some(out.map(Option::unwrap)))
}

fn wedges(s: &Solid, place: Place, p: &P, t: &P) -> Result<Wedges> {
    let side = if t[0].abs() < 0.6 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 1.0, 0.0]
    };
    let x = unit(&cross(&side, t));
    let y = cross(t, &x);
    let ray = |surface: usize, normal: P, dir: P| {
        let dir = unit(&dir);
        let step = 1e-4 * s.bounds.diagonal();
        let ahead = along(p, step, &dir);
        let q = s.surfaces[surface].shape.project(&ahead);
        let rise = -q.distance * dot(&q.normal, &cross(t, &dir));
        Ray {
            bend: 2.0 * rise / (step * step),
            angle: dot(&dir, &y).atan2(dot(&dir, &x)).rem_euclid(TAU),
            surface,
            dir,
            normal,
            material_after: dot(&cross(t, &dir), &normal) < 0.0,
        }
    };
    let mut rays = Vec::new();
    match place {
        Place::Inside | Place::Outside => {}
        Place::Face(i) => {
            let n = s.outward(&s.faces[i], p);
            if dot(&n, t).abs() > 1e-6 {
                return Err(Error::Inconsistent("curve crosses a face unmarked"));
            }
            let d = cross(&n, t);
            rays.push(ray(s.faces[i].surface, n, d));
            rays.push(ray(s.faces[i].surface, n, scale(&d, &-1.0)));
        }
        Place::Edge(e) => {
            let at = s.nearest_on(&s.edges[e], p, f64::INFINITY)?.unwrap().0;
            let along = s.sample(&s.edges[e], at)?.tangent;
            if dot(&along, t).abs() < 1.0 - 1e-9 {
                return Err(Error::Inconsistent("curve crosses an edge unmarked"));
            }
            for f in &s.faces {
                for c in f.loops.iter().flatten().filter(|c| c.edge == e) {
                    let n = s.outward(f, p);
                    let way = if c.forward { 1.0 } else { -1.0 };
                    rays.push(ray(f.surface, n, scale(&cross(&n, &along), &way)));
                }
            }
        }
    }
    rays.sort_by(|a, b| a.angle.total_cmp(&b.angle));
    Ok(Wedges {
        rays,
        full: place == Place::Inside,
    })
}

impl Wedges {
    /// Whether there is material just after a ray's position.
    fn after(&self, at: &Ray) -> bool {
        let before = self
            .rays
            .iter()
            .rev()
            .find(|r| r.order(at) != Ordering::Greater);
        before
            .or(self.rays.last())
            .map_or(self.full, |r| r.material_after)
    }
}

/// Combine the wedges of both solids and keep the edge if one results.
#[allow(clippy::too_many_arguments)]
fn record(
    input: &[Solid; 2],
    op: Op,
    mut edge: Edge,
    ends: [Option<usize>; 2],
    mut w: [Wedges; 2],
    p: &P,
    t: &P,
    out: &mut Solid,
    pieces: &mut Vec<Piece>,
) -> Result<()> {
    // Bring directions just below a full turn next to those just above zero.
    for w in &mut w {
        for r in w.rays.iter_mut().filter(|r| r.angle > TAU - SAME_ANGLE) {
            r.angle -= TAU;
        }
        w.rays.sort_by(Ray::order);
    }
    let mut all: Vec<Ray> = w.iter().flat_map(|w| w.rays.iter().copied()).collect();
    all.sort_by(Ray::order);
    for (i, a) in all.iter().enumerate() {
        for b in &all[i + 1..] {
            let gap = (a.angle - b.angle).abs();
            if gap > UNCLEAR_ANGLE || a.surface == b.surface {
                continue;
            }
            // Bends are measured with a small error, so they must differ clearly.
            let clear = 1e-2 * (a.bend.abs() + b.bend.abs()) + 1e-6 / input[0].bounds.diagonal();
            if gap > SAME_ANGLE || (a.bend - b.bend).abs() < clear {
                return Err(Error::Tangent { at: *p });
            }
        }
    }
    note_kinks(input, &edge, &all, p, out);
    all.dedup_by(|b, a| a.order(b) == Ordering::Equal);
    let state = |at: &Ray| op.apply(w[0].after(at), w[1].after(at));
    let mut left: Vec<(Ray, bool)> = Vec::new();
    for (i, r) in all.iter().enumerate() {
        let before = &all[(i + all.len() - 1) % all.len()];
        let (was, is) = (state(before), state(r));
        if was != is {
            left.push((*r, is));
        }
    }
    let [(a, a_after), (b, b_after)] = left[..] else {
        if left.is_empty() {
            return Ok(());
        }
        let what = "more than two faces meet along an edge";
        return Err(Error::Touching { what, at: *p });
    };
    if a.surface == b.surface {
        // One smooth face runs across.
        return Ok(());
    }
    edge.ends = match ends {
        [Some(a), Some(b)] => Some([a, b]),
        [None, None] if edge.curve.closed => None,
        _ => return Err(Error::Inconsistent("an edge ends in open space")),
    };
    let uses = [(a, a_after), (b, b_after)].map(|(r, after)| {
        let normal = if after == r.material_after {
            r.normal
        } else {
            scale(&r.normal, &-1.0)
        };
        let own = out.surfaces[r.surface].shape.project(p).normal;
        let forward = dot(&cross(&normal, t), &r.dir) > 0.0;
        ((r.surface, dot(&own, &normal) > 0.0), forward)
    });
    // Define the edge by the two faces that meet there, or if they are tangent
    // by whichever surfaces through it cross most squarely.
    edge.between = [a.surface, b.surface];
    let normal = |s: usize| out.surfaces[s].shape.project(p).normal;
    let sine = |on: [usize; 2]| norm(&cross(&normal(on[0]), &normal(on[1])));
    let mut on = edge.between;
    if sine(on) < 1e-3 {
        let mut through: Vec<usize> = all.iter().map(|r| r.surface).chain(edge.on).collect();
        through.sort();
        through.dedup();
        for (i, &a) in through.iter().enumerate() {
            for &b in &through[i + 1..] {
                if sine([a, b]) > sine(on) * (1.0 + 1e-9) {
                    on = [a, b];
                }
            }
        }
        if sine(on) < 1e-3 {
            return Err(Error::Tangent { at: *p });
        }
    }
    if edge.on != on {
        let mut c = (*edge.curve).clone();
        c.sign = dot(&cross(&normal(on[0]), &normal(on[1])), t).signum();
        edge.on = on;
        edge.curve = Arc::new(c);
    }
    pieces.push(Piece { edge, uses });
    Ok(())
}

/// A third surface through an edge makes area change differently in the two
/// directions of any parameter that moves it off the edge.
fn note_kinks(input: &[Solid; 2], edge: &Edge, rays: &[Ray], p: &P, out: &mut Solid) {
    let mut others: Vec<usize> = rays.iter().map(|r| r.surface).collect();
    others.sort();
    others.dedup();
    others.retain(|s| !edge.on.contains(s));
    if others.is_empty() {
        return;
    }
    let table = &input[0];
    let [(na, ra), (nb, rb)] = edge.on.map(|s| table.normal_rate(s, p));
    let t = cross(&na, &nb);
    for s in others {
        let (n, r) = table.normal_rate(s, p);
        for k in 0..r.len() {
            let Some(w) = solve3(&[na, nb, t], [ra[k], rb[k], 0.0]) else {
                continue;
            };
            let known = out.kinks.iter().any(|q| q.parameter == k);
            if !known && (dot(&n, &w) - r[k]).abs() > 1e-9 * (1.0 + norm(&w)) {
                let between = [edge.on[0], s].map(|s| table.surfaces[s].name.clone());
                out.kinks.push(Kink {
                    parameter: k,
                    volume: false,
                    between,
                });
            }
        }
    }
}

impl Piece {
    fn reversed(&self) -> Piece {
        let e = &self.edge;
        let len = e.curve.length();
        let mut range = (len - e.range.1, len - e.range.0);
        if range.0 < 0.0 && e.curve.closed {
            range = (range.0 + len, range.1 + len);
        }
        Piece {
            edge: Edge {
                on: e.on,
                between: e.between,
                curve: Arc::new(e.curve.reversed()),
                range,
                ends: e.ends.map(|[a, b]| [b, a]),
            },
            uses: self.uses.map(|(side, forward)| (side, !forward)),
        }
    }
}

/// Merge edges that continue each other between the same two faces.
fn join_smooth(
    table: &Solid,
    mut pieces: Vec<Piece>,
    points: &[P],
    tol: Tolerance,
) -> Result<Vec<Piece>> {
    for v in 0..points.len() {
        let at: Vec<usize> = (0..pieces.len())
            .filter(|&i| pieces[i].edge.ends.is_some_and(|e| e.contains(&v)))
            .collect();
        let sides = |p: &Piece| {
            let mut s = p.uses.map(|u| u.0);
            s.sort();
            s
        };
        match at[..] {
            [i] if pieces[i].edge.ends == Some([v, v]) && !pieces[i].edge.pinned(0) => {
                let e = &pieces[i].edge;
                let (a, b) = (table.sample(e, e.range.0)?, table.sample(e, e.range.1)?);
                if dot(&a.tangent, &b.tangent) > 1.0 - 1e-9 {
                    let ring = close_up(table, e)?;
                    pieces[i].edge = ring;
                }
            }
            [i, j] if sides(&pieces[i]) == sides(&pieces[j]) => {
                let start = |p: &Piece| p.edge.ends.unwrap()[0] == v;
                let a = if start(&pieces[i]) {
                    pieces[i].reversed()
                } else {
                    pieces[i].clone()
                };
                let b = if start(&pieces[j]) {
                    pieces[j].clone()
                } else {
                    pieces[j].reversed()
                };
                let (x, y) = (
                    table.sample(&a.edge, a.edge.range.1)?,
                    table.sample(&b.edge, b.edge.range.0)?,
                );
                let more = samples(table, &b.edge)?;
                let off = |s: usize, p: &P| table.surfaces[s].shape.project(p).distance.abs();
                let strays =
                    |x: &crate::curve::Sample| a.edge.on.iter().any(|&s| off(s, &x.p) > tol.on);
                // Two surfaces that are tangent at the vertex need it as an end.
                let junction = a.edge.pinned(1) || b.edge.pinned(0);
                if junction || dot(&x.tangent, &y.tangent) < 1.0 - 1e-9 || more.iter().any(strays) {
                    continue;
                }
                let mut samples = samples(table, &a.edge)?;
                samples.extend(more.into_iter().skip(1));
                let curve = Curve::through(
                    &a.edge.curve,
                    &samples,
                    false,
                    [a.edge.pinned(0), b.edge.pinned(1)],
                );
                let ends = Some([a.edge.ends.unwrap()[0], b.edge.ends.unwrap()[1]]);
                let mut edge = Edge {
                    on: a.edge.on,
                    between: a.edge.between,
                    range: (0.0, curve.length()),
                    curve: Arc::new(curve),
                    ends,
                };
                if edge.ends.is_some_and(|e| e[0] == e[1]) && !edge.pinned(0) {
                    let (p, q) = (&samples[0], &samples[samples.len() - 1]);
                    let w = edge.ends.unwrap()[0];
                    let busy = pieces.iter().enumerate().any(|(k, p)| {
                        k != i && k != j && p.edge.ends.is_some_and(|e| e.contains(&w))
                    });
                    if !busy && dot(&p.tangent, &q.tangent) > 1.0 - 1e-9 {
                        edge = close_up(table, &edge)?;
                    }
                }
                pieces[i] = Piece { edge, uses: a.uses };
                pieces.remove(j);
            }
            _ => {}
        }
    }
    Ok(pieces)
}

fn samples(table: &Solid, e: &Edge) -> Result<Vec<crate::curve::Sample>> {
    Solid::spans(e)
        .iter()
        .map(|&t| table.sample(e, t))
        .collect()
}

/// Turn an edge that returns to its start into a closed edge with no vertex.
fn close_up(table: &Solid, e: &Edge) -> Result<Edge> {
    let mut s = samples(table, e)?;
    let last = s.len() - 1;
    s[last] = s[0];
    let curve = Curve::through(&e.curve, &s, true, [false; 2]);
    Ok(Edge {
        on: e.on,
        between: e.between,
        range: (0.0, curve.length()),
        curve: Arc::new(curve),
        ends: None,
    })
}

/// Build faces from the edges of the result.
fn assemble(
    input: &[Solid; 2],
    op: Op,
    out: &mut Solid,
    pieces: Vec<Piece>,
    points: &[P],
    tol: Tolerance,
) -> Result<()> {
    let mut sides: BTreeMap<Side, Vec<Coedge>> = BTreeMap::new();
    for (i, s) in input.iter().enumerate() {
        for f in &s.faces {
            let flipped = op == Op::Difference && i == 1;
            sides
                .entry((f.surface, (f.sense > 0.0) != flipped))
                .or_default();
        }
    }
    let mut known: HashMap<usize, usize> = HashMap::new();
    for p in pieces {
        let edge = out.edges.len();
        for (side, forward) in p.uses {
            sides
                .entry(side)
                .or_default()
                .push(Coedge { edge, forward });
        }
        let ends = p.edge.ends.map(|e| {
            e.map(|v| {
                *known.entry(v).or_insert_with(|| {
                    out.vertices.push(Vertex {
                        p: points[v],
                        on: vec![],
                    });
                    out.vertices.len() - 1
                })
            })
        });
        out.edges.push(Edge { ends, ..p.edge });
    }
    for i in 0..out.vertices.len() {
        out.vertices[i].on = defining(out, i)?;
        out.note_split(i);
    }
    out.clear_poles()?;
    for ((surface, outward), coedges) in sides {
        let s = &out.surfaces[surface].shape;
        let sense = if outward { 1.0 } else { -1.0 };
        // A cone's tip can only be kept from a face that has it.
        let faces = || input.iter().flat_map(|s| &s.faces);
        let had = s.tip().is_none() || faces().any(|f| f.surface == surface && f.base);
        let base = s.has_base() && had && holds(input, op, surface, sense, &s.base_point(), tol)?;
        let mut bounds = Bounds::empty();
        for f in input
            .iter()
            .flat_map(|s| &s.faces)
            .filter(|f| f.surface == surface)
        {
            bounds = bounds.union(&f.bounds);
        }
        let loops = link(out, &coedges, surface, sense)?;
        split_face(
            out,
            Face {
                surface,
                sense,
                loops,
                base,
                bounds,
                outline: Default::default(),
            },
        )?;
    }
    Ok(())
}

/// Whether a point of a surface is on the result's boundary, facing `sense`.
fn holds(
    input: &[Solid; 2],
    op: Op,
    surface: usize,
    sense: f64,
    p: &P,
    tol: Tolerance,
) -> Result<bool> {
    let n = input[0].surfaces[surface].shape.project(p).normal;
    // Material just above and just below the surface.
    let mut sides = [[false; 2]; 2];
    for (s, side) in input.iter().zip(&mut sides) {
        *side = match s.locate(p, tol)? {
            Place::Inside => [true; 2],
            Place::Outside => [false; 2],
            Place::Face(i) => {
                let up = dot(&s.outward(&s.faces[i], p), &n) > 0.0;
                [!up, up]
            }
            Place::Edge(_) => {
                let what = "a coordinate pole meets an edge";
                return Err(Error::Touching { what, at: *p });
            }
        };
    }
    let above = op.apply(sides[0][0], sides[1][0]);
    let below = op.apply(sides[0][1], sides[1][1]);
    Ok(above != below && below == (sense > 0.0))
}

/// The surfaces that meet at a vertex. A well-conditioned three come first, or
/// the two that are tangent at a junction.
fn defining(s: &Solid, vertex: usize) -> Result<Vec<usize>> {
    let mut on: Vec<usize> = Vec::new();
    for e in s
        .edges
        .iter()
        .filter(|e| e.ends.is_some_and(|v| v.contains(&vertex)))
    {
        for i in e.on {
            if !on.contains(&i) {
                on.push(i);
            }
        }
    }
    let p = s.vertices[vertex].p;
    let n: Vec<P> = on
        .iter()
        .map(|&i| s.surfaces[i].shape.project(&p).normal)
        .collect();
    let mut best = (1e-9, [0; 3]);
    for i in 0..n.len() {
        for j in 0..i {
            for k in 0..j {
                let det = dot(&n[i], &cross(&n[j], &n[k])).abs();
                if det > best.0 * (1.0 + 1e-9) {
                    best = (det, [k, j, i]);
                }
            }
        }
    }
    if best.1 == [0; 3] {
        let ends_here = |e: &&Edge| {
            e.ends
                .is_some_and(|v| (0..2).any(|i| v[i] == vertex && e.pinned(i)))
        };
        if let Some(e) = s.edges.iter().find(ends_here) {
            on.retain(|i| !e.on.contains(i));
            return Ok(e.on.into_iter().chain(on).collect());
        }
        let what = "surfaces do not fix a vertex";
        return Err(Error::Touching { what, at: p });
    }
    let first = best.1.map(|k| on[k]);
    on.retain(|i| !first.contains(i));
    Ok(first.into_iter().chain(on).collect())
}

/// Join coedges end to start into closed loops. Where several start at one
/// vertex, the next is the first one met when turning through the face.
fn link(out: &Solid, coedges: &[Coedge], surface: usize, sense: f64) -> Result<Vec<Vec<Coedge>>> {
    let end = |c: &Coedge, last: bool| {
        out.edges[c.edge]
            .ends
            .map(|e| e[(c.forward == last) as usize])
    };
    // Direction of travel at the start or end of a coedge.
    let heading = |c: &Coedge, last: bool| -> Result<P> {
        let e = &out.edges[c.edge];
        let t = if c.forward == last {
            e.range.1
        } else {
            e.range.0
        };
        let way = if c.forward { 1.0 } else { -1.0 };
        Ok(scale(&out.sample(e, t)?.tangent, &way))
    };
    let mut left: Vec<Coedge> = coedges.to_vec();
    let mut loops = Vec::new();
    while !left.is_empty() {
        let mut ring = vec![left.remove(0)];
        while let Some(v) = end(&ring[ring.len() - 1], true) {
            let start = end(&ring[0], false) == Some(v);
            let next: Vec<Coedge> = (left.iter().chain(start.then_some(&ring[0])))
                .filter(|c| end(c, false) == Some(v))
                .copied()
                .collect();
            let c = match next[..] {
                [] => return Err(Error::Inconsistent("open face boundary")),
                [c] => c,
                _ => {
                    let at = out.vertices[v].p;
                    let n = out.surfaces[surface].shape.project(&at).normal;
                    let n = scale(&n, &sense);
                    let back = scale(&heading(&ring[ring.len() - 1], true)?, &-1.0);
                    let side = cross(&back, &n);
                    let mut turns = Vec::new();
                    for c in next {
                        let d = heading(&c, false)?;
                        let turn = dot(&d, &side).atan2(dot(&d, &back)).rem_euclid(TAU);
                        turns.push((turn, c));
                    }
                    turns.sort_by(|a, b| a.0.total_cmp(&b.0));
                    if turns[0].0 < UNCLEAR_ANGLE || turns[1].0 - turns[0].0 < UNCLEAR_ANGLE {
                        let what = "edges leave a vertex the same way";
                        return Err(Error::Touching { what, at });
                    }
                    turns[0].1
                }
            };
            if c == ring[0] {
                break;
            }
            left.retain(|x| *x != c);
            ring.push(c);
        }
        loops.push(ring);
    }
    Ok(loops)
}

/// Divide a set of loops on one surface into connected faces.
fn split_face(out: &mut Solid, whole: Face) -> Result<()> {
    if whole.loops.is_empty() {
        if whole.base {
            out.faces.push(whole);
        }
        return Ok(());
    }
    let s = out.surfaces[whole.surface].shape.clone();
    if s.is_tube() {
        return split_tube(out, &s, whole);
    }
    let coedges: Vec<Coedge> = whole.loops.iter().flatten().copied().collect();
    let owner: Vec<usize> = whole
        .loops
        .iter()
        .enumerate()
        .flat_map(|(i, l)| l.iter().map(move |_| i))
        .collect();
    let outline = out.outline(&s, whole.sense, &coedges)?;
    let n = whole.loops.len();
    // Group `n` is the part that contains the base of the surface.
    let mut group: Vec<usize> = (0..=n).collect();
    let mut opens_up = vec![false; n];
    for (i, l) in whole.loops.iter().enumerate() {
        let (winding, area, us) = sweep(out, &s, l)?;
        let wraps = s.period().is_some_and(|p| winding.abs() > 0.5 * p);
        opens_up[i] = whole.sense * if wraps { winding } else { area } > 0.0;
        if opens_up[i] {
            continue;
        }
        // The face lies below this loop. Whatever is met first going down
        // bounds the same piece.
        for u in us {
            let rungs = out.rungs(&s, &outline, u)?;
            let Some(k) = rungs.iter().position(|r| owner[r.coedge] == i) else {
                continue;
            };
            if rungs[k].up > 0.0 {
                return Err(Error::Inconsistent("loop faces the wrong way"));
            }
            let next = if k > 0 { owner[rungs[k - 1].coedge] } else { n };
            let (from, to) = (group[i], group[next]);
            group
                .iter_mut()
                .filter(|g| **g == from)
                .for_each(|g| *g = to);
        }
    }
    let mut ids = group.clone();
    ids.sort();
    ids.dedup();
    for id in ids {
        let base = id == group[n];
        if base && !whole.base {
            if (0..n).any(|i| group[i] == id) {
                return Err(Error::Inconsistent("face has no outer boundary"));
            }
            continue;
        }
        let members: Vec<usize> = (0..n).filter(|&i| group[i] == id).collect();
        let outer = members.iter().filter(|&&i| opens_up[i]).count();
        if outer != !base as usize {
            return Err(Error::Inconsistent("face boundary does not nest"));
        }
        let loops: Vec<_> = members.iter().map(|&i| whole.loops[i].clone()).collect();
        // A flat face lies within its edges. A curved one can bulge past them.
        let bounds = if s.kind == Kind::Plane {
            out.edge_bounds(&loops)
        } else {
            whole.bounds
        };
        out.faces.push(Face {
            loops,
            base,
            bounds,
            outline: Default::default(),
            ..whole
        });
    }
    Ok(())
}

/// `split_face` for a surface that closes both ways, where no direction leads
/// to an outer boundary. Follow the parts that are inside from line to line.
fn split_tube(out: &mut Solid, s: &Surface, whole: Face) -> Result<()> {
    let coedges: Vec<Coedge> = whole.loops.iter().flatten().copied().collect();
    let loop_of = whole.loops.iter().enumerate();
    let owner: Vec<usize> = loop_of
        .flat_map(|(i, l)| l.iter().map(move |_| i))
        .collect();
    let outline = out.outline(s, whole.sense, &coedges)?;
    let mut stops = outline.stops();
    let (first, last) = s.u_ends();
    stops.extend([first, last]);
    stops.sort_by(f64::total_cmp);
    stops.dedup_by(|b, a| *b - *a < 1e-9);
    let mut lines = vec![s.u_turn(s.home)];
    for w in stops.windows(2) {
        let steps = ((w[1] - w[0]) / 0.2).ceil();
        let at = |k: usize| w[0] + (k as f64 + 0.483) / steps * (w[1] - w[0]);
        lines.extend((0..steps as usize).map(at));
    }
    lines.sort_by(f64::total_cmp);
    // Groups join loops with stretches of the lines that lie in the face.
    let n = whole.loops.len();
    let mut group: Vec<usize> = (0..n).collect();
    let join = |group: &mut Vec<usize>, a: usize, b: usize| {
        let (from, to) = (group[a], group[b]);
        let same = group.iter_mut().filter(|g| **g == from);
        same.for_each(|g| *g = to);
    };
    let (start, end) = (s.cut, s.cut + TAU);
    let mut rows: Vec<Vec<(f64, f64, usize)>> = Vec::new();
    let mut home = None;
    for &u in &lines {
        let rungs = out.rungs(s, &outline, u)?;
        let mut row = Vec::new();
        let mut inside = outline.base_at(whole.base, u) > 0.5;
        let (mut from, mut last) = (start, None);
        let edge = |out: f64, k: Option<usize>| (out, k);
        for (v, k) in (rungs.iter().map(|r| edge(r.v, Some(owner[r.coedge])))).chain([(end, None)])
        {
            if inside {
                let id = group.len();
                group.push(id);
                for k in [last, k].into_iter().flatten() {
                    join(&mut group, k, id);
                }
                row.push((from, v, id));
            }
            inside = !inside;
            (from, last) = (v, k);
        }
        // An odd number of steps would leave the line on the other side.
        if inside == (outline.base_at(whole.base, u) > 0.5) {
            return Err(Error::Inconsistent("face boundary does not nest"));
        }
        if let (Some(a), Some(b)) = (row.first(), row.last()) {
            if a.0 == start && b.1 == end {
                join(&mut group, a.2, b.2);
            }
        }
        if u == s.u_turn(s.home) {
            home = Some(row.first().filter(|r| r.0 == start).map(|r| r.2));
        }
        rows.push(row);
    }
    for i in 0..rows.len() {
        for a in &rows[i] {
            for b in &rows[(i + 1) % rows.len()] {
                if a.0.max(b.0) + 1e-6 < a.1.min(b.1) {
                    join(&mut group, a.2, b.2);
                }
            }
        }
    }
    // A loop that stays at one `u` crosses no line. Look at the line beside it.
    let flanks = outline.flanks();
    for i in 0..n {
        if group
            .iter()
            .enumerate()
            .any(|(k, g)| k != i && *g == group[i])
        {
            continue;
        }
        let mine = flanks.iter().filter(|f| owner[f.0] == i);
        let Some(f) = mine.max_by(|a, b| a.3.abs().total_cmp(&b.3.abs())) else {
            continue;
        };
        let ahead = |k: &usize| {
            let gap = (lines[*k] - f.1) * f.3.signum() - 1e-9;
            let past = if gap < 0.0 { f64::INFINITY } else { gap };
            s.period().map_or(past, |p| gap.rem_euclid(p))
        };
        let next = (0..lines.len())
            .min_by(|a, b| ahead(a).total_cmp(&ahead(b)))
            .unwrap();
        let beside = rows[next].iter().find(|r| r.0 <= f.2 && f.2 <= r.1);
        let id = beside
            .ok_or(Error::Inconsistent("loop faces the wrong way"))?
            .2;
        join(&mut group, i, id);
    }
    let home = home.flatten().map(|id| group[id]);
    let mut ids = group.clone();
    ids.sort();
    ids.dedup();
    for id in ids {
        let members = (0..n).filter(|&i| group[i] == id);
        let loops: Vec<_> = members.map(|i| whole.loops[i].clone()).collect();
        if loops.is_empty() {
            return Err(Error::Inconsistent("face has no boundary"));
        }
        out.faces.push(Face {
            loops,
            base: home == Some(id),
            ..whole.clone()
        });
    }
    Ok(())
}

/// Net turn in `u`, signed area in `(u, v)`, and probe lines near the lowest
/// point first, then elsewhere along the loop.
fn sweep(out: &Solid, s: &Surface, l: &[Coedge]) -> Result<(f64, f64, Vec<f64>)> {
    let mut uv: Vec<[f64; 2]> = Vec::new();
    for c in l {
        let e = &out.edges[c.edge];
        let mut ts = out.spans_on(e, s)?;
        let mids: Vec<f64> = ts.windows(2).map(|w| 0.5 * (w[0] + w[1])).collect();
        ts.extend(mids);
        ts.sort_by(f64::total_cmp);
        if !c.forward {
            ts.reverse();
        }
        for t in ts {
            let q = s.project(&out.sample(e, t)?.p);
            let u = uv
                .last()
                .map_or(q.u, |last| last[0] + s.u_delta(q.u, last[0]));
            uv.push([u, q.v]);
        }
    }
    let winding = uv[uv.len() - 1][0] - uv[0][0];
    let area = uv
        .windows(2)
        .map(|w| 0.5 * (w[0][0] * w[1][1] - w[1][0] * w[0][1]))
        .sum();
    let low = (0..uv.len())
        .min_by(|&a, &b| uv[a][1].total_cmp(&uv[b][1]))
        .unwrap();
    // Skip steps that barely move in `u`: a line there would run along an edge.
    let lo = uv.iter().map(|p| p[0]).fold(f64::INFINITY, f64::min);
    let hi = uv.iter().map(|p| p[0]).fold(f64::NEG_INFINITY, f64::max);
    // A curve traced in very many steps has only short ones.
    let least = (hi - lo) * (1.0 / uv.len() as f64).min(1e-3);
    let mut us = Vec::new();
    for k in [0, uv.len() / 3, uv.len() / 2, 2 * uv.len() / 3] {
        for back in [false, true] {
            let step = |i: usize| {
                let w = if back {
                    low + k + uv.len() - 1 - i
                } else {
                    low + k + i
                };
                let (a, b) = (uv[w % uv.len()][0], uv[(w + 1) % uv.len()][0]);
                ((b - a).abs() > least).then_some(a + 0.483 * (b - a))
            };
            us.extend((0..uv.len()).find_map(step));
        }
    }
    Ok((winding, area, us))
}

/// Drop surfaces that no face, edge or vertex uses.
pub(crate) fn compact(s: &mut Solid) {
    let mut used = vec![false; s.surfaces.len()];
    s.faces.iter().for_each(|f| used[f.surface] = true);
    s.edges
        .iter()
        .flat_map(|e| e.on.iter().chain(&e.between))
        .for_each(|&i| used[i] = true);
    s.vertices
        .iter()
        .for_each(|v| v.on.iter().for_each(|&i| used[i] = true));
    let mut next = 0;
    let to: Vec<usize> = used
        .iter()
        .map(|&u| {
            next += u as usize;
            next.wrapping_sub(1)
        })
        .collect();
    let mut keep = used.iter();
    s.surfaces.retain(|_| *keep.next().unwrap());
    s.faces.iter_mut().for_each(|f| f.surface = to[f.surface]);
    for e in &mut s.edges {
        e.on = e.on.map(|i| to[i]);
        e.between = e.between.map(|i| to[i]);
    }
    s.vertices
        .iter_mut()
        .for_each(|v| v.on.iter_mut().for_each(|i| *i = to[*i]));
}
