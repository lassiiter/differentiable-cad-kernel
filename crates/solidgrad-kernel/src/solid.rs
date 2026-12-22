//! Solids: surfaces, edges, vertices and faces, with no feature-specific data.

use crate::curve::{Curve, Sample};
use crate::error::{Error, Result};
use crate::intersect::{crossings, is_near, Bound, Line};
use crate::scalar::{Real, Var};
use crate::surface::Surface;
use crate::vec3::{add, cross, dist, dot, scale, solve3, sub, unit, Bounds, P};
use std::rc::Rc;

#[derive(Clone, Debug)]
pub struct SurfaceRecord {
    pub shape: Surface,
    /// The same surface with derivatives in the design parameters.
    pub source: Surface<Var>,
    /// The feature and role that made it, such as `drill/side`.
    pub name: String,
}

#[derive(Clone, Debug)]
pub struct Vertex {
    pub p: P,
    /// The surfaces that define the point.
    pub on: [usize; 3],
}

/// A stretch of the curve where two surfaces meet.
#[derive(Clone, Debug)]
pub struct Edge {
    pub on: [usize; 2],
    pub curve: Rc<Curve>,
    pub range: (f64, f64),
    /// End vertices. `None` for a closed edge that needs no vertex.
    pub ends: Option<[usize; 2]>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Coedge {
    pub edge: usize,
    pub forward: bool,
}

/// Part of a surface. Seen from outside the solid, the face lies to the left
/// of its coedges.
#[derive(Clone, Debug)]
pub struct Face {
    pub surface: usize,
    /// `1` when the surface normal points out of the solid, else `-1`.
    pub sense: f64,
    pub loops: Vec<Vec<Coedge>>,
    /// Whether the face contains the start of the surface's `v` range. Only
    /// surfaces that close up there, such as a sphere, can have this set.
    pub base: bool,
    pub bounds: Bounds,
}

#[derive(Clone, Debug)]
pub struct Solid {
    pub surfaces: Vec<SurfaceRecord>,
    pub vertices: Vec<Vertex>,
    pub edges: Vec<Edge>,
    pub faces: Vec<Face>,
    /// Encloses the solid, not always tightly.
    pub bounds: Bounds,
}

/// A point of a face boundary on a line of constant `u`.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Rung {
    pub v: f64,
    /// `1` when the face lies above, `-1` when it lies below.
    pub up: f64,
    pub coedge: usize,
}

impl Solid {
    pub fn bound(&self, e: &Edge) -> (Rc<Curve>, &Surface, &Surface) {
        (
            e.curve.clone(),
            &self.surfaces[e.on[0]].shape,
            &self.surfaces[e.on[1]].shape,
        )
    }

    pub fn sample(&self, e: &Edge, t: f64) -> Result<Sample> {
        let (c, a, b) = self.bound(e);
        c.eval(a, b, t)
    }

    /// Parameters that divide an edge into its stored spans, ends included.
    pub fn spans(e: &Edge) -> Vec<f64> {
        let mut ts = vec![e.range.0];
        ts.extend(e.curve.breaks(e.range.0, e.range.1));
        ts.push(e.range.1);
        ts
    }

    /// `spans`, divided further where the surface's coordinates change fast.
    pub(crate) fn spans_on(&self, e: &Edge, s: &Surface) -> Result<Vec<f64>> {
        let spans = Self::spans(e);
        let mut out = vec![spans[0]];
        for w in spans.windows(2) {
            let mut todo = vec![(w[0], w[1], 0)];
            while let Some((a, b, depth)) = todo.pop() {
                let mut room = f64::INFINITY;
                for t in [a, 0.5 * (a + b), b] {
                    room = room.min(s.chart_scale(&self.sample(e, t)?.p));
                }
                if b - a <= 0.7 * room {
                    out.push(b);
                } else if depth < 20 {
                    let mid = 0.5 * (a + b);
                    todo.extend([(mid, b, depth + 1), (a, mid, depth + 1)]);
                } else {
                    let at = self.sample(e, a)?.p;
                    return Err(Error::Touching {
                        what: "an edge meets a coordinate pole",
                        at,
                    });
                }
            }
        }
        Ok(out)
    }

    /// Turn the coordinates of closed-up surfaces so that no edge runs near a
    /// pole. The shape and its derivatives do not change.
    pub(crate) fn clear_poles(&mut self) -> Result<()> {
        for i in 0..self.surfaces.len() {
            let s = &self.surfaces[i].shape;
            if s.v_range().1.is_none() {
                continue;
            }
            // Edge points as directions in the surface's own frame.
            let mut seen = Vec::new();
            for e in self.edges.iter().filter(|e| e.on.contains(&i)) {
                for t in Self::spans(e) {
                    let n = s.project(&self.sample(e, t)?.p).normal;
                    seen.push([dot(&n, &s.x), dot(&n, &s.y), dot(&n, &s.z)]);
                }
            }
            let room = |z: &P| {
                seen.iter()
                    .map(|q| 1.0 - dot(q, z).abs())
                    .fold(1.0, f64::min)
            };
            let mut best = [0.0, 0.0, 1.0];
            if room(&best) > 0.1 {
                continue;
            }
            for k in 0..200 {
                let h = 1.0 - (k as f64 + 0.5) / 200.0;
                let (sin, cos) = (2.399963229728653 * k as f64).sin_cos();
                let r = (1.0 - h * h).sqrt();
                let z = [r * cos, r * sin, h];
                if room(&z) > room(&best) {
                    best = z;
                }
            }
            let side = if best[0].abs() < 0.6 {
                [1.0, 0.0, 0.0]
            } else {
                [0.0, 1.0, 0.0]
            };
            let x = unit(&cross(&side, &best));
            let turned = self.surfaces[i].source.turned(&[x, cross(&best, &x), best]);
            self.surfaces[i].shape = turned.value();
            self.surfaces[i].source = turned;
        }
        Ok(())
    }

    pub(crate) fn is_near_edge(&self, e: &Edge, p: &P, within: f64) -> Result<bool> {
        let (c, a, b) = self.bound(e);
        is_near(&Bound { curve: &c, a, b }, e.range, p, within)
    }

    /// Boundary points of a set of coedges on the line `u = u0`.
    pub(crate) fn rungs(
        &self,
        s: &Surface,
        sense: f64,
        coedges: &[Coedge],
        u0: f64,
    ) -> Result<Vec<Rung>> {
        let mut out = Vec::new();
        for (i, c) in coedges.iter().enumerate() {
            let e = &self.edges[c.edge];
            let way = sense * if c.forward { 1.0 } else { -1.0 };
            // Offset from the line, its rate, and height. Edges that share a
            // vertex must agree on its side of the line, so use its position.
            let look = |t: f64| -> Result<(f64, f64, f64)> {
                let x = self.sample(e, t)?;
                let corner = |k: usize| e.ends.map(|v| self.vertices[v[k]].p);
                let p = if t == e.range.0 {
                    corner(0)
                } else if t == e.range.1 {
                    corner(1)
                } else {
                    None
                };
                let q = s.project(&p.unwrap_or(x.p));
                let su = s.tangents(q.u, q.v).0;
                let rate = dot(&su, &x.tangent) / dot(&su, &su);
                Ok((s.u_delta(q.u, u0), rate, q.v))
            };
            let mut push = |mut a: f64, mut fa: f64, mut b: f64, mut fb: f64| -> Result<()> {
                let up = way * if fb >= 0.0 { 1.0 } else { -1.0 };
                let mut v = look(a)?.2;
                for k in 0..80 {
                    let mut t = b - fb * (b - a) / (fb - fa);
                    if k % 3 == 2 || !(t > a && t < b) {
                        t = 0.5 * (a + b);
                    }
                    let (f, _, h) = look(t)?;
                    v = h;
                    if (f >= 0.0) == (fa >= 0.0) {
                        (a, fa) = (t, f);
                    } else {
                        (b, fb) = (t, f);
                    }
                    if f == 0.0 || b - a < 1e-14 * (1.0 + b.abs()) {
                        break;
                    }
                }
                out.push(Rung { v, up, coedge: i });
                Ok(())
            };
            let ts = self.spans_on(e, s)?;
            let mut last = look(ts[0])?;
            for w in ts.windows(2) {
                let next = look(w[1])?;
                let wraps = s
                    .period()
                    .is_some_and(|p| (next.0 - last.0).abs() > 0.5 * p);
                if !wraps && (last.0 >= 0.0) != (next.0 >= 0.0) {
                    push(w[0], last.0, w[1], next.0)?;
                } else if !wraps && last.1 * next.1 < 0.0 && last.1 * last.0 < 0.0 {
                    // The span turns back towards the line. Find how close it
                    // comes, and count both crossings if it goes past.
                    let (mut a, mut b) = (w[0], w[1]);
                    for _ in 0..60 {
                        let m = 0.5 * (a + b);
                        if look(m)?.1 * last.1 > 0.0 {
                            a = m;
                        } else {
                            b = m;
                        }
                    }
                    let peak = look(a)?.0;
                    if (peak >= 0.0) != (last.0 >= 0.0) {
                        push(w[0], last.0, a, peak)?;
                        push(a, peak, w[1], next.0)?;
                    }
                }
                last = next;
            }
        }
        out.sort_by(|a, b| a.v.total_cmp(&b.v));
        Ok(out)
    }

    /// Whether a point of the face's surface lies in the face. Points within
    /// `tol` of the boundary are an error.
    pub(crate) fn face_contains(&self, f: &Face, p: &P, tol: f64) -> Result<bool> {
        let coedges: Vec<Coedge> = f.loops.iter().flatten().copied().collect();
        for c in &coedges {
            if self.is_near_edge(&self.edges[c.edge], p, tol)? {
                return Err(Error::Touching {
                    what: "a point meets an edge",
                    at: *p,
                });
            }
        }
        let s = &self.surfaces[f.surface].shape;
        let q = s.project(p);
        let below = self.rungs(s, f.sense, &coedges, q.u)?;
        let sum: f64 = below.iter().filter(|r| r.v < q.v).map(|r| r.up).sum();
        match sum + f.base as u8 as f64 {
            0.0 => Ok(false),
            1.0 => Ok(true),
            _ => Err(Error::Inconsistent("face boundary does not nest")),
        }
    }

    /// Whether `p` is inside. Points on the boundary are an error.
    pub fn contains(&self, p: &P, tol: f64) -> Result<bool> {
        if !self.bounds.touches_ball(p, tol) {
            return Ok(false);
        }
        for f in &self.faces {
            let near = self.surfaces[f.surface].shape.project(p).distance.abs() <= tol;
            if near && f.bounds.touches_ball(p, tol) && self.face_contains(f, p, tol)? {
                return Err(Error::Touching {
                    what: "a point meets a face",
                    at: *p,
                });
            }
        }
        let size = self.bounds.diagonal();
        let length = size + dist(p, &self.bounds.center());
        // Directions with no special relation to common part axes.
        let mut state = 0.5_f64;
        let mut next = || {
            state = (state + 0.618_033_988_749_894_9).fract();
            2.0 * state - 1.0
        };
        for _ in 0..12 {
            let dir = unit(&[next(), next() + 0.013, next() - 0.007]);
            if let Some(answer) = self.probe(&Line { from: *p, dir }, length, tol)? {
                return Ok(answer);
            }
        }
        Err(Error::Touching {
            what: "no clean probe direction",
            at: *p,
        })
    }

    /// Count exits along one ray. `None` if the ray is not decisive.
    fn probe(&self, ray: &Line, length: f64, tol: f64) -> Result<Option<bool>> {
        let mut first: Option<(f64, bool)> = None;
        let mut count = 0;
        for f in &self.faces {
            let s = &self.surfaces[f.surface].shape;
            for h in crossings(ray, (0.0, length), s, &f.bounds, length)? {
                match self.face_contains(f, &h.at.p, tol) {
                    Ok(false) => continue,
                    Ok(true) if h.clean => {}
                    Ok(true) | Err(Error::Touching { .. }) => return Ok(None),
                    Err(e) => return Err(e),
                }
                count += 1;
                let leaving = f.sense * dot(&ray.dir, &s.project(&h.at.p).normal) > 0.0;
                if first.is_none_or(|(t, _)| h.t < t) {
                    first = Some((h.t, leaving));
                }
            }
        }
        let inside = count % 2 == 1;
        Ok((first.is_some_and(|(_, leaving)| leaving) == inside).then_some(inside))
    }

    /// Rotate about a unit `axis` through the world origin, then translate.
    pub fn moved(&self, axis: P, angle: Var, by: [Var; 3]) -> Solid {
        let (sin, cos) = angle.sin_cos();
        let k = axis.map(Var::cst);
        let turn = |x: &[Var; 3]| {
            let c = cross(&k, x);
            let cc = cross(&k, &c);
            add(
                x,
                &add(
                    &scale(&c, &sin),
                    &scale(&cc, &(Var::cst(1.0) - cos.clone())),
                ),
            )
        };
        let spin = |p: &P| turn(&p.map(Var::cst)).map(|v| v.v);
        let shift = by.clone().map(|v| v.v);
        let place = |p: &P| add(&spin(p), &shift);
        let enclose = |b: &Bounds| {
            let mut out = Bounds::empty();
            b.corners().iter().for_each(|c| out.include(&place(c), 0.0));
            out
        };
        let mut out = self.clone();
        for s in &mut out.surfaces {
            s.source = Surface {
                kind: s.source.kind,
                origin: add(&turn(&s.source.origin), &by),
                x: turn(&s.source.x),
                y: turn(&s.source.y),
                z: turn(&s.source.z),
                a: s.source.a.clone(),
                b: s.source.b.clone(),
            };
            s.shape = s.source.value();
        }
        out.vertices.iter_mut().for_each(|v| v.p = place(&v.p));
        for e in &mut out.edges {
            let mut c = (*e.curve).clone();
            for n in &mut c.nodes {
                n.p = place(&n.p);
                n.tangent = spin(&n.tangent);
            }
            e.curve = Rc::new(c);
        }
        out.faces
            .iter_mut()
            .for_each(|f| f.bounds = enclose(&f.bounds));
        out.bounds = enclose(&self.bounds);
        out
    }

    /// How a vertex moves with each design parameter.
    pub fn vertex_rate(&self, i: usize) -> Result<Vec<P>> {
        let v = &self.vertices[i];
        let feet = v.on.map(|s| {
            let shape = &self.surfaces[s].shape;
            let q = shape.project(&v.p);
            (q.normal, self.normal_rate(s, q.u, q.v, &q.normal))
        });
        let n = feet.iter().map(|f| f.1.len()).max().unwrap();
        (0..n)
            .map(|k| {
                let rhs = std::array::from_fn(|i| feet[i].1.get(k).copied().unwrap_or(0.0));
                solve3(&[feet[0].0, feet[1].0, feet[2].0], rhs).ok_or(Error::Touching {
                    what: "surfaces do not fix a vertex",
                    at: v.p,
                })
            })
            .collect()
    }

    fn normal_rate(&self, s: usize, u: f64, v: f64, n: &P) -> Vec<f64> {
        let rec = &self.surfaces[s];
        let m = rec.shape.motion(u, v);
        let mut out = Vec::new();
        for (p, dp) in rec.source.params().iter().zip(&m.dp) {
            out.resize(out.len().max(p.d.len()), 0.0);
            let w = dot(n, dp);
            p.d.iter().zip(&mut out).for_each(|(d, o)| *o += w * d);
        }
        out
    }

    /// `V - E + F` corrected for holes in faces: 2 per outer shell, less 2 per
    /// through hole. Closed edges have no vertex and do not count.
    pub fn euler(&self) -> i64 {
        let open = self.edges.iter().filter(|e| e.ends.is_some()).count() as i64;
        let faces: i64 = self.faces.iter().map(|f| 2 - f.loops.len() as i64).sum();
        self.vertices.len() as i64 - open + faces
    }

    /// Check that the parts fit together into a closed surface.
    pub fn check(&self) -> Result<()> {
        let size = self.bounds.diagonal();
        let mut uses = vec![[0; 2]; self.edges.len()];
        for f in &self.faces {
            for l in &f.loops {
                for (i, c) in l.iter().enumerate() {
                    let e = &self.edges[c.edge];
                    uses[c.edge][c.forward as usize] += 1;
                    if !e.on.contains(&f.surface) {
                        return Err(Error::Inconsistent("edge does not lie on its face"));
                    }
                    let next = l[(i + 1) % l.len()];
                    let end = e.ends.map(|v| v[c.forward as usize]);
                    let start = self.edges[next.edge]
                        .ends
                        .map(|v| v[!next.forward as usize]);
                    if end != start || (end.is_none() && l.len() != 1) {
                        return Err(Error::Inconsistent("loop is not connected"));
                    }
                }
            }
        }
        if uses.iter().any(|u| *u != [1, 1]) {
            return Err(Error::Inconsistent("edge is not shared by two faces"));
        }
        for e in &self.edges {
            let (a, b) = (self.sample(e, e.range.0)?.p, self.sample(e, e.range.1)?.p);
            let ends = e.ends.map_or([a, a], |v| v.map(|i| self.vertices[i].p));
            if dist(&a, &ends[0]).max(dist(&b, &ends[1])) > 1e-9 * size {
                return Err(Error::Inconsistent("edge misses its vertex"));
            }
        }
        for v in &self.vertices {
            let off = |s: &usize| self.surfaces[*s].shape.project(&v.p).distance.abs();
            if v.on.iter().map(off).any(|d| d > 1e-9 * size) {
                return Err(Error::Inconsistent("vertex misses its surface"));
            }
        }
        Ok(())
    }

    /// A box around a planar face, from its edges.
    pub(crate) fn edge_bounds(&self, loops: &[Vec<Coedge>]) -> Bounds {
        let mut out = Bounds::empty();
        for c in loops.iter().flatten() {
            let nodes = &self.edges[c.edge].curve.nodes;
            for w in nodes.windows(2) {
                // The bulge of a span is well below a tenth of its chord.
                let bulge = if nodes.len() == 2 {
                    0.0
                } else {
                    0.1 * dist(&w[0].p, &w[1].p)
                };
                w.iter().for_each(|n| out.include(&n.p, bulge));
            }
        }
        out
    }

    /// The name of an edge: the two surfaces that define it.
    pub fn edge_name(&self, i: usize) -> String {
        let mut n = self.edges[i].on.map(|s| self.surfaces[s].name.as_str());
        n.sort();
        n.join(" & ")
    }

    pub(crate) fn outward(&self, f: &Face, p: &P) -> P {
        let n = self.surfaces[f.surface].shape.project(p).normal;
        scale(&n, &f.sense)
    }

    /// Which way to walk an edge so that `inner` is on the left.
    pub(crate) fn walk(&self, e: &Edge, normal: &P, inner: &P) -> Result<bool> {
        let x = self.sample(e, e.range.0)?;
        Ok(dot(&cross(normal, &x.tangent), &sub(inner, &x.p)) > 0.0)
    }
}
