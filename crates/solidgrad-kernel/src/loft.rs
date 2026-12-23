//! Solids whose walls are ruled between sections.

use crate::curve::Curve;
use crate::error::{Error, Result};
use crate::intersect::{crossings, Bound};
use crate::primitive::{face, record};
use crate::scalar::Var;
use crate::sketch::{check_rings, direction, Frame, Ring, Side};
use crate::solid::{Coedge, Edge, Place, Solid, Tolerance, Vertex};
use crate::spline::Grid;
use crate::surface::{Kind, Surface, IDENTITY};
use crate::vec3::{add, along, cross, dist, dot, norm, scale, sub, unit, Bounds, P, V3};
use std::sync::Arc;

/// Walls that meet at a smaller sine than this need a plane across their edge.
const SMOOTH: f64 = 1e-3;

fn value(p: &V3<Var>) -> P {
    p.clone().map(|v| v.v)
}

fn plane(origin: V3<Var>, x: V3<Var>, z: V3<Var>) -> Surface<Var> {
    Surface {
        kind: Kind::Plane,
        origin,
        y: cross(&z, &x),
        x,
        z,
        a: 0.0.into(),
        b: 0.0.into(),
        cut: 0.0,
        home: 0.0,
        tilt: IDENTITY,
        c: 0.0.into(),
        span: None,
        net: None,
    }
}

/// Twice the area vector of a closed polygon.
fn area_vector(ring: &[V3<Var>]) -> P {
    let p: Vec<P> = ring.iter().map(value).collect();
    p.windows(2).fold([0.0; 3], |sum, w| {
        add(&sum, &cross(&sub(&w[0], &p[0]), &sub(&w[1], &p[0])))
    })
}

/// The ruled wall over corners `[p, q, q above, p above]`, with its normal
/// pointing out when `p` to `q` runs counter-clockwise. A plane is used only if
/// the wall also stays flat as the parameters change.
fn wall(c: [&V3<Var>; 4], size: f64) -> Result<Surface<Var>> {
    let [p, q, r, s] = c;
    let x = direction(&sub(q, p))?;
    let rise = add(&sub(s, p), &sub(r, q));
    let z = cross(&x, &rise);
    if norm(&value(&z)) < 1e-9 * size {
        return Err(Error::InvalidInput("a loft wall has no area"));
    }
    let z = direction(&z)?;
    let flat = [r, s].iter().all(|c| {
        let off = dot(&sub(c, p), &z);
        off.v.abs() < 1e-12 * size && off.d.iter().all(|d| d.abs() < 1e-11 * (1.0 + size))
    });
    if flat {
        return Ok(plane(p.clone(), x, z));
    }
    let grid = Grid::uniform([1, 1], [2, 2]);
    let poles = vec![p.clone(), q.clone(), s.clone(), r.clone()];
    Ok(Surface::spline(Arc::new(grid), poles))
}

struct Builder {
    out: Solid,
    feature: String,
}

impl Builder {
    fn surface(&mut self, role: &str, s: Surface<Var>) -> usize {
        self.out.surfaces.push(record(&self.feature, role, s));
        self.out.surfaces.len() - 1
    }

    /// Add the straight edge between two corners of the walls `between`.
    /// `across` is a plane through the edge for walls that are nearly tangent.
    fn edge(
        &mut self,
        between: [usize; 2],
        ends: [usize; 2],
        across: impl FnOnce(&mut Self) -> Result<usize>,
    ) -> Result<()> {
        let [p, q] = ends.map(|v| self.out.vertices[v].p);
        // The walls can also pass through tangency somewhere along the edge.
        let (mut least, mut most) = (f64::INFINITY, f64::NEG_INFINITY);
        for k in 0..=8 {
            let at = along(&p, k as f64 / 8.0, &sub(&q, &p));
            let [m, n] = between.map(|s| self.out.surfaces[s].shape.project(&at).normal);
            let sine = dot(&cross(&m, &n), &unit(&sub(&q, &p)));
            (least, most) = (least.min(sine), most.max(sine));
        }
        let on = if least < SMOOTH && most > -SMOOTH {
            [between[0], across(self)?]
        } else {
            between
        };
        let [a, b] = on.map(|s| &self.out.surfaces[s].shape);
        let curve = Curve::line(a, b, p, q);
        for (v, s) in ends.iter().flat_map(|v| on.map(|s| (*v, s))) {
            let known = &mut self.out.vertices[v].on;
            if !known.contains(&s) {
                known.push(s);
            }
        }
        self.out.edges.push(Edge {
            on,
            between,
            range: (0.0, curve.length()),
            curve: Arc::new(curve),
            ends: Some(ends),
        });
        Ok(())
    }
}

/// Join sections with equally many corners by ruled walls. A `closed` loft
/// returns to its first section and has no flat ends.
pub fn loft(feature: &str, sections: &[(Frame, Vec<Side>)], closed: bool) -> Result<Solid> {
    let least = if closed { 3 } else { 2 };
    if sections.len() < least {
        return Err(Error::InvalidInput("a loft needs more sections"));
    }
    let n = sections[0].1.len();
    if n < 3 || sections.iter().any(|s| s.1.len() != n) {
        let what = "loft sections need equally many corners, at least three";
        return Err(Error::InvalidInput(what));
    }
    if sections.iter().flat_map(|s| &s.1).any(|s| s.arc.is_some()) {
        return Err(Error::InvalidInput(
            "a loft section can only have straight sides",
        ));
    }
    let mut frames = Vec::new();
    let _fit = crate::fit::at_least(crate::fit::FINEST);
    let mut rings: Vec<Vec<V3<Var>>> = Vec::new();
    for (frame, sides) in sections {
        let frame = frame.square()?;
        let reach = |s: &Side| s.start[0].v.abs().max(s.start[1].v.abs());
        let extent = sides.iter().map(reach).fold(0.0, f64::max);
        let ring = Ring::new(sides.clone(), extent)?;
        check_rings(&[ring], extent)?;
        rings.push(sides.iter().map(|s| frame.place(&s.start)).collect());
        frames.push(frame);
    }
    // Walk every section so that its corners turn left seen from the next one.
    let step = (0..n).fold([0.0; 3], |sum, i| {
        add(&sum, &sub(&value(&rings[1][i]), &value(&rings[0][i])))
    });
    let turned = dot(&area_vector(&rings[0]), &step) < 0.0;
    if turned {
        rings.iter_mut().for_each(|r| r.reverse());
    }
    let mut bounds = Bounds::empty();
    rings
        .iter()
        .flatten()
        .for_each(|p| bounds.include(&value(p), 0.0));
    let size = bounds.diagonal();

    let layers = if closed { rings.len() } else { rings.len() - 1 };
    let mut b = Builder {
        out: Solid {
            surfaces: vec![],
            vertices: vec![],
            edges: vec![],
            faces: vec![],
            bounds,
            kinks: vec![],
            history: None,
            fit: crate::fit::now(),
        },
        feature: feature.into(),
    };
    let section = |i: usize| -> Surface<Var> {
        let f = &frames[i];
        let up = cross(&f.x, &f.y);
        let way = dot(&value(&up), &area_vector(&rings[i])).signum();
        // The first end faces back, the last one forward.
        let way = if i == 0 && !closed { -way } else { way };
        plane(f.origin.clone(), f.x.clone(), scale(&up, &way.into()))
    };
    if !closed {
        b.surface("start", section(0));
        b.surface("end", section(rings.len() - 1));
    }
    let walls = b.out.surfaces.len();
    for l in 0..layers {
        let (low, high) = (&rings[l], &rings[(l + 1) % rings.len()]);
        for i in 0..n {
            let j = (i + 1) % n;
            // Names follow the corners as they were given.
            let given = if turned { (2 * n - 2 - i) % n } else { i };
            let role = if layers == 1 {
                format!("side{given}")
            } else {
                format!("layer{l}-side{given}")
            };
            b.surface(&role, wall([&low[i], &low[j], &high[j], &high[i]], size)?);
        }
    }
    for p in rings.iter().flatten() {
        b.out.vertices.push(Vertex {
            p: value(p),
            on: vec![],
        });
    }
    let corner = |l: usize, i: usize| (l % rings.len()) * n + i % n;
    // Edges along the sections come first, then those between them.
    for l in 0..rings.len() {
        let above = (closed || l < layers).then_some(walls + l * n);
        let below = match l {
            0 => closed.then_some(walls + (layers - 1) * n),
            _ => Some(walls + (l - 1) * n),
        };
        let mut shared = None;
        for i in 0..n {
            let end = if l == 0 { 0 } else { 1 };
            let between = [above.map_or(end, |w| w + i), below.map_or(end, |w| w + i)];
            b.edge(between, [corner(l, i), corner(l, i + 1)], |b| {
                Ok(*shared.get_or_insert_with(|| b.surface(&format!("section{l}"), section(l))))
            })?;
        }
    }
    let uprights = b.out.edges.len();
    for l in 0..layers {
        for i in 0..n {
            let (before, after) = (walls + l * n + (i + n - 1) % n, walls + l * n + i);
            let (p, q) = (&rings[l][i], &rings[(l + 1) % rings.len()][i]);
            let side = sub(&value(&rings[l][(i + 1) % n]), &value(p));
            b.edge([after, before], [corner(l, i), corner(l + 1, i)], |b| {
                let d = direction(&sub(q, p))?;
                let side = unit(&side).map(Var::from);
                let z = sub(&side, &scale(&d, &dot(&side, &d)));
                let across = plane(p.clone(), d, direction(&z)?);
                Ok(b.surface(&format!("layer{l}-corner{i}"), across))
            })?;
        }
    }
    let go = |edge: usize, forward: bool| Coedge { edge, forward };
    let mut out = b.out;
    if !closed {
        let last = (rings.len() - 1) * n;
        let ends = [
            (0..n).rev().map(|i| go(i, false)).collect::<Vec<_>>(),
            (0..n).map(|i| go(last + i, true)).collect(),
        ];
        for (s, ring) in ends.into_iter().enumerate() {
            let loops = vec![ring];
            let bounds = out.edge_bounds(&loops);
            out.faces.push(face(s, loops, bounds));
        }
    }
    for l in 0..layers {
        for i in 0..n {
            let up = |i: usize| uprights + l * n + i % n;
            let loops = vec![vec![
                go(corner(l, i), true),
                go(up(i + 1), true),
                go(corner(l + 1, i), false),
                go(up(i), false),
            ]];
            // A ruled wall lies between its corners.
            let bounds = out.edge_bounds(&loops);
            out.faces.push(face(walls + l * n + i, loops, bounds));
        }
    }
    out.check()?;
    out.check_apart()?;
    Ok(out)
}

impl Solid {
    /// Check that no edge runs into a face it does not border.
    pub(crate) fn check_apart(&self) -> Result<()> {
        let size = self.bounds.diagonal();
        let tol = Tolerance::for_size(size);
        for e in &self.edges {
            let (curve, a, b) = self.bound(e);
            let path = Bound {
                curve: &curve,
                a,
                b,
            };
            for (i, f) in self.faces.iter().enumerate() {
                if e.between.contains(&f.surface) || e.on.contains(&f.surface) {
                    continue;
                }
                let s = &self.surfaces[f.surface].shape;
                for hit in crossings(&path, e.range, s, &f.bounds, size)? {
                    // An edge may end at a corner of the face, and may leave
                    // it there so flatly that the crossing is found late.
                    let mut shared = false;
                    for (k, v) in e.ends.into_iter().flatten().enumerate() {
                        let uses =
                            |c: &Coedge| self.edges[c.edge].ends.is_some_and(|w| w.contains(&v));
                        if shared || !f.loops.iter().flatten().any(uses) {
                            continue;
                        }
                        let end = [e.range.0, e.range.1][k];
                        let near = dist(&self.vertices[v].p, &hit.at.p) < 1e-5 * size;
                        let mut flat = true;
                        for part in [0.25, 0.5, 0.75, 1.0] {
                            let p = self.sample(e, end + part * (hit.t - end))?.p;
                            flat &= s.project(&p).distance.abs() <= tol.clear;
                        }
                        shared = near || flat;
                    }
                    for v in e.ends.into_iter().flatten() {
                        shared = shared
                            || (dist(&self.vertices[v].p, &hit.at.p) < tol.on
                                && self.stays_beside(v, s, tol)?);
                    }
                    if !shared && self.place_on_face(i, &hit.at.p, tol)? != Place::Outside {
                        return Err(Error::InvalidInput("the walls of a solid cross"));
                    }
                }
            }
        }
        Ok(())
    }

    /// Whether all the edges at a vertex on `s` leave it to the same side, so that the
    /// corner only touches `s`.
    fn stays_beside(&self, vertex: usize, s: &Surface<f64>, tol: Tolerance) -> Result<bool> {
        let (mut above, mut below) = (false, false);
        for e in &self.edges {
            for (k, v) in e.ends.into_iter().flatten().enumerate() {
                if v != vertex {
                    continue;
                }
                let (start, end) = ([e.range.0, e.range.1][k], [e.range.1, e.range.0][k]);
                let mut side = 0.0;
                for part in [0.02, 0.1, 0.3, 0.6] {
                    let p = self.sample(e, start + part * (end - start))?.p;
                    side = s.project(&p).distance;
                    if side.abs() > tol.clear {
                        break;
                    }
                }
                if side.abs() <= tol.clear {
                    return Ok(false);
                }
                above |= side > 0.0;
                below |= side < 0.0;
            }
        }
        Ok(above != below)
    }
}
