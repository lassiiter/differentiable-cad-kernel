//! Offsets of a solid's faces, and shells made with them.
//!
//! Every face moves along its normal, edges and corners follow to where the
//! moved faces meet, and the pieces keep their neighbours. An offset that
//! would remove a piece is refused.

use crate::blend::through;
use crate::boolean::{boolean, compact, Op};
use crate::curve::{meet, settle, Curve};
use crate::error::{Error, Result};
use crate::primitive::CURVE_TOL;
use crate::scalar::Var;
use crate::solid::{Coedge, Edge, Face, Place, Solid, SurfaceRecord, Tolerance, Vertex};
use crate::spline::Grid;
use crate::surface::{Kind, Surface};
use crate::vec3::{along, cross, dist, dot, sub, Bounds, P, V3};
use std::sync::Arc;

/// Degree of an offset freeform surface.
const DEGREE: usize = 7;

fn refuse<T>(what: &'static str, at: P) -> Result<T> {
    Err(Error::Touching { what, at })
}

/// A point of a surface moved along its normal, with exact derivatives.
fn moved(s: &SurfaceRecord, u: f64, v: f64, by: &Var) -> V3<Var> {
    let m = s.shape.motion(u, v);
    let n = s.shape.normal_motion(u, v);
    let mut rates = vec![[0.0; 3]; by.d.len()];
    let mut lengthen = |n: usize| rates.resize(rates.len().max(n), [0.0; 3]);
    m.rates
        .iter()
        .for_each(|r| lengthen(s.source.param(r.param).d.len()));
    for r in &m.rates {
        for (k, w) in s.source.param(r.param).d.iter().enumerate() {
            rates[k] = along(&rates[k], *w, &r.p);
        }
    }
    for (p, r) in &n.rates {
        for (k, w) in s.source.param(*p).d.iter().enumerate() {
            rates[k] = along(&rates[k], *w * by.v, r);
        }
    }
    for (rate, w) in rates.iter_mut().zip(&by.d) {
        *rate = along(rate, *w, &n.n);
    }
    let p = along(&m.p, by.v, &n.n);
    std::array::from_fn(|i| Var {
        v: p[i],
        d: rates.iter().map(|r| r[i]).collect(),
    })
}

/// A surface moved along its normal, which freeform ones follow to about
/// eleven digits.
fn lifted(s: &SurfaceRecord, by: &Var, size: f64) -> Result<Surface<Var>> {
    let Some(net) = &s.shape.net else {
        return s.source.offset(by);
    };
    let old = &net.grid;
    let mut knots = [0, 1].map(|k| {
        // Edges may move out over the margin, so that is followed too.
        let (lo, hi) = old.reach(k);
        let closed = k == 0 && old.closed;
        let mut out = vec![(lo, 1)];
        let kinks = old.kinks(k).into_iter();
        // The normal has one derivative less than the surface.
        let inner = kinks.map(|(t, same)| (t, (DEGREE + 1 - same).min(DEGREE)));
        for (t, repeats) in inner.filter(|x| x.0 > lo).chain([(hi, 1)]) {
            let from = out.last().unwrap().0;
            let share = (t - from) / (hi - lo);
            let parts = (share * if closed { 16.0 } else { 2.0 }).ceil();
            for i in 1..parts as usize {
                out.push((from + (t - from) * i as f64 / parts, 1));
            }
            out.push((t, repeats));
        }
        out
    });
    if old.closed {
        // A kink where the surface closes stays there.
        let start = old.kinks(0).into_iter().find(|x| x.0 == knots[0][0].0);
        knots[0][0].1 = start.map_or(1, |x| (DEGREE + 1 - x.1).min(DEGREE));
    }
    loop {
        let mut grid = Grid::between([DEGREE; 2], [&knots[0], &knots[1]], old.closed);
        // The old margin is part of this surface. A polynomial means nothing far
        // outside the strip that it was fitted in, so add only a little.
        let strip = |k: usize| {
            let (n, all) = (knots[k].len(), &knots[k]);
            let ends = (all[1].0 - all[0].0).min(all[n - 1].0 - all[n - 2].0);
            0.1 * ends / (all[n - 1].0 - all[0].0)
        };
        grid.margin = if old.closed {
            strip(1)
        } else {
            strip(0).min(strip(1))
        };
        let samples: Vec<Vec<V3<Var>>> = grid
            .nodes(1)
            .iter()
            .map(|v| {
                let at = |u: &f64| moved(s, *u, *v, by);
                grid.nodes(0).iter().map(at).collect()
            })
            .collect();
        let out = through(grid, &samples);
        let fitted = out.net.as_ref().unwrap();
        let off = |u: f64, v: f64| {
            let sum = |sum: P, (i, w): (usize, [f64; 3])| {
                along(&sum, w[0], &fitted.poles[i].clone().map(|x| x.v))
            };
            let p = fitted.grid.weights(u, v).into_iter().fold([0.0; 3], sum);
            let m = s.shape.motion(u, v);
            dist(&p, &along(&m.p, by.v, &s.shape.normal_motion(u, v).n))
        };
        // Halve the strips in which the fit is poor. On a line through nodes of the other
        // direction only the fit in this direction counts.
        let nodes = [0, 1].map(|k| fitted.grid.nodes(k));
        let mut worst: f64 = 0.0;
        let mut next = knots.clone();
        let poor = |k: usize, w: &[(f64, usize)], on_nodes: bool| -> f64 {
            let mut far: f64 = 0.0;
            for x in knots[1 - k].windows(2) {
                let mut other = x[0].0 + 0.41 * (x[1].0 - x[0].0);
                if on_nodes {
                    let away = |t: &f64| (t - other).abs();
                    let near = nodes[1 - k]
                        .iter()
                        .min_by(|a, b| away(a).total_cmp(&away(b)));
                    other = near.copied().unwrap_or(other);
                }
                for share in [0.23, 0.5, 0.77] {
                    let t = w[0].0 + share * (w[1].0 - w[0].0);
                    far = far.max(if k == 0 { off(t, other) } else { off(other, t) });
                }
            }
            far
        };
        for on_nodes in [true, false] {
            for k in 0..2 {
                next[k] = vec![knots[k][0]];
                for w in knots[k].windows(2) {
                    worst = worst.max(poor(k, w, false));
                    if poor(k, w, on_nodes) > 0.5e-11 * size {
                        next[k].push((0.5 * (w[0].0 + w[1].0), 1));
                    }
                    next[k].push(w[1]);
                }
            }
            if next != knots {
                break;
            }
        }
        if worst <= 1e-11 * size {
            return Ok(out);
        }
        if next[0].len() * next[1].len() > 2500 {
            if worst < 1e-9 * size {
                return Ok(out);
            }
            let at = s.shape.point(knots[0][0].0, knots[1][0].0);
            return refuse("a freeform face bends too sharply for this offset", at);
        }
        knots = next;
    }
}

/// The new surface for an old one, beside some faces and near a point.
type Follow<'a> = &'a dyn Fn(usize, &[usize], P) -> Result<usize>;

impl Solid {
    /// The solid with its faces moved outwards by the distances `by`, one for
    /// each face. Negative distances move them inwards.
    pub fn offset(&self, feature: &str, by: &[Var]) -> Result<Solid> {
        if by.len() != self.faces.len() {
            return Err(Error::InvalidInput("an offset needs a distance per face"));
        }
        let _fit = crate::fit::at_least(self.fit);
        let size = self.bounds.diagonal();
        let tol = CURVE_TOL * size;
        for e in &self.edges {
            let sides: Vec<&Var> = (self.faces.iter().zip(by))
                .filter(|(f, _)| e.between.contains(&f.surface))
                .map(|x| x.1)
                .collect();
            // Smoothly joined faces lie on a third surface to define the edge.
            let same = |b: &&Var| b.v == sides[0].v && b.d == sides[0].d;
            if e.on != e.between && !sides.iter().all(same) {
                let at = self.sample(e, e.range.0)?.p;
                return refuse("a face can only be opened at sharp edges", at);
            }
            // That surface stays. The edge only stays on it if the faces are tangent all along.
            for k in [0.0, 0.17, 0.39, 0.61, 0.83, 1.0] {
                let x = self.sample(e, e.range.0 + k * (e.range.1 - e.range.0))?;
                let [m, n] = e
                    .between
                    .map(|s| self.surfaces[s].shape.project(&x.p).normal);
                if e.on != e.between && dot(&cross(&m, &n), &x.tangent).abs() > 1e-6 {
                    let what = "walls that are tangent on only part of their edge cannot be offset";
                    return refuse(what, x.p);
                }
            }
        }
        let mut out = self.clone();
        out.history = None;
        // Moved surfaces, by the old one and the distance. Those that only
        // help to define an edge stand square to its faces and stay.
        let mut made: Vec<(usize, Var, usize)> = Vec::new();
        let mut moves = Vec::new();
        for (f, by) in self.faces.iter().zip(by) {
            let lift = by.clone() * Var::from(f.sense);
            let same =
                |m: &&(usize, Var, usize)| m.0 == f.surface && m.1.v == lift.v && m.1.d == lift.d;
            let id = match made.iter().find(same) {
                Some(m) => m.2,
                None => {
                    let old = &self.surfaces[f.surface];
                    let source = lifted(old, &lift, size)?;
                    out.surfaces.push(SurfaceRecord {
                        shape: source.value(),
                        source,
                        name: format!("{feature}/{}", old.name),
                    });
                    made.push((f.surface, lift, out.surfaces.len() - 1));
                    out.surfaces.len() - 1
                }
            };
            moves.push(id);
        }
        // The faces beside each edge: first the one to its left.
        let mut beside = vec![[usize::MAX; 2]; self.edges.len()];
        for (i, f) in self.faces.iter().enumerate() {
            for c in f.loops.iter().flatten() {
                beside[c.edge][!c.forward as usize] = i;
            }
        }
        let is_face = |s: usize| self.faces.iter().any(|f| f.surface == s);
        // Where a surface used by some faces goes.
        let follow = |s: usize, faces: &[usize], at: P| -> Result<usize> {
            let mut to = faces
                .iter()
                .filter(|f| self.faces[**f].surface == s)
                .map(|f| moves[*f]);
            match to.next() {
                Some(id) if to.all(|x| x == id) => Ok(id),
                Some(_) => refuse("faces that touch move by different distances", at),
                None if is_face(s) => refuse("an edge depends on a face it does not touch", at),
                None => Ok(s),
            }
        };
        let mut around: Vec<Vec<usize>> = vec![vec![]; self.vertices.len()];
        for (e, faces) in self.edges.iter().zip(&beside) {
            for v in e.ends.into_iter().flatten() {
                around[v].extend(faces);
            }
        }
        out.vertices.clear();
        for (v, faces) in self.vertices.iter().zip(&around) {
            let on =
                v.on.iter()
                    .map(|s| follow(*s, faces, v.p))
                    .collect::<Result<Vec<_>>>()?;
            let shape = |k: usize| &out.surfaces[on[k]].shape;
            let p = meet([shape(0), shape(1), shape(2)], v.p)?;
            if (3..on.len()).any(|k| shape(k).project(&p).distance.abs() > 1e-8 * size) {
                let what = "a corner where more than three faces meet cannot be offset";
                return refuse(what, v.p);
            }
            out.vertices.push(Vertex { p, on });
        }
        out.edges.clear();
        for (e, faces) in self.edges.iter().zip(&beside) {
            let new = self.moved_edge(&out, e, *faces, &moves, tol, &follow)?;
            out.edges.push(new);
        }
        let widest = by.iter().map(|b| b.v.abs()).fold(0.0, f64::max);
        out.bounds = Bounds::empty();
        for (i, f) in self.faces.iter().enumerate() {
            let mut bounds = Bounds::empty();
            bounds.include(&f.bounds.lo, 1.01 * widest);
            bounds.include(&f.bounds.hi, 1.01 * widest);
            let mut new = Face {
                surface: moves[i],
                bounds: bounds.union(&out.edge_bounds(&f.loops)),
                outline: Default::default(),
                ..f.clone()
            };
            new.base = out.base_of(&new)?;
            out.bounds = out.bounds.union(&new.bounds);
            out.faces[i] = new;
        }
        compact(&mut out);
        out.clear_poles()?;
        out.check()?;
        out.check_apart()?;
        Ok(out)
    }

    fn moved_edge(
        &self,
        out: &Solid,
        e: &Edge,
        faces: [usize; 2],
        moves: &[usize],
        tol: f64,
        follow: Follow,
    ) -> Result<Edge> {
        let middle = self.sample(e, 0.5 * (e.range.0 + e.range.1))?;
        let gone = || Error::Touching {
            what: "an offset removes an edge",
            at: middle.p,
        };
        let [x, y] = e.on.map(|s| follow(s, &faces, middle.p));
        let on = [x?, y?];
        let first = self.faces[faces[0]].surface == e.between[0];
        let between = [!first as usize, first as usize].map(|k| moves[faces[k]]);
        let [a, b] = on.map(|s| &out.surfaces[s].shape);
        let corners = e.ends.map(|v| v.map(|v| out.vertices[v].p));
        let edge = |curve: Curve, range| Edge {
            on,
            between,
            curve: Arc::new(curve),
            range,
            ends: e.ends,
        };
        if let (Kind::Plane, Kind::Plane, Some([p, q])) = (a.kind, b.kind, corners) {
            let way = sub(&q, &p);
            if dot(&way, &middle.tangent) <= 1e-7 * self.bounds.diagonal() {
                return Err(gone());
            }
            let line = Curve::line(a, b, p, q);
            let range = (0.0, line.length());
            return Ok(edge(line, range));
        }
        let seed = settle(a, b, middle.p, &middle.p, &middle.tangent).ok_or_else(gone)?;
        let mut room = self.edge_bounds(&[vec![Coedge {
            edge: self.edges.iter().position(|x| std::ptr::eq(x, e)).unwrap(),
            forward: true,
        }]]);
        let shift = dist(&seed, &middle.p);
        let own = room;
        for p in corners.iter().flatten().chain([&seed, &own.lo, &own.hi]) {
            room.include(p, 0.05 * own.diagonal() + 1.5 * shift);
        }
        let mut curve = Curve::trace(a, b, seed, &room, tol)?;
        if e.ends.is_none() && !curve.closed {
            return Err(gone());
        }
        let place = |curve: &Curve, p: &P| -> Result<f64> {
            let near = curve.nearest(a, b, p, 1e-6 * self.bounds.diagonal())?;
            Ok(near.ok_or_else(gone)?.0)
        };
        let at = place(&curve, &seed)?;
        if dot(&curve.eval(a, b, at)?.tangent, &middle.tangent) < 0.0 {
            curve = curve.reversed();
        }
        let whole = curve.length();
        let range = match corners {
            None => (0.0, whole),
            Some([p, q]) => {
                let (from, at) = (place(&curve, &p)?, place(&curve, &seed)?);
                let mut to = place(&curve, &q)?;
                // The middle of the edge tells which way round it goes.
                let mut mid = at;
                if curve.closed {
                    mid = from + (at - from).rem_euclid(whole);
                    to = from + (to - from).rem_euclid(whole);
                }
                if !(from < mid && mid < to) {
                    return Err(gone());
                }
                (from, to)
            }
        };
        Ok(edge(curve, range))
    }

    /// Hollow the solid out, leaving walls of this thickness inside its
    /// faces. Faces listed as open are removed.
    pub fn shelled(&self, feature: &str, thickness: &Var, open: &[usize]) -> Result<Solid> {
        if !(thickness.v.is_finite() && thickness.v > 0.0) {
            return Err(Error::InvalidInput("a shell needs a positive thickness"));
        }
        if open.iter().any(|f| *f >= self.faces.len()) {
            return Err(Error::InvalidInput("there is no such face"));
        }
        // The hollow reaches out through open faces, so that it cuts them
        // cleanly.
        let by: Vec<Var> = (0..self.faces.len())
            .map(|i| match open.contains(&i) {
                true => Var::from(0.5 * thickness.v),
                false => -thickness.clone(),
            })
            .collect();
        let hollow = self.offset(feature, &by)?;
        boolean(self, &hollow, Op::Difference)
    }

    /// The face nearest to a point, among those whose outward normal there
    /// leans less than about 45 degrees from `facing`.
    pub fn face_near(&self, p: &P, facing: Option<&P>) -> Result<usize> {
        let mut near = Vec::new();
        for (i, f) in self.faces.iter().enumerate() {
            if facing.is_none_or(|n| dot(&self.outward(f, p), n) >= 0.7) {
                near.push((self.distance_to_face(i, p)?, i));
            }
        }
        self.nearest(near, "two faces are equally near to the point")
    }

    fn distance_to_face(&self, i: usize, p: &P) -> Result<f64> {
        let f = &self.faces[i];
        let foot = self.surfaces[f.surface].shape.project(p);
        let q = along(p, -foot.distance, &foot.normal);
        let _fit = crate::fit::at_least(self.fit);
        let tol = Tolerance::for_size(self.bounds.diagonal());
        let mut best = f64::INFINITY;
        if self.place_on_face(i, &q, tol)? != Place::Outside {
            best = foot.distance.abs();
        }
        for c in f.loops.iter().flatten() {
            best = best.min(self.distance_to_edge(c.edge, p)?);
        }
        Ok(best)
    }
}
