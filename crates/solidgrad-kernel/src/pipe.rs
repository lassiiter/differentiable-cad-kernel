//! An outline swept along a path.
//!
//! The solid has one wall for each side of the outline and each stretch of the path.
//! Along lines and arcs a wall is the exact plane, cylinder, cone, torus or ball, as
//! long as the outline does not turn about the path or change its size. Everything
//! else is fitted by a freeform surface. The wall between two stretches ends on the
//! plane of the outline there, which also fixes the edges between smooth walls.

use crate::blend::through;
use crate::boolean::{boolean, close_face, Op};
use crate::curve::Curve;
use crate::error::{Error, Result};
use crate::path::{vanishes, Span, Station, SweepPath, Track, Way};
use crate::primitive::{face, record, CURVE_TOL};
use crate::revolve::{around, revolve};
use crate::scalar::{Real, Var};
use crate::sketch::{check_rings, direction, Frame, Point2, Ring, Shape, Side};
use crate::solid::{Coedge, Edge, Kink, Solid, Vertex};
use crate::spline::Grid;
use crate::strand::Strand;
use crate::surface::{Kind, Placement, Surface, IDENTITY};
use crate::vec3::{add, along, cross, dist, dot, norm, scale, sub, unit, Bounds, P, V3};
use std::cell::RefCell;
use std::collections::HashMap;
use std::f64::consts::TAU;
use std::sync::Arc;

/// Degree of a fitted wall.
const DEGREE: usize = 7;
/// Neighbouring sides that meet at a smaller sine than this are tangent.
const SMOOTH: f64 = 1e-3;
/// The least speed of a point of the outline, as a share of that of the path.
const SLOW: f64 = 1e-3;

/// What happens to the outline on its way.
#[derive(Clone, Debug, Default)]
pub struct Along {
    /// The angle by which it turns about the path, evenly from start to end.
    pub twist: Var,
    /// Its size at shares of the path's length, from `0` to `1` in order. A smooth
    /// function goes through them. Without any the size stays.
    pub sizes: Vec<[Var; 2]>,
}

fn plain(p: &V3<Var>) -> P {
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

/// One side of the outline, from `0` to `1`.
struct Rib {
    from: Point2,
    to: Point2,
    /// Centre, radius, the angle of the start and that of the way to the end.
    arc: Option<(Point2, Var, Var, Var)>,
    spline: Option<Strand<2>>,
    /// Whether it is a whole circle.
    ring: bool,
}

impl Rib {
    fn new(ring: &Ring, i: usize) -> Rib {
        let n = ring.sides.len();
        let (from, to) = (&ring.sides[i].start, &ring.sides[(i + 1) % n].start);
        let arc = ring.sides[i].arc.as_ref().map(|(c, _)| {
            let reach = |p: &Point2| [0, 1].map(|k| p[k].clone() - c[k].clone());
            let ([x, y], [u, v]) = (reach(from), reach(to));
            let radius = (x.clone() * x.clone() + y.clone() * y.clone()).sqrt();
            let start = y.atan2(x);
            let mut sweep = v.atan2(u) - start.clone();
            sweep.v = ring.shapes[i].arc.expect("the side is an arc").3;
            (c.clone(), radius, start, sweep)
        });
        Rib {
            from: from.clone(),
            to: to.clone(),
            ring: n == 1,
            arc,
            spline: ring.sides[i].open_spline(to),
        }
    }

    /// The straight side between two points.
    fn straight(from: Point2, to: Point2) -> Rib {
        Rib {
            from,
            to,
            arc: None,
            spline: None,
            ring: false,
        }
    }

    fn is_straight(&self) -> bool {
        self.arc.is_none() && self.spline.is_none()
    }

    /// Shares of the side between which it bends evenly, each with the number of times
    /// that it is a knot of the wall.
    fn knots(&self) -> Vec<(f64, usize)> {
        if let Some(s) = &self.spline {
            let same = |x: &(f64, usize)| (x.0, (DEGREE + x.1).saturating_sub(s.degree).max(1));
            return s.knots.iter().map(same).collect();
        }
        let sweep = self.arc.as_ref().map_or(0.0, |a| a.3.v.abs());
        let count = (sweep / 0.5).ceil().max(1.0) as usize;
        (0..=count).map(|k| (k as f64 / count as f64, 1)).collect()
    }

    fn at(&self, u: f64) -> Point2 {
        if let Some(s) = &self.spline {
            return s.at(u);
        }
        match &self.arc {
            None => [0, 1].map(|k| {
                self.from[k].clone() * Var::from(1.0 - u) + self.to[k].clone() * Var::from(u)
            }),
            Some((c, r, from, sweep)) => {
                let (sin, cos) = (from.clone() + sweep.clone() * Var::from(u)).sin_cos();
                [
                    c[0].clone() + r.clone() * cos,
                    c[1].clone() + r.clone() * sin,
                ]
            }
        }
    }
}

/// The outline and its path.
struct Sweep {
    track: Track<Var>,
    /// The same without derivatives.
    plain: Track<f64>,
    rings: Vec<Ring>,
    /// Size of the solid.
    size: f64,
    /// How far the outline reaches from the path.
    extent: f64,
    /// Places on the path by layer and share, since all walls ask for the same.
    known: RefCell<HashMap<(usize, u64), Station<Var>>>,
}

/// A wall, and `1` if its normal points out of the solid.
type Wall = (Surface<Var>, f64);

impl Sweep {
    fn station(&self, layer: usize, v: f64) -> Station<Var> {
        let mut known = self.known.borrow_mut();
        let make = || self.track.station(layer, v);
        known
            .entry((layer, v.to_bits()))
            .or_insert_with(make)
            .clone()
    }

    fn spot(&self, layer: usize, v: f64, p: [f64; 2]) -> P {
        self.plain.station(layer, v).place(&p)
    }

    /// How a point of the outline moves with `v`.
    fn moves(&self, layer: usize, v: f64, p: [f64; 2]) -> P {
        let h = 1e-4;
        let (a, b) = ((v - h).max(0.0), (v + h).min(1.0));
        let by = sub(&self.spot(layer, b, p), &self.spot(layer, a, p));
        scale(&by, &(1.0 / (b - a)))
    }

    /// The surface that a side leaves behind in a layer.
    fn wall(&self, layer: usize, rib: &Rib) -> Result<Wall> {
        let exact = match self.flat(layer, rib)? {
            Some(s) => Some(s),
            None => self.round(layer, rib)?,
        };
        let surface = match exact {
            Some(s) => s,
            // Unless it closes up, the first coordinate of a fitted wall is that along
            // the path, and its normal points in.
            None => {
                let sense = if rib.ring { 1.0 } else { -1.0 };
                return Ok((self.fitted(layer, rib)?, sense));
            }
        };
        // Which side is out, seen halfway.
        let p = rib.at(0.5).map(|v| v.v);
        let q = self.spot(layer, 0.5, p);
        let ahead = {
            let near = |u: f64| self.spot(layer, 0.5, rib.at(u).map(|v| v.v));
            sub(&near(0.501), &near(0.499))
        };
        let out = cross(&ahead, &self.moves(layer, 0.5, p));
        let foot = surface.value().project(&q);
        if foot.distance.abs() > 1e-9 * self.size {
            return Err(Error::Inconsistent("a wall misses its outline"));
        }
        Ok((surface, dot(&foot.normal, &out).signum()))
    }

    /// The plane of a straight side, if it stays flat whatever the parameters are.
    fn flat(&self, layer: usize, rib: &Rib) -> Result<Option<Surface<Var>>> {
        if !rib.is_straight() {
            return Ok(None);
        }
        let ends = [rib.at(0.0), rib.at(1.0)];
        let mut points: Vec<[V3<Var>; 2]> = Vec::new();
        for w in self.track.breaks(layer).windows(2) {
            for k in 0..4 {
                let s = self.station(layer, w[0] + (w[1] - w[0]) * k as f64 / 4.0);
                points.push([s.place(&ends[0]), s.place(&ends[1])]);
            }
        }
        let last = self.station(layer, 1.0);
        points.push([last.place(&ends[0]), last.place(&ends[1])]);
        let [p, q] = &points[0];
        let x = direction(&sub(q, p))?;
        // A point well off the line of the side at the start.
        let off = |q: &[V3<Var>; 2]| norm(&cross(&plain(&x), &plain(&sub(&q[0], p))));
        let far = (points.iter())
            .max_by(|a, b| off(a).total_cmp(&off(b)))
            .expect("a layer has two ends");
        let z = cross(&x, &sub(&far[0], p));
        if norm(&plain(&z)) < 1e-9 * self.size {
            return Ok(None);
        }
        let z = direction(&z)?;
        let rest = points.iter().flatten();
        let on = { rest }.all(|c| {
            let off = dot(&sub(c, p), &z);
            off.v.abs() < 1e-12 * self.size
                && off.d.iter().all(|d| d.abs() < 1e-10 * (1.0 + self.size))
        });
        if !on {
            return Ok(None);
        }
        let out = dot(&plain(&cross(&x, &sub(&points[1][0], p))), &plain(&z));
        let z = scale(&z, &out.signum().into());
        Ok(Some(plane(p.clone(), x, z)))
    }

    /// The exact round surface of a side, if it is one.
    fn round(&self, layer: usize, rib: &Rib) -> Result<Option<Surface<Var>>> {
        let [span] = &self.track.layers[layer][..] else {
            return Ok(None);
        };
        if self.track.twist.is_some() || rib.spline.is_some() {
            return Ok(None);
        }
        match &span.way {
            Way::Line { from, by } => Ok(self.along_line(span, from, by, rib)?),
            Way::Arc {
                centre,
                x,
                y,
                radius,
                ..
            } if self.track.sizes.is_none() => {
                // Distances from the axis of the bend, and along it.
                let z = cross(x, y);
                let flat = |p: &Point2| -> Point2 {
                    let across = add(&scale(&span.x, &p[0]), &scale(&span.y, &p[1]));
                    [dot(&across, x) + radius.clone(), dot(&across, &z)]
                };
                let size = self.extent + radius.v;
                let s = match &rib.arc {
                    None => {
                        let (a, b) = (flat(&rib.from), flat(&rib.to));
                        let [dr, dz] = [0, 1].map(|k| b[k].clone() - a[k].clone());
                        if vanishes(&dr, 1e-12 * size) {
                            let [r, h] = a;
                            around(Kind::Cylinder, h, 1.0, r, 0.0.into())
                        } else {
                            // Start from the wider end, away from the tip.
                            let [r, h] = if dr.v > 0.0 { b } else { a };
                            let up = Var::from(if dz.v < 0.0 { -1.0 } else { 1.0 });
                            let angle = (dr * up.clone()).atan2(dz * up);
                            around(Kind::Cone, h, 1.0, r, angle)
                        }
                    }
                    Some((c, r, ..)) => {
                        let [far, h] = flat(c);
                        if vanishes(&far, 1e-12 * size) {
                            around(Kind::Sphere, h, 1.0, r.clone(), 0.0.into())
                        } else {
                            around(Kind::Torus, h, 1.0, far, r.clone())
                        }
                    }
                };
                Ok(Some(s.placed(&Placement {
                    turn: std::array::from_fn(|i| [x[i].clone(), y[i].clone(), z[i].clone()]),
                    mirror: false,
                    scale: 1.0.into(),
                    shift: centre.clone(),
                })))
            }
            _ => Ok(None),
        }
    }

    /// The cylinder or cone that an arc leaves along a line.
    fn along_line(
        &self,
        span: &Span<Var>,
        from: &V3<Var>,
        by: &V3<Var>,
        rib: &Rib,
    ) -> Result<Option<Surface<Var>>> {
        let Some((c, r, ..)) = &rib.arc else {
            return Ok(None);
        };
        let t = direction(by)?;
        let round = |kind: Kind, origin: V3<Var>, a: Var, b: Var| Surface {
            kind,
            a,
            b,
            ..plane(origin, span.x.clone(), t.clone())
        };
        let Some(sizes) = &self.track.sizes else {
            let across = add(&scale(&span.x, &c[0]), &scale(&span.y, &c[1]));
            let at = add(from, &across);
            return Ok(Some(round(Kind::Cylinder, at, r.clone(), 0.0.into())));
        };
        let centred = c.iter().all(|x| vanishes(x, 1e-12 * self.extent));
        let bare = span.lean.iter().flatten().all(|x| vanishes(x, 0.0));
        if sizes.at.len() > 2 || !centred || !bare {
            return Ok(None);
        }
        let total = &self.track.total;
        let [a, b] = [
            span.before.clone(),
            span.before.clone() + span.length.clone(),
        ]
        .map(|s| r.clone() * sizes.get(&(s / total.clone())));
        let angle = (b.clone() - a.clone()).atan2(span.length.clone());
        // Start from the wider end, away from the tip.
        Ok(Some(if b.v > a.v {
            round(Kind::Cone, add(from, by), b, angle)
        } else {
            round(Kind::Cone, from.clone(), a, angle)
        }))
    }

    /// Where a wall is less smooth along the path.
    fn joints(&self, layer: usize) -> Vec<f64> {
        let mut out = self.plain.breaks(layer);
        if let Some(sizes) = &self.plain.sizes {
            let share = |v: f64| {
                let (span, s) = self.plain.locate(layer, v);
                (span.before + span.run(s)) / self.plain.total
            };
            for at in &sizes.at {
                let (mut a, mut b) = (0.0, 1.0);
                if share(a) >= *at || share(b) <= *at {
                    continue;
                }
                for _ in 0..60 {
                    let m = 0.5 * (a + b);
                    if share(m) < *at {
                        a = m;
                    } else {
                        b = m;
                    }
                }
                out.push(0.5 * (a + b));
            }
            out.sort_by(f64::total_cmp);
            out.dedup_by(|b, a| *b - *a < 1e-9);
            *out.last_mut().unwrap() = 1.0;
        }
        out
    }

    /// A freeform surface that follows a wall to about eleven digits.
    fn fitted(&self, layer: usize, rib: &Rib) -> Result<Surface<Var>> {
        let turn = if rib.ring { TAU } else { 1.0 };
        let mut around = rib.knots();
        around.iter_mut().for_each(|x| x.0 *= turn);
        // Integrals over a closed wall run along the path, and only stop at knots where
        // fewer than five derivatives agree.
        let inner = if rib.ring { DEGREE - 4 } else { 1 };
        let mut ahead: Vec<(f64, usize)> = Vec::new();
        for w in self.joints(layer).windows(2) {
            ahead.push((w[0], DEGREE));
            ahead.push((0.5 * (w[0] + w[1]), inner));
        }
        ahead.push((1.0, DEGREE));
        let across = if rib.is_straight() { 1 } else { DEGREE };
        loop {
            // Only the first coordinate can close up. An open side runs along the
            // second, since integrals over a face cross it along that one.
            let ring = rib.ring;
            let mut grid = if ring {
                Grid::between([across, DEGREE], [&around, &ahead], [true, false])
            } else {
                Grid::between([DEGREE, across], [&ahead, &around], [false; 2])
            };
            let (iu, iv) = if ring { (0, 1) } else { (1, 0) };
            // A polynomial means nothing far outside the strip that it was fitted in.
            let strip = |knots: &[(f64, usize)]| {
                let n = knots.len();
                let ends = (knots[1].0 - knots[0].0).min(knots[n - 1].0 - knots[n - 2].0);
                0.1 * ends / (knots[n - 1].0 - knots[0].0)
            };
            grid.margin[iv] = strip(&ahead);
            if !rib.ring {
                grid.margin[iu] = strip(&around);
            }
            let (us, vs) = (grid.nodes(iu), grid.nodes(iv));
            let outline: Vec<Point2> = us.iter().map(|u| rib.at(u / turn)).collect();
            let stations: Vec<Station<Var>> = vs.iter().map(|v| self.station(layer, *v)).collect();
            let samples: Vec<Vec<V3<Var>>> = if ring {
                let row = |s: &Station<Var>| outline.iter().map(|p| s.place(p)).collect();
                stations.iter().map(row).collect()
            } else {
                let row = |p: &Point2| stations.iter().map(|s| s.place(p)).collect();
                outline.iter().map(row).collect()
            };
            let out = through(grid, &samples);
            let net = out.net.as_ref().expect("a fitted wall has a net");
            let point = |u: f64, v: f64| {
                let sum =
                    |sum: P, (i, w): (usize, [f64; 3])| along(&sum, w[0], &plain(&net.poles[i]));
                let (a, b) = if ring { (u, v) } else { (v, u) };
                net.grid.weights(a, b).into_iter().fold([0.0; 3], sum)
            };
            // Halve the strips in which the fit is poor. Lines through points that were
            // fitted show how good it is in one direction alone.
            let mut worst: f64 = 0.0;
            let mut finer = |knots: &[(f64, usize)], repeats: usize, off: &dyn Fn(f64) -> f64| {
                let mut next = vec![knots[0]];
                for w in knots.windows(2) {
                    let far = [0.05, 0.23, 0.5, 0.77, 0.95]
                        .iter()
                        .map(|s| off(w[0].0 + s * (w[1].0 - w[0].0)))
                        .fold(0.0, f64::max);
                    worst = worst.max(far);
                    if far > 1e-11 * self.size {
                        next.push((0.5 * (w[0].0 + w[1].0), repeats));
                    }
                    next.push(w[1]);
                }
                next
            };
            let few = |all: &[f64]| [0, all.len() / 3, 3 * all.len() / 4].map(|i| all[i]);
            let some = few(&us).map(|u| (u, rib.at(u / turn).map(|v| v.v)));
            let next_ahead = finer(&ahead, inner, &|v| {
                let s = self.plain.station(layer, v);
                let off = some.iter().map(|(u, p)| dist(&s.place(p), &point(*u, v)));
                off.fold(0.0, f64::max)
            });
            let next_around = if rib.is_straight() {
                around.clone()
            } else {
                let some = few(&vs).map(|v| (v, self.plain.station(layer, v)));
                finer(&around, 1, &|u| {
                    let p = rib.at(u / turn).map(|v| v.v);
                    let off = some.iter().map(|(v, s)| dist(&s.place(&p), &point(u, *v)));
                    off.fold(0.0, f64::max)
                })
            };
            if worst <= 1e-11 * self.size {
                return Ok(out);
            }
            if next_ahead.len() > 400 || next_around.len() > 200 {
                if worst < 1e-9 * self.size {
                    return Ok(out);
                }
                let what = "a wall of a sweep bends too sharply";
                let at = self.spot(layer, 0.5, rib.at(0.5).map(|v| v.v));
                return Err(Error::Touching { what, at });
            }
            (around, ahead) = (next_around, next_ahead);
        }
    }

    /// The plane of the outline at one end of a layer, facing onwards.
    fn section(&self, layer: usize, v: f64) -> Result<Surface<Var>> {
        let s = self.station(layer, v);
        let x = direction(&s.x)?;
        let z = direction(&cross(&s.x, &s.y))?;
        Ok(plane(s.o, x, z))
    }

    /// The curve of a side at one end of a layer.
    fn rim(&self, a: &Surface, b: &Surface, layer: usize, v: f64, rib: &Rib) -> Result<Curve> {
        let s = self.plain.station(layer, v);
        let at = |u: f64| s.place(&rib.at(u).map(|v| v.v));
        let spans: Vec<f64> = rib.knots().iter().map(|x| x.0).collect();
        if let Some(side) = &rib.spline {
            let place = |u: f64| -> Result<(P, P)> {
                let (p, way) = side.sample(u);
                let way = add(&scale(&s.x, &way[0]), &scale(&s.y, &way[1]));
                Ok((s.place(&p), unit(&way)))
            };
            return Curve::fitted(a, b, &place, &spans, false, CURVE_TOL * self.size);
        }
        let Some((c, r, from, sweep)) = &rib.arc else {
            return Ok(Curve::line(a, b, at(0.0), at(1.0)));
        };
        let place = |u: f64| -> Result<(P, P)> {
            let (sin, cos) = (from.v + sweep.v * u).sin_cos();
            let way = scale(
                &add(&scale(&s.x, &-sin), &scale(&s.y, &cos)),
                &sweep.v.signum(),
            );
            let p = s.place(&[c[0].v + r.v * cos, c[1].v + r.v * sin]);
            Ok((p, unit(&way)))
        };
        Curve::fitted(a, b, &place, &spans, rib.ring, CURVE_TOL * self.size)
    }

    /// The curve of a corner of the outline through a layer.
    fn seam(&self, a: &Surface, b: &Surface, layer: usize, p: [f64; 2]) -> Result<Curve> {
        if a.kind == Kind::Plane && b.kind == Kind::Plane {
            let ends = [0.0, 1.0].map(|v| self.spot(layer, v, p));
            return Ok(Curve::line(a, b, ends[0], ends[1]));
        }
        let place = |v: f64| Ok((self.spot(layer, v, p), unit(&self.moves(layer, v, p))));
        if let [Span {
            way: Way::Line { .. },
            ..
        }] = &self.plain.layers[layer][..]
        {
            if self.plain.steady() {
                let ends = [0.0, 1.0].map(|v| self.spot(layer, v, p));
                return Ok(Curve::line(a, b, ends[0], ends[1]));
            }
        }
        let mut spans = Vec::new();
        for w in self.joints(layer).windows(2) {
            spans.extend((0..4).map(|k| w[0] + (w[1] - w[0]) * k as f64 / 4.0));
        }
        spans.push(1.0);
        Curve::fitted(a, b, &place, &spans, false, CURVE_TOL * self.size)
    }

    /// Whether two walls lie in one plane whatever the parameters are.
    fn level(&self, a: &Surface<Var>, b: &Surface<Var>) -> bool {
        if a.kind != Kind::Plane || b.kind != Kind::Plane {
            return false;
        }
        let off = dot(&sub(&b.origin, &a.origin), &a.z);
        sub(&a.z, &b.z).iter().all(|v| vanishes(v, 1e-12)) && vanishes(&off, 1e-12 * self.size)
    }

    /// Points along the outline, close enough to stand for it.
    fn outline(&self, around: f64) -> Vec<Vec<[f64; 2]>> {
        let side = |s: &Shape| -> Vec<[f64; 2]> {
            let n = match (&s.spline, s.arc) {
                (Some(_), _) => around as usize,
                (None, Some(a)) => (a.3.abs() / TAU * around).ceil() as usize,
                (None, None) => 1,
            };
            (0..n).map(|k| s.along(k as f64 / n as f64).0).collect()
        };
        self.rings
            .iter()
            .map(|r| r.shapes.iter().flat_map(side).collect())
            .collect()
    }

    /// Refuse a path that bends so sharply that the outline runs backwards.
    fn check_bends(&self) -> Result<()> {
        let points: Vec<[f64; 2]> = self.outline(24.0).concat();
        for layer in 0..self.plain.layers.len() {
            for w in self.joints(layer).windows(2) {
                for k in 0..=24 {
                    let v = w[0] + (w[1] - w[0]) * (0.001 + 0.998 * k as f64 / 24.0);
                    let s = self.plain.station(layer, v);
                    let n = unit(&cross(&s.x, &s.y));
                    let pace = norm(&self.moves(layer, v, [0.0; 2]));
                    for p in &points {
                        if dot(&self.moves(layer, v, *p), &n) < SLOW * pace {
                            let what = "the path bends more sharply than the outline is wide";
                            let at = s.place(p);
                            return Err(Error::Touching { what, at });
                        }
                    }
                }
            }
        }
        Ok(())
    }

    fn build(&self, feature: &str, closed: bool, parting: &[usize]) -> Result<Solid> {
        let layers = self.track.layers.len();
        let mut out = Solid {
            surfaces: vec![],
            vertices: vec![],
            edges: vec![],
            faces: vec![],
            bounds: Bounds::empty(),
            kinks: vec![],
            history: None,
            fit: crate::fit::now(),
        };
        if !closed {
            let mut start = self.section(0, 0.0)?;
            start.z = start.z.map(|v| -v);
            start.y = start.y.map(|v| -v);
            out.surfaces.push(record(feature, "start", start));
            let end = self.section(layers - 1, 1.0)?;
            out.surfaces.push(record(feature, "end", end));
        }
        let ribs: Vec<Vec<Rib>> = (self.rings.iter())
            .map(|r| (0..r.sides.len()).map(|i| Rib::new(r, i)).collect())
            .collect();
        // The walls. Those that go on in one plane are one.
        let mut walls: Vec<Vec<Vec<(usize, f64)>>> = Vec::new();
        for l in 0..layers {
            let part = if layers == 1 {
                String::new()
            } else {
                format!("layer{l}-")
            };
            let mut here = Vec::new();
            for (r, ribs) in ribs.iter().enumerate() {
                let hole = if r == 0 {
                    String::new()
                } else {
                    format!("hole{r}-")
                };
                let mut row = Vec::new();
                for (i, rib) in ribs.iter().enumerate() {
                    let (wall, sense) = self.wall(l, rib)?;
                    let mut known = Vec::new();
                    if l > 0 {
                        known.push(l - 1);
                    }
                    if closed && l + 1 == layers {
                        known.push(0);
                    }
                    let same = known
                        .into_iter()
                        .map(|k| walls[k][r][i])
                        .find(|(s, _): &(usize, f64)| self.level(&out.surfaces[*s].source, &wall));
                    row.push(same.unwrap_or_else(|| {
                        let role = format!("{part}{hole}side{i}");
                        out.surfaces.push(record(feature, &role, wall));
                        (out.surfaces.len() - 1, sense)
                    }));
                }
                here.push(row);
            }
            walls.push(here);
        }
        // Planes between the layers.
        let joints = if closed { layers } else { layers + 1 };
        let mut planes = Vec::new();
        for j in 0..joints {
            planes.push(match j {
                0 if !closed => 0,
                _ if j == layers => 1,
                _ => {
                    let cut = record(feature, &format!("joint{j}"), self.section(j, 0.0)?);
                    out.surfaces.push(cut);
                    out.surfaces.len() - 1
                }
            });
        }
        // Where joint `j` is seen from: a layer and its end.
        let seen = |j: usize| if j < layers { (j, 0.0) } else { (j - 1, 1.0) };
        let mut corners: Vec<Vec<Vec<usize>>> = Vec::new();
        for (j, plane) in planes.iter().enumerate() {
            let mut here = Vec::new();
            for (ring, ribs) in self.rings.iter().zip(&ribs) {
                let n = ring.sides.len();
                let mut row = Vec::new();
                for rib in ribs.iter().filter(|_| n > 1) {
                    let (layer, v) = seen(j);
                    let p = self.spot(layer, v, rib.from.clone().map(|v| v.v));
                    row.push(out.vertices.len());
                    out.vertices.push(Vertex {
                        p,
                        on: vec![*plane],
                    });
                }
                here.push(row);
            }
            corners.push(here);
        }
        // The edges at the corners of the outline.
        let mut seams: Vec<Vec<Vec<usize>>> = Vec::new();
        for l in 0..layers {
            let mut here = Vec::new();
            for (r, ring) in self.rings.iter().enumerate() {
                let n = ring.sides.len();
                let mut row = Vec::new();
                for i in (0..n).filter(|_| n > 1) {
                    let before = (i + n - 1) % n;
                    let (h, k) = (
                        ring.shapes[before].heading(true),
                        ring.shapes[i].heading(false),
                    );
                    let between = [walls[l][r][before].0, walls[l][r][i].0];
                    let mut on = between;
                    let p = &ring.sides[i].start;
                    if (h[0] * k[1] - h[1] * k[0]).abs() < SMOOTH {
                        // The walls are tangent, so a wall across them fixes the edge.
                        let far = |way: f64| -> Point2 {
                            let by = [k[1], -k[0]].map(|x| Var::from(way * 0.02 * self.extent * x));
                            [0, 1].map(|m| p[m].clone() + by[m].clone())
                        };
                        let across = Rib::straight(far(-1.0), far(1.0));
                        let role = format!("layer{l}-ring{r}-corner{i}");
                        let fence = record(feature, &role, self.wall(l, &across)?.0);
                        on = [between[1], out.surfaces.len()];
                        out.surfaces.push(fence);
                    }
                    let [a, b] = on.map(|s| &out.surfaces[s].shape);
                    let curve = self.seam(a, b, l, p.clone().map(|v| v.v))?;
                    let ends = [l, (l + 1) % joints].map(|j| corners[j][r][i]);
                    for v in ends {
                        // The first three surfaces fix the point.
                        let known = &mut out.vertices[v].on;
                        if known.len() == 1 {
                            known.splice(0..0, on);
                        } else {
                            let fresh = on.iter().filter(|s| !known.contains(s));
                            let fresh: Vec<usize> = fresh.copied().collect();
                            known.extend(fresh);
                        }
                    }
                    row.push(out.edges.len());
                    out.edges.push(Edge {
                        on,
                        between,
                        range: (0.0, curve.length()),
                        curve: Arc::new(curve),
                        ends: Some(ends),
                    });
                }
                here.push(row);
            }
            seams.push(here);
        }
        // The edges along the outline. None is needed where a wall goes on.
        let mut rims: Vec<Vec<Vec<Option<usize>>>> = Vec::new();
        for (j, &plane) in planes.iter().enumerate() {
            let (layer, v) = seen(j);
            let mut here = Vec::new();
            for (r, ribs) in ribs.iter().enumerate() {
                let n = ribs.len();
                let mut row = Vec::new();
                for (i, rib) in ribs.iter().enumerate() {
                    let above = (closed || j < layers).then(|| walls[j][r][i].0);
                    let below = (closed || j > 0).then(|| walls[(j + layers - 1) % layers][r][i].0);
                    let between = [above.unwrap_or(plane), below.unwrap_or(plane)];
                    if between[0] == between[1] {
                        row.push(None);
                        continue;
                    }
                    let wall = above.or(below).expect("a joint has a wall");
                    let on = [wall, plane];
                    let [a, b] = on.map(|s| &out.surfaces[s].shape);
                    let curve = self.rim(a, b, layer, v, rib)?;
                    let ends = (n > 1).then(|| [i, (i + 1) % n].map(|k| corners[j][r][k]));
                    row.push(Some(out.edges.len()));
                    out.edges.push(Edge {
                        on,
                        between,
                        range: (0.0, curve.length()),
                        curve: Arc::new(curve),
                        ends,
                    });
                }
                here.push(row);
            }
            rims.push(here);
        }
        out.clear_poles()?;
        let go = |edge: usize, forward: bool| Coedge { edge, forward };
        if !closed {
            for (j, cap) in [(0, 0), (layers, 1)] {
                let loops: Vec<Vec<Coedge>> = rims[j]
                    .iter()
                    .map(|row| {
                        let mut l: Vec<Coedge> =
                            row.iter().flatten().map(|e| go(*e, cap == 1)).collect();
                        if cap == 0 {
                            l.reverse();
                        }
                        l
                    })
                    .collect();
                let bounds = out.edge_bounds(&loops);
                out.bounds = out.bounds.union(&bounds);
                out.faces.push(face(cap, loops, bounds));
            }
        }
        let mut done: Vec<usize> = Vec::new();
        for l in 0..layers {
            for (r, ribs) in ribs.iter().enumerate() {
                let n = ribs.len();
                for (i, rib) in ribs.iter().enumerate() {
                    let (s, sense) = walls[l][r][i];
                    if done.contains(&s) {
                        continue;
                    }
                    let parts: Vec<usize> =
                        (l..layers).filter(|k| walls[*k][r][i].0 == s).collect();
                    let mut whole = Vec::new();
                    for &k in &parts {
                        let (low, high) = (rims[k][r][i], rims[(k + 1) % joints][r][i]);
                        let up = |i: usize| seams[k][r].get(i % n).copied();
                        let ring = [
                            low.map(|e| go(e, true)),
                            up(i + 1).map(|e| go(e, true)),
                            high.map(|e| go(e, false)),
                            up(i).map(|e| go(e, false)),
                        ];
                        whole.push(ring.into_iter().flatten().collect::<Vec<Coedge>>());
                    }
                    if parts.len() > 1 {
                        done.push(s);
                        close_face(&mut out, s, &whole.concat())?;
                        let made = out.faces.last().expect("a wall has a face").bounds;
                        out.bounds = out.bounds.union(&made);
                        continue;
                    }
                    let loops = if n == 1 {
                        whole.concat().into_iter().map(|c| vec![c]).collect()
                    } else {
                        whole
                    };
                    let bounds = self.room(l, rib);
                    out.bounds = out.bounds.union(&bounds);
                    let mut made = face(s, loops, bounds);
                    made.sense = sense;
                    made.base = out.base_of(&made)?;
                    out.faces.push(made);
                }
            }
        }
        let names = [walls[0][0][0].0, walls[layers - 1][0][0].0];
        let names = names.map(|s| out.surfaces[s].name.clone());
        out.kinks.extend(parting.iter().map(|&parameter| Kink {
            parameter,
            volume: true,
            between: names.clone(),
        }));
        out.check()?;
        Ok(out)
    }

    /// A box around a wall.
    fn room(&self, layer: usize, rib: &Rib) -> Bounds {
        let count = match (&rib.spline, &rib.arc) {
            (Some(s), _) => 8 * (s.knots.len() - 1),
            (None, Some(a)) => (a.3.v.abs() / 0.4).ceil() as usize,
            (None, None) => 1,
        };
        let points: Vec<[f64; 2]> = (0..=count)
            .map(|k| rib.at(k as f64 / count as f64).map(|v| v.v))
            .collect();
        let mut out = Bounds::empty();
        let mut last: Option<Vec<P>> = None;
        for w in self.joints(layer).windows(2) {
            for k in 0..=12 {
                let s = self
                    .plain
                    .station(layer, w[0] + (w[1] - w[0]) * k as f64 / 12.0);
                let row: Vec<P> = points.iter().map(|p| s.place(p)).collect();
                for (i, p) in row.iter().enumerate() {
                    let mut near: f64 = 0.0;
                    if !rib.is_straight() {
                        let j = if i == 0 { 1 } else { i - 1 };
                        near = near.max(dist(p, &row[j]));
                    }
                    if let Some(last) = &last {
                        near = near.max(dist(p, &last[i]));
                        // The bulge between two rows is far below a tenth of the way.
                        out.include(&last[i], 0.1 * near);
                    }
                    out.include(p, 0.1 * near);
                }
                last = Some(row);
            }
        }
        out
    }
}

/// Sweep an outline, and the holes in it, along a path.
///
/// The outline rides on the path with the origin of its sketch, and is turned square to
/// the start of the path by the smallest turn. It then turns with the path and not about
/// it, apart from what `change` asks for.
pub fn sweep(
    feature: &str,
    frame: &Frame,
    rings: &[Vec<Side>],
    path: &SweepPath,
    change: &Along,
) -> Result<Solid> {
    let _fit = crate::fit::at_least(crate::fit::FINEST);
    let frame = frame.square()?;
    let mut facing = 1.0;
    let first = |t: &V3<Var>| -> Result<[V3<Var>; 2]> {
        let up = cross(&frame.x, &frame.y);
        let c = dot(&up, t);
        if c.v.abs() < 0.01 {
            return Err(Error::InvalidInput(
                "the sketch lies along the start of the path. It has to face along it",
            ));
        }
        // A sketch that faces back is seen from behind.
        let way = Var::from(c.v.signum());
        let up = scale(&up, &way);
        let turn = |v: &V3<Var>| {
            let share = dot(v, t) / (Var::from(1.0) + dot(&up, t));
            sub(v, &scale(&add(&up, t), &share))
        };
        Ok([turn(&frame.x), turn(&scale(&frame.y, &way))])
    };
    let begin = path.heading()?;
    if dot(&cross(&frame.x, &frame.y), &begin).v < 0.0 {
        facing = -1.0;
    }
    let seen = |p: &Point2| [p[0].clone(), p[1].clone() * Var::from(facing)];
    let mut extent: f64 = 0.0;
    let mut clean = Vec::new();
    for s in rings.iter().flatten() {
        let poles = s.spline.iter().flat_map(|s| s.poles.iter().flatten());
        extent = s
            .start
            .iter()
            .chain(poles)
            .fold(extent, |e, x| e.max(x.v.abs()));
    }
    for (i, r) in rings.iter().enumerate() {
        let sides = r.iter().map(|s| s.seen(seen, facing > 0.0)).collect();
        let ring = Ring::new(sides, extent)?.with_ends(extent)?;
        let ccw = ring.area() > 0.0;
        clean.push(if ccw == (i == 0) {
            ring
        } else {
            ring.reversed(extent)?
        });
    }
    let outer = clean
        .first()
        .ok_or(Error::InvalidInput("a profile has no sides"))?;
    if outer.area().abs() < 1e-12 * extent * extent {
        return Err(Error::InvalidInput("a profile encloses no area"));
    }
    check_rings(&clean, extent)?;
    if let Some(Way::Arc { centre, x, y, .. }) = path.circle()? {
        // One smooth turn needs no edges.
        if !vanishes(&change.twist, 0.0) || !change.sizes.is_empty() {
            return Err(Error::InvalidInput(
                "an outline cannot change along a closed path",
            ));
        }
        let [u, v] = first(&begin)?;
        let at = Frame {
            origin: path.start.clone(),
            x: u,
            y: v,
        };
        let axis = cross(&x, &y);
        let mut out: Option<Solid> = None;
        for (i, ring) in clean.iter().enumerate() {
            let name = if i == 0 {
                feature.to_string()
            } else {
                format!("{feature}/hole{i}")
            };
            let part = revolve(&name, &at, &ring.sides, &centre, &axis, &TAU.into())?;
            out = Some(match out {
                None => part,
                Some(whole) => boolean(&whole, &part, Op::Difference)?,
            });
        }
        return Ok(out.expect("there is an outline"));
    }
    let (track, parting) = path.track(first, &change.twist, &change.sizes)?;
    let plain = track.value();
    let mut out = Sweep {
        plain,
        track,
        rings: clean,
        size: 1.0,
        extent,
        known: Default::default(),
    };
    let mut room = Bounds::empty();
    let points = out.outline(24.0).concat();
    for l in 0..out.plain.layers.len() {
        for k in 0..=16 {
            let s: Station<f64> = out.plain.station(l, k as f64 / 16.0);
            points.iter().for_each(|p| room.include(&s.place(p), 0.0));
        }
    }
    out.size = room.diagonal();
    out.check_bends()?;
    crate::overlap::check(
        &out.plain,
        &out.outline(96.0),
        &out.outline(24.0),
        path.closed,
    )?;
    out.build(feature, path.closed, &parting)
}
