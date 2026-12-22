//! The curve where two surfaces meet.

use crate::error::{Error, Result};
use crate::surface::Surface;
use crate::vec3::{add, along, cross, dist, dot, norm, scale, solve3, sub, unit, Bounds, P};

/// Position, unit tangent and speed along a path.
#[derive(Clone, Copy, Debug)]
pub struct Sample {
    pub p: P,
    pub tangent: P,
    pub speed: f64,
}

#[derive(Clone, Copy, Debug)]
pub struct Node {
    pub t: f64,
    pub p: P,
    pub tangent: P,
}

/// A cubic Hermite approximation with a measured tolerance. The curve itself is
/// the common zero of the two surfaces' signed distances, and `eval` returns
/// points of that curve.
#[derive(Clone, Debug)]
pub struct Curve {
    pub nodes: Vec<Node>,
    pub closed: bool,
    /// Direction relative to `normal_a × normal_b`.
    pub sign: f64,
    /// Largest measured gap between the stored curve and the surfaces' meet.
    pub tolerance: f64,
    /// Smallest sine of the angle between the surfaces at a node.
    pub min_sine: f64,
}

/// Move `x` onto both surfaces while keeping it in the plane through `through`
/// with normal `dir`.
pub fn settle(a: &Surface, b: &Surface, mut x: P, through: &P, dir: &P) -> Option<P> {
    let scale = 1.0 + norm(&sub(&x, &a.origin)) + norm(&sub(&x, &b.origin));
    let mut last = f64::INFINITY;
    for _ in 0..25 {
        let (pa, pb) = (a.project(&x), b.project(&x));
        let rhs = [-pa.distance, -pb.distance, dot(dir, &sub(through, &x))];
        let step = solve3(&[pa.normal, pb.normal, *dir], rhs)?;
        x = add(&x, &step);
        let len = norm(&step);
        if len <= 1e-15 * scale || (len <= 1e-12 * scale && len >= 0.5 * last) {
            return Some(x);
        }
        last = len;
    }
    (last <= 1e-12 * scale).then_some(x)
}

/// Whether bounded normal change proves that the surfaces cross cleanly within
/// `r` of `c`. Then every plane slice across the curve holds at most one curve
/// point, so the ball contains one arc and no hidden loop.
pub fn crosses_cleanly(a: &Surface, b: &Surface, c: &P, r: f64) -> bool {
    let cos = dot(&a.project(c).normal, &b.project(c).normal).abs();
    let smallest = (1.0 - cos).max(0.0).sqrt();
    a.normal_change(c, r).hypot(b.normal_change(c, r)) < 0.3 * smallest
}

/// Largest change of the unit tangent within `r` of `c`.
pub fn tangent_change(a: &Surface, b: &Surface, c: &P, r: f64) -> f64 {
    let sine = norm(&cross(&a.project(c).normal, &b.project(c).normal));
    let (da, db) = (a.normal_change(c, r), b.normal_change(c, r));
    2.0 * (da + db + da * db) / sine.max(1e-300)
}

/// Tangent length that makes a span over a circular arc accurate to sixth order.
pub fn handle(a: &P, b: &P, chord: f64) -> f64 {
    let half = 0.5 * (1.0 + dot(a, b)).clamp(0.0, 2.0);
    2.0 * chord / (1.0 + half.sqrt())
}

fn hermite(a: &Node, b: &Node, s: f64) -> (P, P) {
    let chord = b.t - a.t;
    let len = handle(&a.tangent, &b.tangent, chord);
    let (s2, s3) = (s * s, s * s * s);
    let w = [2.0 * s3 - 3.0 * s2 + 1.0, s3 - 2.0 * s2 + s, s3 - s2];
    let d = [
        6.0 * s2 - 6.0 * s,
        3.0 * s2 - 4.0 * s + 1.0,
        3.0 * s2 - 2.0 * s,
    ];
    // Written relative to `b` so that the position weights sum to one.
    let mix = |h: [f64; 3]| -> P {
        std::array::from_fn(|i| {
            h[0] * (a.p[i] - b.p[i]) + len * (h[1] * a.tangent[i] + h[2] * b.tangent[i])
        })
    };
    (add(&b.p, &mix(w)), scale(&mix(d), &(1.0 / chord)))
}

impl Curve {
    /// The straight edge between two points of both surfaces.
    pub fn line(a: &Surface, b: &Surface, p: P, q: P) -> Curve {
        let tangent = unit(&sub(&q, &p));
        let n = cross(&a.project(&p).normal, &b.project(&p).normal);
        Curve {
            nodes: vec![
                Node { t: 0.0, p, tangent },
                Node {
                    t: dist(&p, &q),
                    p: q,
                    tangent,
                },
            ],
            closed: false,
            sign: dot(&n, &tangent).signum(),
            tolerance: 0.0,
            min_sine: norm(&n),
        }
    }

    fn node(a: &Surface, b: &Surface, p: P, t: f64) -> (Node, f64) {
        let n = cross(&a.project(&p).normal, &b.project(&p).normal);
        let sine = norm(&n);
        let tangent = scale(&n, &(1.0 / sine));
        (Node { t, p, tangent }, sine)
    }

    /// Follow the curve from `seed` until it closes or leaves `bounds`.
    pub fn trace(a: &Surface, b: &Surface, seed: P, bounds: &Bounds, tol: f64) -> Result<Curve> {
        let (first, sine) = Self::node(a, b, seed, 0.0);
        let mut curve = Curve {
            nodes: vec![first],
            closed: false,
            sign: 1.0,
            tolerance: 0.0,
            min_sine: sine,
        };
        curve.advance(a, b, 1.0, bounds, tol)?;
        if !curve.closed {
            let ahead = std::mem::replace(&mut curve.nodes, vec![first]);
            curve.advance(a, b, -1.0, bounds, tol)?;
            curve.nodes.reverse();
            curve.nodes.extend_from_slice(&ahead[1..]);
            let start = curve.nodes[0].t;
            curve.nodes.iter_mut().for_each(|n| n.t -= start);
        }
        Ok(curve)
    }

    fn advance(
        &mut self,
        a: &Surface,
        b: &Surface,
        way: f64,
        bounds: &Bounds,
        tol: f64,
    ) -> Result<()> {
        let seed = self.nodes[0];
        let size = bounds.diagonal();
        let mut h = 0.25 * size;
        while bounds.contains(&self.nodes.last().unwrap().p) {
            if self.nodes.len() > 100_000 {
                return Err(Error::Inconsistent("curve did not end"));
            }
            let from = *self.nodes.last().unwrap();
            let dir = scale(&from.tangent, &way);
            if h < 1e-9 * size {
                return Err(Error::Tangent { at: from.p });
            }
            let home = sub(&seed.p, &from.p);
            // Compare forward distance, or a bent step could pass the seed.
            let forward = dot(&home, &dir);
            let closing =
                self.nodes.len() > 3 && forward > 0.0 && forward <= h && norm(&home) <= 1.2 * h;
            let step = if closing { norm(&home) } else { h };
            let middle = along(&from.p, 0.5 * step, &dir);
            if !crosses_cleanly(a, b, &middle, 0.75 * step) {
                h = 0.5 * step;
                continue;
            }
            let guess = along(&from.p, step, &dir);
            let to = if closing {
                Some(seed.p)
            } else {
                settle(a, b, guess, &guess, &dir)
            };
            let Some(to) = to.filter(|p| dist(p, &middle) <= 0.7 * step) else {
                h = 0.5 * step;
                continue;
            };
            let chord = dist(&from.p, &to);
            let (next, sine) = Self::node(a, b, to, from.t + way * chord);
            let (p, q) = if way > 0.0 {
                (from, next)
            } else {
                (next, from)
            };
            // Measure the gap away from the midpoint too, where symmetric
            // arcs can hide it.
            let mut gap: f64 = 0.0;
            for s in [0.25, 0.5, 0.75] {
                let (x, _) = hermite(&p, &q, s);
                match settle(a, b, x, &x, &unit(&sub(&q.p, &p.p))) {
                    Some(y) => gap = gap.max(dist(&x, &y)),
                    None => gap = f64::INFINITY,
                }
            }
            if gap > tol {
                h = step * (0.9 * (tol / gap).powf(0.2)).clamp(0.2, 0.9);
                continue;
            }
            self.nodes.push(next);
            self.tolerance = self.tolerance.max(gap);
            self.min_sine = self.min_sine.min(sine);
            if closing {
                self.closed = true;
                return Ok(());
            }
            h = (step * (0.9 * (tol / gap.max(1e-300)).powf(0.2)).clamp(0.5, 2.0)).min(0.25 * size);
        }
        Ok(())
    }

    pub fn length(&self) -> f64 {
        self.nodes.last().unwrap().t
    }

    /// Index of the span holding `t`, with `t` brought into range.
    fn span(&self, t: f64) -> (usize, f64) {
        let end = self.length();
        let t = if self.closed && !(0.0..=end).contains(&t) {
            t.rem_euclid(end)
        } else {
            t
        };
        let i = self.nodes.partition_point(|n| n.t <= t);
        (i.clamp(1, self.nodes.len() - 1) - 1, t)
    }

    /// The point of the true curve at `t`.
    pub fn eval(&self, a: &Surface, b: &Surface, t: f64) -> Result<Sample> {
        let (i, t) = self.span(t);
        let (m, n) = (&self.nodes[i], &self.nodes[i + 1]);
        let (x, dx) = hermite(m, n, (t - m.t) / (n.t - m.t));
        let dir = unit(&sub(&n.p, &m.p));
        let p = settle(a, b, x, &x, &dir).ok_or(Error::Tangent { at: x })?;
        let c = cross(&a.project(&p).normal, &b.project(&p).normal);
        let tangent = scale(&c, &(self.sign / norm(&c)));
        let speed = dot(&dx, &dir) / dot(&tangent, &dir);
        Ok(Sample { p, tangent, speed })
    }

    /// Parameters where the stored spans meet, strictly inside `(t0, t1)`.
    pub fn breaks(&self, t0: f64, t1: f64) -> Vec<f64> {
        let end = self.length();
        let eps = 1e-12 * end;
        let mut out = Vec::new();
        let laps = if self.closed { 2 } else { 1 };
        for lap in 0..laps {
            for n in &self.nodes[(lap > 0) as usize..] {
                let t = n.t + lap as f64 * end;
                if t > t0 + eps && t < t1 - eps {
                    out.push(t);
                }
            }
        }
        out
    }

    /// The parameter and distance of the curve point beside `p`, when it is
    /// closer than `within`. Distances are accurate near zero.
    pub fn nearest(
        &self,
        a: &Surface,
        b: &Surface,
        p: &P,
        within: f64,
    ) -> Result<Option<(f64, f64)>> {
        let mut best: Option<(f64, f64)> = None;
        for w in self.nodes.windows(2) {
            let chord = sub(&w[1].p, &w[0].p);
            let len = norm(&chord);
            let s = (dot(&sub(p, &w[0].p), &chord) / (len * len)).clamp(0.0, 1.0);
            if dist(p, &along(&w[0].p, s, &chord)) > 0.3 * len + within {
                continue;
            }
            let dir = scale(&chord, &(1.0 / len));
            let mut s = s;
            for _ in 0..20 {
                let (x, dx) = hermite(&w[0], &w[1], s);
                let step = dot(&sub(p, &x), &dir) / (dot(&dx, &dir) * len);
                let next = (s + step).clamp(0.0, 1.0);
                let moved = (next - s).abs();
                s = next;
                if moved < 1e-15 {
                    break;
                }
            }
            let t = w[0].t + s * (w[1].t - w[0].t);
            let d = dist(&self.eval(a, b, t)?.p, p);
            if d <= within && best.is_none_or(|b| d < b.1) {
                best = Some((t, d));
            }
        }
        Ok(best)
    }

    /// The same curve walked the other way.
    pub fn reversed(&self) -> Curve {
        let end = self.length();
        let flip = |n: &Node| Node {
            t: end - n.t,
            p: n.p,
            tangent: n.tangent.map(|x| -x),
        };
        Curve {
            nodes: self.nodes.iter().rev().map(flip).collect(),
            sign: -self.sign,
            ..*self
        }
    }

    /// A curve through samples of an existing one, straightened if possible.
    pub fn through(like: &Curve, samples: &[Sample], closed: bool) -> Curve {
        let first = samples[0].tangent;
        let straight = samples.iter().all(|s| dist(&s.tangent, &first) < 1e-13);
        let last = samples.len() - 1;
        let mut t = 0.0;
        let mut nodes: Vec<Node> = Vec::new();
        for (i, s) in samples.iter().enumerate() {
            if straight && i != 0 && i != last {
                continue;
            }
            t += nodes.last().map_or(0.0, |n| dist(&n.p, &s.p));
            nodes.push(Node {
                t,
                p: s.p,
                tangent: s.tangent,
            });
        }
        Curve {
            nodes,
            closed,
            ..*like
        }
    }
}
