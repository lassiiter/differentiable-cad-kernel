//! Volume, area and moments, with exact shape derivatives.
//!
//! Integrals over a face become integrals along its edges. The reverse pass
//! gathers one adjoint per surface parameter and applies the construction
//! derivatives once at the end.

use crate::error::{Error, Result};
use crate::fit;
use crate::scalar::Var;
use crate::solid::Solid;
use crate::surface::{u_rate, Motion, Surface};
use crate::vec3::{add, cross, dot, norm, scale, sub, P};
use std::f64::consts::TAU;

/// Volume, area, the first moments, then the second moments by `PAIRS`.
const OUTPUTS: usize = 11;
const PAIRS: [[usize; 2]; 6] = [[0, 0], [1, 1], [2, 2], [0, 1], [0, 2], [1, 2]];
type Row = [f64; OUTPUTS];
/// The largest gap between faces, as a share of their area, that can come from
/// rounding and integration.
const OPEN: f64 = 1e-7;

#[derive(Clone, Debug, PartialEq)]
pub struct Quantity {
    pub value: f64,
    /// Derivative for each design parameter. `None` where it does not exist,
    /// because growing and shrinking the parameter give different rates.
    pub gradient: Vec<Option<f64>>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Measure {
    pub volume: Quantity,
    pub area: Quantity,
    pub centroid: [Quantity; 3],
    /// Integrals of `xx`, `yy`, `zz`, `xy`, `xz` and `yz` about the centroid.
    pub spread: [Quantity; 6],
}

impl Measure {
    /// The same quantities for the solid somewhere else.
    pub fn shifted(mut self, by: &[Var; 3]) -> Measure {
        for (c, x) in self.centroid.iter_mut().zip(by) {
            c.value += x.v;
            let count = c.gradient.len().max(x.d.len());
            c.gradient.resize(count, Some(0.0));
            for (g, d) in c.gradient.iter_mut().zip(&x.d) {
                *g = g.map(|g| g + d);
            }
        }
        self
    }
}

/// Gauss-Legendre nodes and weights on `[-1, 1]`.
pub(crate) fn gauss(n: usize) -> Vec<(f64, f64)> {
    (0..n)
        .map(|i| {
            let mut x = (std::f64::consts::PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
            let mut slope = 1.0;
            for _ in 0..50 {
                let (mut p, mut q) = (1.0, 0.0);
                for k in 0..n {
                    let k = k as f64;
                    (p, q) = (((2.0 * k + 1.0) * x * p - k * q) / (k + 1.0), p);
                }
                slope = n as f64 * (x * p - q) / (x * x - 1.0);
                let step = p / slope;
                x -= step;
                if step.abs() < 1e-16 {
                    break;
                }
            }
            (x, 2.0 / ((1.0 - x * x) * slope * slope))
        })
        .collect()
}

/// Weights that turn values at Gauss points into the derivative at each.
pub(crate) fn slopes(rule: &[(f64, f64)]) -> Vec<Vec<f64>> {
    let x: Vec<f64> = rule.iter().map(|r| r.0).collect();
    let n = x.len();
    let bary = |i: usize| -> f64 { (0..n).filter(|&k| k != i).map(|k| x[i] - x[k]).product() };
    let mut out = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in (0..n).filter(|&j| j != i) {
            out[i][j] = bary(i) / bary(j) / (x[i] - x[j]);
            out[i][i] -= out[i][j];
        }
    }
    out
}

/// A sum that keeps the rounding error of each addition.
#[derive(Clone, Copy, Default)]
struct Total {
    sum: f64,
    lost: f64,
}

impl Total {
    fn add(&mut self, x: f64) {
        let sum = self.sum + x;
        let kept = sum - self.sum;
        self.lost += (self.sum - (sum - kept)) + (x - kept);
        self.sum = sum;
    }
}

/// The way from `a` to `b`, stopping at every break between them.
fn strip(breaks: &[f64], a: f64, b: f64) -> Vec<f64> {
    let (lo, hi) = (a.min(b), a.max(b));
    let mut out = vec![lo];
    out.extend(breaks.iter().filter(|x| **x > lo && **x < hi));
    out.push(hi);
    if b < a {
        out.reverse();
    }
    out
}

struct Sums {
    /// Moments are taken about this fixed point, near the solid, so that they
    /// lose no digits when the solid is far from the origin.
    center: P,
    value: [Total; OUTPUTS],
    /// The sum of the outward area vectors, which is zero for closed faces.
    open: [Total; 3],
    /// Per surface, per surface parameter.
    adjoint: Vec<Vec<Row>>,
}

impl Sums {
    /// Add `weight` times the face integrand at `(u, v)`.
    fn add_point(&mut self, face: usize, s: &Surface, sense: f64, u: f64, v: f64, weight: f64) {
        let m = s.motion(u, v);
        let n = m.area_vector();
        let size = norm(&n);
        if size == 0.0 {
            return;
        }
        let flux = scale(&n, &(weight * sense));
        let x = sub(&m.p, &self.center);
        self.value[0].add(dot(&x, &flux) / 3.0);
        self.value[1].add(weight * size);
        for (i, f) in flux.iter().enumerate() {
            self.open[i].add(*f);
            self.value[2 + i].add(0.5 * x[i] * x[i] * f);
        }
        for (k, [i, j]) in PAIRS.into_iter().enumerate() {
            let share = if i == j { 1.0 / 3.0 } else { 0.5 };
            self.value[5 + k].add(share * x[i] * x[i] * x[j] * flux[i]);
        }
        let up = scale(&n, &(1.0 / size));
        for r in &m.rates {
            let row = &mut self.adjoint[face][r.param];
            let swept = dot(&r.p, &flux);
            row[0] += swept;
            let dn = add(&cross(&r.su, &m.sv), &cross(&m.su, &r.sv));
            row[1] += weight * dot(&up, &dn);
            for i in 0..3 {
                row[2 + i] += x[i] * swept;
            }
            for (k, [i, j]) in PAIRS.into_iter().enumerate() {
                row[5 + k] += x[i] * x[j] * swept;
            }
        }
    }
}

impl Solid {
    pub fn measure(&self) -> Result<Measure> {
        let _fit = fit::at_least(self.fit);
        let mut sums = Sums {
            center: self.bounds.center(),
            value: [Total::default(); OUTPUTS],
            open: [Total::default(); 3],
            adjoint: self
                .surfaces
                .iter()
                .map(|s| vec![[0.0; OUTPUTS]; s.shape.size()])
                .collect(),
        };
        let along_edge = gauss(8);
        for f in &self.faces {
            let s = &self.surfaces[f.surface].shape;
            let rule = gauss(s.v_order());
            let (mut base, top) = s.v_range();
            // Next to a tip where edges end, measure from the tip.
            let pointed = self.meets_tip(f);
            if pointed {
                base = s.tip().unwrap();
            }
            let breaks = s.kinks(1);
            let mut turns = 0.0;
            for c in f.loops.iter().flatten() {
                let e = &self.edges[c.edge];
                let way = if c.forward { 1.0 } else { -1.0 };
                for w in self.spans_on(e, s)?.windows(2) {
                    let (mid, half) = (0.5 * (w[0] + w[1]), 0.5 * (w[1] - w[0]));
                    for &(x, wx) in &along_edge {
                        let at = self.sample(e, mid + half * x)?;
                        let q = s.project(&at.p);
                        let m = s.motion(q.u, q.v);
                        let ds = wx * half * at.speed;
                        let du = way * ds * u_rate(&m.su, &m.sv, &at.tangent);
                        turns += du * f.sense;
                        // Green's theorem: the strip between `base` and `v`.
                        for part in strip(&breaks, base, q.v).windows(2) {
                            let reach = 0.5 * (part[1] - part[0]);
                            for &(y, wy) in &rule {
                                let v = part[0] + reach * (1.0 + y);
                                let weight = -f.sense * du * wy * reach;
                                sums.add_point(f.surface, s, f.sense, q.u, v, weight);
                            }
                        }
                        self.trim_motion(
                            f.surface,
                            e.on,
                            &at.p,
                            &m,
                            way * f.sense,
                            &at.tangent,
                            ds,
                            &mut sums,
                        );
                    }
                }
            }
            if s.is_tube() {
                // The whole tube, wherever the face passes over its start.
                let outline = self.outline_of(f)?;
                for (a, b) in outline.base_ranges(f.base) {
                    let count = ((b - a) / 0.5).ceil();
                    let half = 0.5 * (b - a) / count;
                    for i in 0..count as usize {
                        for &(x, wx) in &gauss(12) {
                            let u = a + half * (2.0 * i as f64 + 1.0 + x);
                            for &(y, wy) in &rule {
                                let reach = 0.5 * (top.unwrap() - base);
                                let v = base + reach * (1.0 + y);
                                sums.add_point(f.surface, s, f.sense, u, v, wx * half * wy * reach);
                            }
                        }
                    }
                }
                continue;
            }
            // A cone that runs to its tip is closed by a point, not an edge.
            let tip = s.tip().filter(|_| !pointed && (turns / TAU).round() != 0.0);
            let closed = f.base && top.is_some();
            if let (Some(top), Some(period)) = (top.or(tip), s.period()) {
                let laps = (closed as u8 as f64 + turns / period).round();
                let count = 32;
                for i in 0..count {
                    let u = period * i as f64 / count as f64;
                    for &(y, wy) in &rule {
                        let reach = 0.5 * (top - base);
                        let weight = laps * wy * reach * period / count as f64;
                        sums.add_point(f.surface, s, f.sense, u, base + reach * (1.0 + y), weight);
                    }
                }
            }
        }
        // A face that is covered in the wrong places leaves a gap.
        let open = norm(&sums.open.map(|t| t.sum + t.lost));
        let area = sums.value[1].sum;
        if open > OPEN.max(20.0 * fit::now()) * area {
            return Err(Error::Inconsistent("the faces of a solid leave a gap"));
        }
        Ok(self.finish(sums))
    }

    /// Area gained as an edge slides across a face.
    #[allow(clippy::too_many_arguments)]
    fn trim_motion(
        &self,
        face: usize,
        on: [usize; 2],
        p: &P,
        m: &Motion,
        way: f64,
        tangent: &P,
        ds: f64,
        sums: &mut Sums,
    ) {
        let n = self.surfaces[face].shape.project(p).normal;
        // `way` combines the walking direction and the face's sense, so this
        // points out of the face whichever side of the surface is outside.
        let out = scale(&cross(&n, tangent), &-way);
        for r in &m.rates {
            sums.adjoint[face][r.param][1] -= ds * dot(&out, &r.p);
        }
        // The edge moves so as to stay on both surfaces that define it.
        let feet = on.map(|s| self.surfaces[s].shape.project(p));
        let [a, b] = feet.map(|q| q.normal);
        let c = dot(&a, &b);
        let det = 1.0 - c * c;
        let (x, y) = (dot(&out, &a), dot(&out, &b));
        let share = [(x - c * y) / det, (y - c * x) / det];
        for i in 0..2 {
            let motion = self.surfaces[on[i]].shape.motion(feet[i].u, feet[i].v);
            for r in &motion.rates {
                let swept = dot(&feet[i].normal, &r.p);
                sums.adjoint[on[i]][r.param][1] += ds * share[i] * swept;
            }
        }
    }

    fn finish(&self, sums: Sums) -> Measure {
        let count = self.parameters();
        let mut grad = vec![[0.0; OUTPUTS]; count];
        for (s, adjoint) in self.surfaces.iter().zip(&sums.adjoint) {
            for (i, row) in adjoint.iter().enumerate() {
                let p = s.source.param(i);
                for (d, g) in p.d.iter().zip(&mut grad) {
                    (0..OUTPUTS).for_each(|o| g[o] += d * row[o]);
                }
            }
        }
        let kinked = |i: usize, area: bool| {
            let hits = |k: &crate::solid::Kink| k.parameter == i && (k.volume || area);
            self.kinks.iter().any(hits)
        };
        let quantity = |value: f64, area: bool, rate: &dyn Fn(&Row) -> f64| Quantity {
            value,
            gradient: (0..count)
                .map(|i| (!kinked(i, area)).then(|| rate(&grad[i])))
                .collect(),
        };
        let value = sums.value.map(|t| t.sum + t.lost);
        let volume = value[0];
        let c = [2, 3, 4].map(|o| value[o] / volume);
        Measure {
            volume: quantity(volume, false, &|g| g[0]),
            area: quantity(value[1], true, &|g| g[1]),
            centroid: [0, 1, 2].map(|i| {
                let rate = |g: &Row| (g[2 + i] - c[i] * g[0]) / volume;
                quantity(sums.center[i] + c[i], false, &rate)
            }),
            spread: [0, 1, 2, 3, 4, 5].map(|k| {
                let [i, j] = PAIRS[k];
                let rate =
                    |g: &Row| g[5 + k] - c[j] * g[2 + i] - c[i] * g[2 + j] + c[i] * c[j] * g[0];
                quantity(value[5 + k] - volume * c[i] * c[j], false, &rate)
            }),
        }
    }
}
