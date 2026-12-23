//! Stretching and shearing a solid.
//!
//! A flat face stays flat and a freeform one keeps its net. Any other curved
//! face becomes freeform unless the map only scales it evenly. Its poles come
//! from the original dimensions, so derivatives need no rule of their own.

use crate::curve::Curve;
use crate::error::{Error, Result};
use crate::primitive::CURVE_TOL;
use crate::scalar::{Real, Var};
use crate::solid::{Kink, Solid};
use crate::spline::Grid;
use crate::surface::{Kind, Surface};
use crate::vec3::{add, cross, dot, norm, scale, unit, Bounds, P, V3};
use std::sync::Arc;

/// Degree and number of poles around a circle. The error is about `1e-12`.
pub(crate) const AROUND: (usize, usize) = (7, 24);

/// A linear map followed by a shift.
#[derive(Clone, Debug)]
pub struct Affine {
    /// Where the three axes go.
    pub axes: [V3<Var>; 3],
    pub shift: V3<Var>,
}

impl Affine {
    fn turn(&self, v: &V3<Var>) -> V3<Var> {
        let [a, b, c] = [0, 1, 2].map(|k| scale(&self.axes[k], &v[k]));
        add(&a, &add(&b, &c))
    }
    fn point(&self, p: &V3<Var>) -> V3<Var> {
        add(&self.turn(p), &self.shift)
    }
    fn plain(&self, p: &P) -> P {
        let at = |k: usize| self.shift[k].v + (0..3).map(|i| self.axes[i][k].v * p[i]).sum::<f64>();
        [at(0), at(1), at(2)]
    }
    /// The direction square to the image of a plane with this normal.
    fn normal(&self, n: &V3<Var>) -> V3<Var> {
        let [x, y, z] = &self.axes;
        let columns = [cross(y, z), cross(z, x), cross(x, y)];
        let [a, b, c] = [0, 1, 2].map(|k| scale(&columns[k], &n[k]));
        add(&a, &add(&b, &c))
    }

    fn surface(&self, s: &Surface<Var>, v: (f64, f64)) -> Result<Surface<Var>> {
        let unit = |v: &V3<Var>| {
            let len = dot(v, v).sqrt();
            (v.clone().map(|x| x / len.clone()), len)
        };
        if let Some(n) = &s.net {
            let poles = n.poles.iter().map(|p| self.point(p)).collect();
            return Ok(Surface::spline(n.grid.clone(), poles));
        }
        if s.kind == Kind::Plane {
            let (z, _) = unit(&self.normal(&s.z));
            let (x, _) = unit(&self.turn(&s.x));
            return Ok(Surface {
                origin: self.point(&s.origin),
                y: cross(&z, &x),
                x,
                z,
                ..s.clone()
            });
        }
        let (x, a) = unit(&self.turn(&s.x));
        let (y, b) = unit(&self.turn(&s.y));
        let (z, c) = unit(&self.turn(&s.z));
        let zero = |v: &Var| v.v.abs() < 1e-14 && v.d.iter().all(|d| d.abs() < 1e-12);
        let same = |p: &Var, q: &Var| zero(&(p.clone() / q.clone() - Var::from(1.0)));
        let square = [dot(&x, &y), dot(&y, &z), dot(&x, &z)].iter().all(zero);
        let round = square && same(&a, &b);
        if round && (s.kind == Kind::Cylinder || same(&a, &c)) {
            return Ok(Surface {
                origin: self.point(&s.origin),
                x,
                y,
                z,
                a: s.a.clone() * a.clone(),
                b: match s.kind {
                    Kind::Torus => s.b.clone() * a,
                    _ => s.b.clone(),
                },
                ..s.clone()
            });
        }
        if !matches!(s.kind, Kind::Cylinder | Kind::Cone) {
            let what = "a ball or a ring can only be scaled evenly so far";
            return Err(Error::InvalidInput(what));
        }
        let (grid, angles, out) = Grid::ring(AROUND.0, AROUND.1);
        let mut poles = Vec::new();
        for v in [v.0, v.1] {
            let (sin, cos) = s.b.clone().sin_cos();
            let (r, h) = match s.kind {
                Kind::Cylinder => (s.a.clone(), Var::from(v)),
                _ => (s.a.clone() + Var::from(v) * sin, Var::from(v) * cos),
            };
            for t in &angles {
                let (sin, cos) = t.sin_cos();
                let side = add(&scale(&s.x, &cos.into()), &scale(&s.y, &sin.into()));
                let ring = scale(&side, &(r.clone() * Var::from(out)));
                let p = add(&s.origin, &add(&ring, &scale(&s.z, &h)));
                poles.push(self.point(&p));
            }
        }
        Ok(Surface::spline(Arc::new(grid), poles))
    }
}

impl Solid {
    /// The solid after an affine map that keeps its handedness.
    pub fn mapped(&self, m: &Affine) -> Result<Solid> {
        let axes = m.axes.clone().map(|a| a.map(|v| v.v));
        let room = dot(&cross(&axes[0], &axes[1]), &axes[2]);
        let lengths: f64 = axes.iter().map(norm).product();
        if !lengths.is_finite() || room <= 1e-9 * lengths {
            return Err(Error::InvalidInput("a map must not flatten or mirror"));
        }
        let mut out = self.clone();
        for (i, record) in out.surfaces.iter_mut().enumerate() {
            let old = &self.surfaces[i].shape;
            // The stretch of the surface that its edges use.
            let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
            for e in self
                .edges
                .iter()
                .filter(|e| e.on.contains(&i) || e.between.contains(&i))
            {
                for t in Self::spans(e) {
                    let v = old.project(&self.sample(e, t)?.p).v;
                    (lo, hi) = (lo.min(v), hi.max(v));
                }
            }
            for f in self.faces.iter().filter(|f| f.surface == i) {
                if let Some(tip) = self.tip_of(f)? {
                    (lo, hi) = (lo.min(tip), hi.max(tip));
                }
            }
            if let Some(tip) = old.tip() {
                let margin = 0.11 * (hi - lo);
                if lo - margin < tip && hi + margin > tip {
                    let what = "a cone with its tip can only be scaled evenly so far";
                    if m.surface(&record.source, (lo, hi))?.kind == Kind::Spline {
                        return Err(Error::InvalidInput(what));
                    }
                }
            }
            record.source = m.surface(&record.source, (lo, hi))?;
            record.shape = record.source.value();
        }
        let enclose = |b: &Bounds| {
            let mut out = Bounds::empty();
            b.corners()
                .iter()
                .for_each(|c| out.include(&m.plain(c), 0.0));
            out
        };
        out.bounds = enclose(&self.bounds);
        let size = out.bounds.diagonal();
        out.vertices.iter_mut().for_each(|v| v.p = m.plain(&v.p));
        for (e, old) in out.edges.iter_mut().zip(&self.edges) {
            let [a, b] = e.on.map(|s| &out.surfaces[s].shape);
            let mut spans = Self::spans(old);
            if old.ends.is_none() {
                // A closed edge keeps its whole curve.
                spans = old.curve.nodes.iter().map(|n| n.t).collect();
            }
            let at = |t: f64| -> Result<(P, P)> {
                let s = self.sample(old, t)?;
                let tip = add(&s.p, &s.tangent);
                let way = crate::vec3::sub(&m.plain(&tip), &m.plain(&s.p));
                Ok((m.plain(&s.p), unit(&way)))
            };
            let curve = Curve::fitted(a, b, &at, &spans, old.ends.is_none(), CURVE_TOL * size)?;
            e.range = (0.0, curve.length());
            e.curve = Arc::new(curve);
        }
        for f in &mut out.faces {
            f.bounds = enclose(&f.bounds);
        }
        out.kinks = self.kinks.iter().map(Kink::clone).collect();
        out.history = None;
        out.clear_poles()?;
        out.check()?;
        Ok(out)
    }
}
