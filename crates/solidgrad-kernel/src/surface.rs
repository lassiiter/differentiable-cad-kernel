//! Surfaces. Everything outside this file uses only the shared interface.

use crate::scalar::{Jet, Real};
use crate::vec3::{add, cross, dot, norm, scale, sub, P, V3};
use std::f64::consts::{FRAC_PI_2, TAU};

/// Numbers that define a surface: a frame and up to two dimensions.
pub const PARAMS: usize = 14;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    Plane,
    /// Radius `a`.
    Cylinder,
    /// Radius `a` at `v = 0`, half-angle `b`. `v` is slant length.
    Cone,
    /// Radius `a`.
    Sphere,
}

/// A surface in the right-handed frame `x, y, z` at `origin`.
#[derive(Clone, Debug)]
pub struct Surface<T = f64> {
    pub kind: Kind,
    pub origin: V3<T>,
    pub x: V3<T>,
    pub y: V3<T>,
    pub z: V3<T>,
    pub a: T,
    pub b: T,
}

/// The closest point of a surface.
#[derive(Clone, Copy, Debug)]
pub struct Projection {
    pub u: f64,
    pub v: f64,
    /// Signed distance, positive on the side the normal points to.
    pub distance: f64,
    pub normal: P,
}

/// Position and tangents, each with its derivative in every surface parameter.
pub struct Motion {
    pub p: P,
    pub su: P,
    pub sv: P,
    pub dp: [P; PARAMS],
    pub dsu: [P; PARAMS],
    pub dsv: [P; PARAMS],
}

impl<T: Real> Surface<T> {
    /// The defining map. Values and all derivatives come from this function.
    pub fn point(&self, u: T, v: T) -> V3<T> {
        let (i, j, k) = match self.kind {
            Kind::Plane => (u, v, T::cst(0.0)),
            Kind::Cylinder => {
                let (s, c) = u.sin_cos();
                (c * self.a.clone(), s * self.a.clone(), v)
            }
            Kind::Cone => {
                let (s, c) = u.sin_cos();
                let (sb, cb) = self.b.clone().sin_cos();
                let r = self.a.clone() + v.clone() * sb;
                (c * r.clone(), s * r, v * cb)
            }
            Kind::Sphere => {
                let (s, c) = u.sin_cos();
                let (sv, cv) = v.sin_cos();
                let r = cv * self.a.clone();
                (c * r.clone(), s * r, sv * self.a.clone())
            }
        };
        let plane = add(&scale(&self.x, &i), &scale(&self.y, &j));
        add(&self.origin, &add(&plane, &scale(&self.z, &k)))
    }

    pub fn params(&self) -> [T; PARAMS] {
        let frame = [&self.origin, &self.x, &self.y, &self.z];
        std::array::from_fn(|i| match i {
            12 => self.a.clone(),
            13 => self.b.clone(),
            _ => frame[i / 3][i % 3].clone(),
        })
    }

    pub fn from_params(kind: Kind, p: [T; PARAMS]) -> Self {
        let v = |k: usize| std::array::from_fn(|i| p[3 * k + i].clone());
        Surface {
            kind,
            origin: v(0),
            x: v(1),
            y: v(2),
            z: v(3),
            a: p[12].clone(),
            b: p[13].clone(),
        }
    }

    /// The same shape with its coordinates turned by a constant rotation. Rows
    /// of `r` are the new axes in the old frame. Only a sphere allows this.
    pub fn turned(&self, r: &[P; 3]) -> Self {
        let axis = |w: &P| {
            let part = |a: &V3<T>, k: f64| scale(a, &T::cst(k));
            add(
                &add(&part(&self.x, w[0]), &part(&self.y, w[1])),
                &part(&self.z, w[2]),
            )
        };
        Surface {
            x: axis(&r[0]),
            y: axis(&r[1]),
            z: axis(&r[2]),
            ..self.clone()
        }
    }

    pub fn value(&self) -> Surface<f64> {
        Surface::from_params(self.kind, self.params().map(|p| p.val()))
    }
}

/// How far a unit vector can turn when its foot moves `r` at distance `d`
/// from the centre it points away from.
fn turn(r: f64, d: f64) -> f64 {
    if r < d {
        2.0 * (0.5 * (r / d).asin()).sin()
    } else {
        2.0
    }
}

impl Surface<f64> {
    pub fn project(&self, q: &P) -> Projection {
        let w = sub(q, &self.origin);
        let (i, j, k) = (dot(&w, &self.x), dot(&w, &self.y), dot(&w, &self.z));
        let rho = i.hypot(j);
        let (c, s) = if rho > 0.0 {
            (i / rho, j / rho)
        } else {
            (1.0, 0.0)
        };
        let (u, v, distance, n) = match self.kind {
            Kind::Plane => (i, j, k, [0.0, 0.0, 1.0]),
            Kind::Cylinder => (j.atan2(i), k, rho - self.a, [c, s, 0.0]),
            Kind::Cone => {
                let (sb, cb) = self.b.sin_cos();
                let r = rho - self.a;
                let n = [c * cb, s * cb, -sb];
                (j.atan2(i), r * sb + k * cb, r * cb - k * sb, n)
            }
            Kind::Sphere => {
                let d = norm(&w);
                let n = if d > 0.0 {
                    [i / d, j / d, k / d]
                } else {
                    [1.0, 0.0, 0.0]
                };
                (j.atan2(i), k.atan2(rho), d - self.a, n)
            }
        };
        let normal =
            std::array::from_fn(|m| n[0] * self.x[m] + n[1] * self.y[m] + n[2] * self.z[m]);
        Projection {
            u,
            v,
            distance,
            normal,
        }
    }

    /// Largest change of the projected normal within distance `r` of `q`.
    pub fn normal_change(&self, q: &P, r: f64) -> f64 {
        let w = sub(q, &self.origin);
        let rho = dot(&w, &self.x).hypot(dot(&w, &self.y));
        match self.kind {
            Kind::Plane => 0.0,
            Kind::Cylinder => turn(r, rho),
            Kind::Cone => self.b.cos() * turn(r, rho),
            Kind::Sphere => turn(r, norm(&w)),
        }
    }

    /// Period of `u`, when the surface closes on itself.
    pub fn period(&self) -> Option<f64> {
        (self.kind != Kind::Plane).then_some(TAU)
    }

    /// Where integration in `v` starts, and the far end if `v` is bounded.
    pub fn v_range(&self) -> (f64, Option<f64>) {
        match self.kind {
            Kind::Sphere => (-FRAC_PI_2, Some(FRAC_PI_2)),
            _ => (0.0, None),
        }
    }

    /// Gauss points that integrate this surface's moments in `v`.
    pub fn v_order(&self) -> usize {
        match self.kind {
            Kind::Sphere => 24,
            _ => 4,
        }
    }

    /// Distance over which `(u, v)` stays well behaved near `q`. It shrinks to
    /// zero where the coordinates have a pole.
    pub fn chart_scale(&self, q: &P) -> f64 {
        if self.period().is_none() {
            return f64::INFINITY;
        }
        let w = sub(q, &self.origin);
        dot(&w, &self.x).hypot(dot(&w, &self.y))
    }

    /// Difference of two `u` values, taken the short way round.
    pub fn u_delta(&self, a: f64, b: f64) -> f64 {
        match self.period() {
            Some(t) => (a - b) - t * ((a - b) / t).round(),
            None => a - b,
        }
    }

    pub fn tangents(&self, u: f64, v: f64) -> (P, P) {
        let lift = Surface::from_params(self.kind, self.params().map(Jet::<f64, 2>::cst));
        let p = lift.point(Jet::variable(u, 0), Jet::variable(v, 1));
        let col = |k: usize| std::array::from_fn(|i| p[i].d[k]);
        (col(0), col(1))
    }

    pub fn motion(&self, u: f64, v: f64) -> Motion {
        type Inner = Jet<f64, PARAMS>;
        let mut i = 0;
        let params = self.params().map(|p| {
            i += 1;
            Jet::<Inner, 2>::from_inner(Inner::variable(p, i - 1))
        });
        let p = Surface::from_params(self.kind, params).point(
            Jet::variable(Inner::cst(u), 0),
            Jet::variable(Inner::cst(v), 1),
        );
        let grid = |f: &dyn Fn(usize) -> Inner| -> [P; PARAMS] {
            let c: [Inner; 3] = std::array::from_fn(f);
            std::array::from_fn(|k| std::array::from_fn(|i| c[i].d[k]))
        };
        Motion {
            p: std::array::from_fn(|i| p[i].v.v),
            su: std::array::from_fn(|i| p[i].d[0].v),
            sv: std::array::from_fn(|i| p[i].d[1].v),
            dp: grid(&|i| p[i].v),
            dsu: grid(&|i| p[i].d[0]),
            dsv: grid(&|i| p[i].d[1]),
        }
    }
}

impl Motion {
    pub fn area_vector(&self) -> P {
        cross(&self.su, &self.sv)
    }
}

impl<const N: usize> Jet<Jet<f64, N>, 2> {
    fn from_inner(v: Jet<f64, N>) -> Self {
        Jet {
            v,
            d: [Jet::cst(0.0); 2],
        }
    }
}
