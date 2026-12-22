//! Surfaces. Everything outside this file uses only the shared interface.

use crate::scalar::{Jet, Real, Var};
use crate::spline::{Grid, Tree};
use crate::vec3::{add, along, cross, dot, norm, scale, sub, Bounds, P, V3};
use std::f64::consts::{FRAC_PI_2, TAU};
use std::sync::Arc;

/// Numbers that define a surface with a frame: the frame and two dimensions.
const FRAME: usize = 14;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    Plane,
    /// Radius `a`.
    Cylinder,
    /// Radius `a` at `v = 0`, half-angle `b`. `v` is slant length.
    Cone,
    /// Radius `a`.
    Sphere,
    /// A tube of radius `b` around a circle of radius `a`. `u` goes around the
    /// axis, and `v` around the tube from its outermost point.
    Torus,
    /// Shaped by its net of poles. The frame is not used.
    Spline,
}

/// The poles of a freeform surface.
#[derive(Clone, Debug)]
pub struct Net<T = f64> {
    pub grid: Arc<Grid>,
    pub poles: Vec<V3<T>>,
    /// Present on plain numbers only.
    tree: Option<Arc<Tree>>,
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
    /// Where `v` starts on a torus, which closes in both directions.
    pub cut: f64,
    /// The `u` on that line of the point that says whether a face covers it.
    pub home: f64,
    pub net: Option<Net<T>>,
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

/// Position and tangents, with how they change with the surface parameters.
pub struct Motion {
    pub p: P,
    pub su: P,
    pub sv: P,
    /// Only the parameters that matter at this point.
    pub rates: Vec<Rate>,
}

/// Derivatives of position and tangents in one surface parameter.
pub struct Rate {
    pub param: usize,
    pub p: P,
    pub su: P,
    pub sv: P,
}

/// A change of place: turn or mirror, then scale, then shift.
#[derive(Clone, Debug)]
pub struct Placement<T = Var> {
    /// Rows of an orthogonal matrix.
    pub turn: [V3<T>; 3],
    /// Whether that matrix is a mirror image rather than a rotation.
    pub mirror: bool,
    /// Positive.
    pub scale: T,
    pub shift: V3<T>,
}

impl<T: Real> Placement<T> {
    pub fn turned(&self, v: &V3<T>) -> V3<T> {
        [0, 1, 2].map(|i| dot(&self.turn[i], v))
    }
    pub fn point(&self, p: &V3<T>) -> V3<T> {
        add(&scale(&self.turned(p), &self.scale), &self.shift)
    }
    pub fn value(&self) -> Placement<f64> {
        let plain = |v: &V3<T>| [0, 1, 2].map(|i| v[i].val());
        Placement {
            turn: [0, 1, 2].map(|i| plain(&self.turn[i])),
            mirror: self.mirror,
            scale: self.scale.val(),
            shift: plain(&self.shift),
        }
    }
}

impl<T: Real> Surface<T> {
    /// The defining map of every surface with a frame. Values and all
    /// derivatives come from this function.
    fn map(&self, u: T, v: T) -> V3<T> {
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
            Kind::Torus => {
                let (s, c) = u.sin_cos();
                let (sv, cv) = v.sin_cos();
                let r = self.a.clone() + cv * self.b.clone();
                (c * r.clone(), s * r, sv * self.b.clone())
            }
            Kind::Spline => unreachable!("a freeform surface is evaluated from its net"),
        };
        let plane = add(&scale(&self.x, &i), &scale(&self.y, &j));
        add(&self.origin, &add(&plane, &scale(&self.z, &k)))
    }

    /// A freeform surface from its poles.
    pub fn spline(grid: Arc<Grid>, poles: Vec<V3<T>>) -> Self {
        let zero = || std::array::from_fn(|_| T::cst(0.0));
        Surface {
            kind: Kind::Spline,
            origin: poles[0].clone(),
            x: zero(),
            y: zero(),
            z: zero(),
            a: T::cst(0.0),
            b: T::cst(0.0),
            cut: 0.0,
            home: 0.0,
            net: Some(Net {
                grid,
                poles,
                tree: None,
            }),
        }
    }

    /// Every number that defines the surface.
    pub fn params(&self) -> Vec<T> {
        match &self.net {
            Some(n) => n.poles.iter().flatten().cloned().collect(),
            None => self.frame().to_vec(),
        }
    }

    /// The surface after a placement. Its normal keeps its side.
    pub fn placed(&self, m: &Placement<T>) -> Self {
        if let Some(n) = &self.net {
            let mut poles: Vec<V3<T>> = n.poles.iter().map(|p| m.point(p)).collect();
            if !m.mirror {
                return Self::spline(n.grid.clone(), poles);
            }
            // A mirror turns the normal around. So does walking `u` backwards.
            poles
                .chunks_mut(n.grid.count(0))
                .for_each(|row| row.reverse());
            return Self::spline(Arc::new(n.grid.reversed()), poles);
        }
        let y = m.turned(&self.y);
        Surface {
            origin: m.point(&self.origin),
            x: m.turned(&self.x),
            y: if m.mirror { y.map(|v| -v) } else { y },
            z: m.turned(&self.z),
            a: self.a.clone() * m.scale.clone(),
            b: match self.kind {
                Kind::Torus => self.b.clone() * m.scale.clone(),
                _ => self.b.clone(),
            },
            ..self.clone()
        }
    }

    fn frame(&self) -> [T; FRAME] {
        let frame = [&self.origin, &self.x, &self.y, &self.z];
        std::array::from_fn(|i| match i {
            12 => self.a.clone(),
            13 => self.b.clone(),
            _ => frame[i / 3][i % 3].clone(),
        })
    }

    fn from_frame(kind: Kind, p: [T; FRAME]) -> Self {
        let v = |k: usize| std::array::from_fn(|i| p[3 * k + i].clone());
        Surface {
            kind,
            origin: v(0),
            x: v(1),
            y: v(2),
            z: v(3),
            a: p[12].clone(),
            b: p[13].clone(),
            cut: 0.0,
            home: 0.0,
            net: None,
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
        if let Some(n) = &self.net {
            let poles: Vec<P> = n
                .poles
                .iter()
                .map(|p| [0, 1, 2].map(|i| p[i].val()))
                .collect();
            let tree = Tree::new((*n.grid).clone(), poles.clone());
            let mut out = Surface::spline(n.grid.clone(), poles);
            out.net.as_mut().unwrap().tree = Some(Arc::new(tree));
            return out;
        }
        Surface {
            cut: self.cut,
            home: self.home,
            ..Surface::from_frame(self.kind, self.frame().map(|p| p.val()))
        }
    }
}

/// How fast `u` changes when moving along `t` in the tangent plane.
pub fn u_rate(su: &P, sv: &P, t: &P) -> f64 {
    let (a, b, c) = (dot(su, su), dot(su, sv), dot(sv, sv));
    (dot(su, t) * c - dot(sv, t) * b) / (a * c - b * b)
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
    /// The net and its search tree, for a freeform surface.
    fn freeform(&self) -> Option<(&Net, &Tree)> {
        let n = self.net.as_ref()?;
        Some((n, n.tree.as_ref().expect("a plain surface has its tree")))
    }

    pub fn point(&self, u: f64, v: f64) -> P {
        match self.freeform() {
            Some((n, _)) => {
                let w = n.grid.weights(u, v);
                let sum = |s: P, (i, w): &(usize, [f64; 3])| along(&s, w[0], &n.poles[*i]);
                w.iter().fold([0.0; 3], sum)
            }
            None => self.map(u, v),
        }
    }

    /// The closest point of the surface. Far from a freeform surface the
    /// distance can be only a lower bound.
    pub fn project(&self, q: &P) -> Projection {
        if let Some((_, tree)) = self.freeform() {
            let f = tree.foot(q);
            return Projection {
                u: f.u,
                v: f.v,
                distance: f.distance,
                normal: f.normal,
            };
        }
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
            Kind::Torus => {
                let out = rho - self.a;
                let d = out.hypot(k);
                let (cv, sv) = if d > 0.0 {
                    (out / d, k / d)
                } else {
                    (1.0, 0.0)
                };
                let v = self.cut + (sv.atan2(cv) - self.cut).rem_euclid(TAU);
                (j.atan2(i), v, d - self.b, [c * cv, s * cv, sv])
            }
            Kind::Spline => unreachable!("handled above"),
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
        if let Some((_, tree)) = self.freeform() {
            return tree.normal_change(q, r);
        }
        let w = sub(q, &self.origin);
        let rho = dot(&w, &self.x).hypot(dot(&w, &self.y));
        match self.kind {
            Kind::Plane => 0.0,
            Kind::Cylinder => turn(r, rho),
            Kind::Cone => self.b.cos() * turn(r, rho),
            Kind::Sphere => turn(r, norm(&w)),
            // Around the axis, then around the tube.
            Kind::Torus => {
                let d = (rho - self.a).hypot(dot(&w, &self.z));
                (turn(r, rho) + turn(r, d)).min(2.0)
            }
            Kind::Spline => unreachable!("handled above"),
        }
    }

    /// Period of `u`, when the surface closes on itself.
    pub fn period(&self) -> Option<f64> {
        (!matches!(self.kind, Kind::Plane | Kind::Spline)).then_some(TAU)
    }

    /// Where integration in `v` starts, and the far end if `v` is bounded.
    pub fn v_range(&self) -> (f64, Option<f64>) {
        match self.kind {
            Kind::Sphere => (-FRAC_PI_2, Some(FRAC_PI_2)),
            Kind::Torus => (self.cut, Some(self.cut + TAU)),
            Kind::Spline => (self.breaks(1)[0], None),
            _ => (0.0, None),
        }
    }

    /// Whether `v` also returns to its start, as on a torus.
    pub fn closes_twice(&self) -> bool {
        self.kind == Kind::Torus
    }

    /// The `v` of the tip, if the surface runs to a point and ends there.
    pub fn tip(&self) -> Option<f64> {
        let cone = self.kind == Kind::Cone && self.b != 0.0;
        cone.then(|| -self.a / self.b.sin())
    }

    /// Whether `v` starts at a point or line that a face can contain.
    pub fn has_base(&self) -> bool {
        match self.kind {
            Kind::Sphere | Kind::Torus => true,
            Kind::Cone => self.b > 0.0,
            _ => false,
        }
    }

    /// A point where `v` starts, for a surface with a base.
    pub fn base_point(&self) -> P {
        self.point(self.home, self.tip().unwrap_or(self.v_range().0))
    }

    /// Parameters where the surface is not smooth to all orders.
    pub fn breaks(&self, k: usize) -> Vec<f64> {
        self.net.as_ref().map_or(vec![], |n| n.grid.breaks(k))
    }

    /// A box around the whole surface, if it is freeform.
    pub fn extent(&self) -> Option<Bounds> {
        self.freeform().map(|(_, tree)| tree.bounds())
    }

    /// Gauss points that integrate this surface's moments in `v`.
    pub fn v_order(&self) -> usize {
        match self.kind {
            Kind::Sphere => 24,
            Kind::Torus => 40,
            Kind::Spline => 10,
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
        let rho = dot(&w, &self.x).hypot(dot(&w, &self.y));
        match self.kind {
            Kind::Torus => rho.min(self.b),
            _ => rho,
        }
    }

    /// `u_delta` for `v`, which only a tube repeats.
    pub fn v_delta(&self, a: f64, b: f64) -> f64 {
        if self.closes_twice() {
            (a - b) - TAU * ((a - b) / TAU).round()
        } else {
            a - b
        }
    }

    /// Difference of two `u` values, taken the short way round.
    pub fn u_delta(&self, a: f64, b: f64) -> f64 {
        match self.period() {
            Some(t) => (a - b) - t * ((a - b) / t).round(),
            None => a - b,
        }
    }

    pub fn tangents(&self, u: f64, v: f64) -> (P, P) {
        if let Some((_, tree)) = self.freeform() {
            return tree.tangents(u, v);
        }
        let lift = Surface::from_frame(self.kind, self.frame().map(Jet::<f64, 2>::cst));
        let p = lift.map(Jet::variable(u, 0), Jet::variable(v, 1));
        let col = |k: usize| std::array::from_fn(|i| p[i].d[k]);
        (col(0), col(1))
    }

    pub fn motion(&self, u: f64, v: f64) -> Motion {
        if let Some((n, _)) = self.freeform() {
            let mut out = Motion {
                p: [0.0; 3],
                su: [0.0; 3],
                sv: [0.0; 3],
                rates: Vec::new(),
            };
            for (i, [w, wu, wv]) in n.grid.weights(u, v) {
                let pole = &n.poles[i];
                out.p = along(&out.p, w, pole);
                out.su = along(&out.su, wu, pole);
                out.sv = along(&out.sv, wv, pole);
                for k in 0..3 {
                    let axis = |w: f64| std::array::from_fn(|m| if m == k { w } else { 0.0 });
                    out.rates.push(Rate {
                        param: 3 * i + k,
                        p: axis(w),
                        su: axis(wu),
                        sv: axis(wv),
                    });
                }
            }
            return out;
        }
        type Inner = Jet<f64, FRAME>;
        let mut i = 0;
        let params = self.frame().map(|p| {
            i += 1;
            Jet::<Inner, 2>::from_inner(Inner::variable(p, i - 1))
        });
        let p = Surface::from_frame(self.kind, params).map(
            Jet::variable(Inner::cst(u), 0),
            Jet::variable(Inner::cst(v), 1),
        );
        let slopes = |f: &dyn Fn(usize) -> f64| -> P { std::array::from_fn(f) };
        Motion {
            p: slopes(&|i| p[i].v.v),
            su: slopes(&|i| p[i].d[0].v),
            sv: slopes(&|i| p[i].d[1].v),
            rates: (0..FRAME)
                .map(|k| Rate {
                    param: k,
                    p: slopes(&|i| p[i].v.d[k]),
                    su: slopes(&|i| p[i].d[0].d[k]),
                    sv: slopes(&|i| p[i].d[1].d[k]),
                })
                .collect(),
        }
    }
}

/// How a unit normal changes with position and with each surface parameter.
pub(crate) struct NormalMotion {
    pub n: P,
    pub nu: P,
    pub nv: P,
    pub rates: Vec<(usize, P)>,
}

impl Surface<f64> {
    /// The unit normal at a parameter and its derivatives.
    pub(crate) fn normal_motion(&self, u: f64, v: f64) -> NormalMotion {
        let zero = [0.0; 3];
        let axis = |k: usize, w: f64| std::array::from_fn(|m| if m == k { w } else { 0.0 });
        if let Some((net, _)) = self.freeform() {
            let weights = net.grid.weights2(u, v);
            let mut s = [zero; 6];
            for (i, w) in &weights {
                for (s, w) in s.iter_mut().zip(w) {
                    *s = along(s, *w, &net.poles[*i]);
                }
            }
            let [_, su, sv, suu, suv, svv] = s;
            let big = cross(&su, &sv);
            let size = norm(&big);
            let n = scale(&big, &(1.0 / size));
            let turn = |du: &P, dv: &P| {
                let d = add(&cross(du, &sv), &cross(&su, dv));
                scale(&along(&d, -dot(&n, &d), &n), &(1.0 / size))
            };
            let mut rates = Vec::new();
            for (i, w) in &weights {
                for k in 0..3 {
                    rates.push((3 * i + k, turn(&axis(k, w[1]), &axis(k, w[2]))));
                }
            }
            return NormalMotion {
                n,
                nu: turn(&suu, &suv),
                nv: turn(&suv, &svv),
                rates,
            };
        }
        let (su, cu) = u.sin_cos();
        // Components along x, y and z, then their rates in u, v and b.
        let zero3 = [0.0; 3];
        let [c, du, dv, db] = match self.kind {
            Kind::Plane => [[0.0, 0.0, 1.0], zero3, zero3, zero3],
            Kind::Cylinder => [[cu, su, 0.0], [-su, cu, 0.0], zero3, zero3],
            Kind::Cone => {
                let (sb, cb) = self.b.sin_cos();
                [
                    [cu * cb, su * cb, -sb],
                    [-su * cb, cu * cb, 0.0],
                    zero3,
                    [-cu * sb, -su * sb, -cb],
                ]
            }
            // A tube has the normal of a ball at the same angles.
            Kind::Sphere | Kind::Torus => {
                let (sv, cv) = v.sin_cos();
                [
                    [cu * cv, su * cv, sv],
                    [-su * cv, cu * cv, 0.0],
                    [-cu * sv, -su * sv, cv],
                    zero3,
                ]
            }
            Kind::Spline => unreachable!("handled above"),
        };
        let mix = |c: &P| -> P {
            std::array::from_fn(|m| c[0] * self.x[m] + c[1] * self.y[m] + c[2] * self.z[m])
        };
        let mut rates = Vec::new();
        for (i, w) in c.iter().enumerate() {
            rates.extend((0..3).map(|k| (3 * (i + 1) + k, axis(k, *w))));
        }
        rates.push((FRAME - 1, mix(&db)));
        NormalMotion {
            n: mix(&c),
            nu: mix(&du),
            nv: mix(&dv),
            rates,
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
