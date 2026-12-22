//! Numbers that geometry can be evaluated on: plain, or carrying derivatives.

use std::fmt::Debug;
use std::ops::{Add, Div, Mul, Neg, Sub};

pub trait Real:
    Clone
    + Debug
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Div<Output = Self>
    + Neg<Output = Self>
{
    fn cst(v: f64) -> Self;
    fn val(&self) -> f64;
    fn sqrt(self) -> Self;
    fn sin_cos(self) -> (Self, Self);
    fn atan2(self, x: Self) -> Self;
}

impl Real for f64 {
    fn cst(v: f64) -> Self {
        v
    }
    fn val(&self) -> f64 {
        *self
    }
    fn sqrt(self) -> Self {
        f64::sqrt(self)
    }
    fn sin_cos(self) -> (Self, Self) {
        f64::sin_cos(self)
    }
    fn atan2(self, x: Self) -> Self {
        f64::atan2(self, x)
    }
}

/// A value with `N` derivatives. Nesting two gives mixed second derivatives.
#[derive(Clone, Copy, Debug)]
pub struct Jet<T, const N: usize> {
    pub v: T,
    pub d: [T; N],
}

impl<T: Real, const N: usize> Jet<T, N> {
    pub fn variable(v: T, i: usize) -> Self {
        let d = std::array::from_fn(|k| T::cst(if k == i { 1.0 } else { 0.0 }));
        Jet { v, d }
    }

    /// Apply a function with value `v` and derivative `slope`.
    fn chain(self, v: T, slope: T) -> Self {
        Jet {
            v,
            d: self.d.map(|d| d * slope.clone()),
        }
    }

    fn zip(self, o: Self, v: T, f: impl Fn(T, T) -> T) -> Self {
        let mut rhs = o.d.into_iter();
        let d = self.d.map(|a| f(a, rhs.next().unwrap()));
        Jet { v, d }
    }
}

impl<T: Real, const N: usize> Add for Jet<T, N> {
    type Output = Self;
    fn add(self, o: Self) -> Self {
        let v = self.v.clone() + o.v.clone();
        self.zip(o, v, |a, b| a + b)
    }
}
impl<T: Real, const N: usize> Sub for Jet<T, N> {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        let v = self.v.clone() - o.v.clone();
        self.zip(o, v, |a, b| a - b)
    }
}
#[allow(clippy::suspicious_arithmetic_impl)]
impl<T: Real, const N: usize> Mul for Jet<T, N> {
    type Output = Self;
    fn mul(self, o: Self) -> Self {
        let (x, y) = (self.v.clone(), o.v.clone());
        self.zip(o, x.clone() * y.clone(), |a, b| {
            a * y.clone() + b * x.clone()
        })
    }
}
#[allow(clippy::suspicious_arithmetic_impl)]
impl<T: Real, const N: usize> Div for Jet<T, N> {
    type Output = Self;
    fn div(self, o: Self) -> Self {
        let y = o.v.clone();
        let q = self.v.clone() / y.clone();
        self.zip(o, q.clone(), |a, b| (a - b * q.clone()) / y.clone())
    }
}
impl<T: Real, const N: usize> Neg for Jet<T, N> {
    type Output = Self;
    fn neg(self) -> Self {
        Jet {
            v: -self.v,
            d: self.d.map(|d| -d),
        }
    }
}

impl<T: Real, const N: usize> Real for Jet<T, N> {
    fn cst(v: f64) -> Self {
        Jet {
            v: T::cst(v),
            d: std::array::from_fn(|_| T::cst(0.0)),
        }
    }
    fn val(&self) -> f64 {
        self.v.val()
    }
    fn sqrt(self) -> Self {
        let r = self.v.clone().sqrt();
        self.chain(r.clone(), T::cst(0.5) / r)
    }
    fn sin_cos(self) -> (Self, Self) {
        let (s, c) = self.v.clone().sin_cos();
        (self.clone().chain(s.clone(), c.clone()), self.chain(c, -s))
    }
    fn atan2(self, x: Self) -> Self {
        let (a, b) = (self.v.clone(), x.v.clone());
        let n = a.clone() * a.clone() + b.clone() * b.clone();
        self.zip(x, a.clone().atan2(b.clone()), |da, db| {
            (da * b.clone() - db * a.clone()) / n.clone()
        })
    }
}

/// A construction value with its derivative for every design parameter. An
/// empty derivative list is a constant.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Var {
    pub v: f64,
    pub d: Vec<f64>,
}

impl Var {
    /// Independent design parameters with these values.
    pub fn parameters(values: &[f64]) -> Vec<Var> {
        (0..values.len())
            .map(|i| {
                let mut d = vec![0.0; values.len()];
                d[i] = 1.0;
                Var { v: values[i], d }
            })
            .collect()
    }

    fn combine(self, o: Var, v: f64, a: f64, b: f64) -> Var {
        let n = self.d.len().max(o.d.len());
        let at = |d: &[f64], i: usize| d.get(i).copied().unwrap_or(0.0);
        let d = (0..n)
            .map(|i| a * at(&self.d, i) + b * at(&o.d, i))
            .collect();
        Var { v, d }
    }

    fn chain(self, v: f64, slope: f64) -> Var {
        Var {
            v,
            d: self.d.into_iter().map(|d| d * slope).collect(),
        }
    }
}

impl From<f64> for Var {
    fn from(v: f64) -> Var {
        Var { v, d: Vec::new() }
    }
}
impl Add for Var {
    type Output = Var;
    fn add(self, o: Var) -> Var {
        let v = self.v + o.v;
        self.combine(o, v, 1.0, 1.0)
    }
}
impl Sub for Var {
    type Output = Var;
    fn sub(self, o: Var) -> Var {
        let v = self.v - o.v;
        self.combine(o, v, 1.0, -1.0)
    }
}
impl Mul for Var {
    type Output = Var;
    fn mul(self, o: Var) -> Var {
        let (x, y) = (self.v, o.v);
        self.combine(o, x * y, y, x)
    }
}
impl Div for Var {
    type Output = Var;
    fn div(self, o: Var) -> Var {
        let (q, y) = (self.v / o.v, o.v);
        self.combine(o, q, 1.0 / y, -q / y)
    }
}
impl Neg for Var {
    type Output = Var;
    fn neg(self) -> Var {
        let v = -self.v;
        self.chain(v, -1.0)
    }
}
impl Real for Var {
    fn cst(v: f64) -> Var {
        v.into()
    }
    fn val(&self) -> f64 {
        self.v
    }
    fn sqrt(self) -> Var {
        let r = self.v.sqrt();
        self.chain(r, 0.5 / r)
    }
    fn sin_cos(self) -> (Var, Var) {
        let (s, c) = self.v.sin_cos();
        (self.clone().chain(s, c), self.chain(c, -s))
    }
    fn atan2(self, x: Var) -> Var {
        let (a, b) = (self.v, x.v);
        let n = a * a + b * b;
        self.combine(x, a.atan2(b), b / n, -a / n)
    }
}
