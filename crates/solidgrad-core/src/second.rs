//! Expressions with first and second derivatives in a few slots.

use crate::expr::{At, Expr, SOLVED};

/// A value, its gradient and its symmetric matrix of second derivatives.
#[derive(Clone, Debug)]
pub(crate) struct Second {
    pub v: f64,
    pub g: Vec<f64>,
    /// By rows.
    pub h: Vec<f64>,
}

impl Second {
    fn flat(v: f64, n: usize) -> Self {
        Second {
            v,
            g: vec![0.0; n],
            h: vec![0.0; n * n],
        }
    }

    fn moves(&self) -> bool {
        self.g.iter().chain(&self.h).any(|x| *x != 0.0)
    }

    /// A function of this with value `v` and these derivatives.
    fn chain(mut self, v: f64, first: f64, second: f64) -> Self {
        let n = self.g.len();
        for i in 0..n {
            for j in 0..n {
                let h = &mut self.h[i * n + j];
                *h = first * *h + second * self.g[i] * self.g[j];
            }
        }
        self.g.iter_mut().for_each(|g| *g *= first);
        self.v = v;
        self
    }

    /// A function of two values, from its derivatives in the first, the second,
    /// the first twice, both, and the second twice.
    fn join(&self, o: &Second, v: f64, d: [f64; 5]) -> Self {
        let n = self.g.len();
        let [a, b, aa, ab, bb] = d;
        let mut out = Second::flat(v, n);
        for i in 0..n {
            out.g[i] = a * self.g[i] + b * o.g[i];
            for j in 0..n {
                out.h[i * n + j] = a * self.h[i * n + j]
                    + b * o.h[i * n + j]
                    + aa * self.g[i] * self.g[j]
                    + ab * (self.g[i] * o.g[j] + o.g[i] * self.g[j])
                    + bb * o.g[i] * o.g[j];
            }
        }
        out
    }
}

/// Evaluate with derivatives in these slots. `None` where the value or one of
/// its derivatives does not exist.
pub(crate) fn second(e: &Expr, at: At, slots: &[usize]) -> Option<Second> {
    let n = slots.len();
    let get = |e: &Expr| second(e, at, slots);
    let slot = |k: usize, v: f64| {
        let mut out = Second::flat(v, n);
        if let Some(i) = slots.iter().position(|s| *s == k) {
            out.g[i] = 1.0;
        }
        out
    };
    let one = |a: Second, v: f64, first: f64, second: f64| {
        if a.moves() {
            a.chain(v, first, second)
        } else {
            Second::flat(v, n)
        }
    };
    let out = match e {
        Expr::Const { value } => Second::flat(*value, n),
        Expr::Param { index } => slot(*index, *at.params.get(*index)?),
        Expr::Solved { index } => slot(SOLVED + index, *at.solved.get(*index)?),
        Expr::Neg { a } => {
            let a = get(a)?;
            let v = -a.v;
            one(a, v, -1.0, 0.0)
        }
        Expr::Add { a, b } => {
            let (a, b) = (get(a)?, get(b)?);
            a.join(&b, a.v + b.v, [1.0, 1.0, 0.0, 0.0, 0.0])
        }
        Expr::Sub { a, b } => {
            let (a, b) = (get(a)?, get(b)?);
            a.join(&b, a.v - b.v, [1.0, -1.0, 0.0, 0.0, 0.0])
        }
        Expr::Mul { a, b } => {
            let (a, b) = (get(a)?, get(b)?);
            a.join(&b, a.v * b.v, [b.v, a.v, 0.0, 1.0, 0.0])
        }
        Expr::Div { a, b } => {
            let (a, b) = (get(a)?, get(b)?);
            let (q, r) = (a.v / b.v, 1.0 / b.v);
            a.join(&b, q, [r, -q * r, 0.0, -r * r, 2.0 * q * r * r])
        }
        Expr::Pow { a, b } => {
            let (a, b) = (get(a)?, get(b)?);
            let (x, p, v) = (a.v, b.v, a.v.powf(b.v));
            if b.moves() {
                let (l, r) = (x.ln(), p / x);
                let mixed = v * (l * r + 1.0 / x);
                a.join(
                    &b,
                    v,
                    [v * r, v * l, v * r * (p - 1.0) / x, mixed, v * l * l],
                )
            } else {
                // A factor of zero ends the series before a power of zero.
                let term = |f: f64, q: f64| if f == 0.0 { 0.0 } else { f * x.powf(q) };
                one(a, v, term(p, p - 1.0), term(p * (p - 1.0), p - 2.0))
            }
        }
        Expr::Sin { a } => {
            let a = get(a)?;
            let (s, c) = a.v.sin_cos();
            one(a, s, c, -s)
        }
        Expr::Cos { a } => {
            let a = get(a)?;
            let (s, c) = a.v.sin_cos();
            one(a, c, -s, -c)
        }
        Expr::Tan { a } => {
            let a = get(a)?;
            let t = a.v.tan();
            one(a, t, 1.0 + t * t, 2.0 * t * (1.0 + t * t))
        }
        Expr::Asin { a } => {
            let a = get(a)?;
            let (x, r) = (a.v, 1.0 / (1.0 - a.v * a.v).sqrt());
            one(a, x.asin(), r, x * r * r * r)
        }
        Expr::Acos { a } => {
            let a = get(a)?;
            let (x, r) = (a.v, 1.0 / (1.0 - a.v * a.v).sqrt());
            one(a, x.acos(), -r, -x * r * r * r)
        }
        Expr::Atan { a } => {
            let a = get(a)?;
            let (x, r) = (a.v, 1.0 / (1.0 + a.v * a.v));
            one(a, x.atan(), r, -2.0 * x * r * r)
        }
        Expr::Atan2 { y, x } => {
            let (y, x) = (get(y)?, get(x)?);
            let (b, a) = (y.v, x.v);
            let n = 1.0 / (a * a + b * b);
            let (twist, across) = (2.0 * a * b * n * n, (b * b - a * a) * n * n);
            y.join(&x, b.atan2(a), [a * n, -b * n, -twist, across, twist])
        }
        Expr::Exp { a } => {
            let a = get(a)?;
            let v = a.v.exp();
            one(a, v, v, v)
        }
        Expr::Log { a } => {
            let a = get(a)?;
            let (v, r) = (a.v.ln(), 1.0 / a.v);
            one(a, v, r, -r * r)
        }
        Expr::Sqrt { a } => {
            let a = get(a)?;
            let v = a.v.sqrt();
            one(a, v, 0.5 / v, -0.25 / (v * v * v))
        }
        Expr::Abs { a } => {
            let a = get(a)?;
            if a.v == 0.0 && a.moves() {
                return None;
            }
            let (v, way) = (a.v.abs(), 1f64.copysign(a.v));
            one(a, v, way, 0.0)
        }
        Expr::Min { a, b } | Expr::Max { a, b } => {
            let (a, b) = (get(a)?, get(b)?);
            if a.v == b.v && (a.moves() || b.moves()) {
                return None;
            }
            if (a.v < b.v) == matches!(e, Expr::Min { .. }) {
                a
            } else {
                b
            }
        }
        Expr::Clamp { a, lo, hi } => {
            let (a, lo, hi) = (get(a)?, get(lo)?, get(hi)?);
            if a.moves() && (a.v == lo.v || a.v == hi.v) {
                return None;
            }
            match () {
                _ if a.v < lo.v => lo,
                _ if a.v > hi.v => hi,
                _ => a,
            }
        }
    };
    let whole = out.g.iter().chain(&out.h).all(|x| x.is_finite());
    (whole && out.v.is_finite()).then_some(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn b(e: Expr) -> Box<Expr> {
        Box::new(e)
    }

    /// Every operation against differences of `eval_dual`.
    #[test]
    fn second_derivatives_match_differences_of_first() {
        let p = Expr::param;
        let k = Expr::constant;
        let mul = |a, c| Expr::Mul { a: b(a), b: b(c) };
        let add = |a, c| Expr::Add { a: b(a), b: b(c) };
        let mix = || add(mul(p(0), p(1)), mul(p(1), p(1)));
        let small = || mul(k(0.2), mix());
        let all = vec![
            Expr::Neg { a: b(mix()) },
            Expr::Sub {
                a: b(mix()),
                b: b(p(0)),
            },
            Expr::Div {
                a: b(p(0)),
                b: b(mix()),
            },
            Expr::Pow {
                a: b(mix()),
                b: b(p(0)),
            },
            Expr::Pow {
                a: b(mix()),
                b: b(k(2.0)),
            },
            Expr::Pow {
                a: b(mix()),
                b: b(k(1.0)),
            },
            Expr::Sin { a: b(mix()) },
            Expr::Cos { a: b(mix()) },
            Expr::Tan { a: b(small()) },
            Expr::Asin { a: b(small()) },
            Expr::Acos { a: b(small()) },
            Expr::Atan { a: b(mix()) },
            Expr::Atan2 {
                y: b(mix()),
                x: b(p(0)),
            },
            Expr::Exp { a: b(mix()) },
            Expr::Log { a: b(mix()) },
            Expr::Sqrt { a: b(mix()) },
            Expr::Abs {
                a: b(Expr::Neg { a: b(mix()) }),
            },
            Expr::Min {
                a: b(mix()),
                b: b(p(0)),
            },
            Expr::Max {
                a: b(mix()),
                b: b(p(0)),
            },
            Expr::Clamp {
                a: b(mix()),
                lo: b(p(0)),
                hi: b(k(9.0)),
            },
        ];
        let at = [0.7, 1.1];
        for e in all {
            let s = second(&e, (&at[..]).into(), &[0, 1]).unwrap();
            assert!((s.v - e.eval(&at[..]).unwrap()).abs() < 1e-14, "{e:?}");
            for i in 0..2 {
                let first = |x: &[f64]| e.eval_dual(x, i).unwrap().unwrap().dual;
                assert!((s.g[i] - first(&at)).abs() < 1e-13, "{e:?}");
                for j in 0..2 {
                    let (mut up, mut down) = (at, at);
                    up[j] += 1e-5;
                    down[j] -= 1e-5;
                    let want = (first(&up) - first(&down)) / 2e-5;
                    assert!((s.h[i * 2 + j] - want).abs() < 1e-7, "{e:?} {i} {j}");
                }
            }
        }
    }
}
