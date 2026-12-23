use std::collections::BTreeSet;

use serde::{Deserialize, Serialize};

use crate::error::CoreError;

/// A value and its derivative in one parameter.
#[derive(Clone, Copy, Debug)]
pub struct Dual {
    pub real: f64,
    pub dual: f64,
}

impl Dual {
    fn new(real: f64, dual: f64) -> Self {
        Self { real, dual }
    }
}

/// Expressions are read at slots. A slot below this is a parameter. The rest are
/// the solved values of constraint systems, in order.
pub const SOLVED: usize = 1 << (usize::BITS - 2);

/// Where an expression is evaluated.
#[derive(Clone, Copy, Debug)]
pub struct At<'a> {
    pub params: &'a [f64],
    /// Values found by constraint systems.
    pub solved: &'a [f64],
}

impl<'a> From<&'a [f64]> for At<'a> {
    fn from(params: &'a [f64]) -> Self {
        At {
            params,
            solved: &[],
        }
    }
}

impl At<'_> {
    fn param(&self, index: usize) -> Result<f64, CoreError> {
        let len = self.params.len();
        let v = self.params.get(index).copied();
        v.ok_or(CoreError::ParamIndexOutOfBounds { index, len })
    }

    fn solved(&self, index: usize) -> Result<f64, CoreError> {
        let v = self.solved.get(index).copied();
        v.ok_or_else(|| CoreError::InvalidSpec(format!("sketch value {index} is not solved")))
    }
}

/// Scalar expression tree evaluated natively in Rust for zero-GIL probe builds.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "op", rename_all = "snake_case")]
pub enum Expr {
    Const {
        value: f64,
    },
    Param {
        index: usize,
    },
    /// A value that a constraint system finds.
    Solved {
        index: usize,
    },
    Neg {
        a: Box<Expr>,
    },
    Add {
        a: Box<Expr>,
        b: Box<Expr>,
    },
    Sub {
        a: Box<Expr>,
        b: Box<Expr>,
    },
    Mul {
        a: Box<Expr>,
        b: Box<Expr>,
    },
    Div {
        a: Box<Expr>,
        b: Box<Expr>,
    },
    Pow {
        a: Box<Expr>,
        b: Box<Expr>,
    },
    Sin {
        a: Box<Expr>,
    },
    Cos {
        a: Box<Expr>,
    },
    Tan {
        a: Box<Expr>,
    },
    Asin {
        a: Box<Expr>,
    },
    Acos {
        a: Box<Expr>,
    },
    Atan {
        a: Box<Expr>,
    },
    Atan2 {
        y: Box<Expr>,
        x: Box<Expr>,
    },
    Exp {
        a: Box<Expr>,
    },
    Log {
        a: Box<Expr>,
    },
    Sqrt {
        a: Box<Expr>,
    },
    Abs {
        a: Box<Expr>,
    },
    Min {
        a: Box<Expr>,
        b: Box<Expr>,
    },
    Max {
        a: Box<Expr>,
        b: Box<Expr>,
    },
    Clamp {
        a: Box<Expr>,
        lo: Box<Expr>,
        hi: Box<Expr>,
    },
}

impl Expr {
    pub fn constant(value: f64) -> Self {
        Self::Const { value }
    }

    pub fn param(index: usize) -> Self {
        Self::Param { index }
    }

    pub fn eval<'a>(&self, theta: impl Into<At<'a>>) -> Result<f64, CoreError> {
        let theta: At = theta.into();
        let val = match self {
            Expr::Const { value } => *value,
            Expr::Param { index } => theta.param(*index)?,
            Expr::Solved { index } => theta.solved(*index)?,
            Expr::Neg { a } => -a.eval(theta)?,
            Expr::Add { a, b } => a.eval(theta)? + b.eval(theta)?,
            Expr::Sub { a, b } => a.eval(theta)? - b.eval(theta)?,
            Expr::Mul { a, b } => a.eval(theta)? * b.eval(theta)?,
            Expr::Div { a, b } => {
                let denom = b.eval(theta)?;
                if denom == 0.0 {
                    return Err(CoreError::NonFiniteValue("division by zero".into()));
                }
                a.eval(theta)? / denom
            }
            Expr::Pow { a, b } => a.eval(theta)?.powf(b.eval(theta)?),
            Expr::Sin { a } => a.eval(theta)?.sin(),
            Expr::Cos { a } => a.eval(theta)?.cos(),
            Expr::Tan { a } => a.eval(theta)?.tan(),
            Expr::Asin { a } => {
                let x = a.eval(theta)?;
                if !(-1.0..=1.0).contains(&x) {
                    return Err(CoreError::NonFiniteValue(format!("asin domain error: {x}")));
                }
                x.asin()
            }
            Expr::Acos { a } => {
                let x = a.eval(theta)?;
                if !(-1.0..=1.0).contains(&x) {
                    return Err(CoreError::NonFiniteValue(format!("acos domain error: {x}")));
                }
                x.acos()
            }
            Expr::Atan { a } => a.eval(theta)?.atan(),
            Expr::Atan2 { y, x } => y.eval(theta)?.atan2(x.eval(theta)?),
            Expr::Exp { a } => a.eval(theta)?.exp(),
            Expr::Log { a } => {
                let x = a.eval(theta)?;
                if x <= 0.0 {
                    return Err(CoreError::NonFiniteValue(format!("log domain error: {x}")));
                }
                x.ln()
            }
            Expr::Sqrt { a } => {
                let x = a.eval(theta)?;
                if x < 0.0 {
                    return Err(CoreError::NonFiniteValue(format!("sqrt of negative {x}")));
                }
                x.sqrt()
            }
            Expr::Abs { a } => a.eval(theta)?.abs(),
            Expr::Min { a, b } => a.eval(theta)?.min(b.eval(theta)?),
            Expr::Max { a, b } => a.eval(theta)?.max(b.eval(theta)?),
            Expr::Clamp { a, lo, hi } => a.eval(theta)?.clamp(lo.eval(theta)?, hi.eval(theta)?),
        };
        if !val.is_finite() {
            return Err(CoreError::NonFiniteValue(format!("{val}")));
        }
        Ok(val)
    }

    /// Forward-mode dual evaluation returning the value and its derivative in one
    /// slot: a parameter, or from `SOLVED` on a solved value.
    ///
    /// Returns `Ok(None)` at non-differentiable kinks (e.g. exact `Min`/`Max`/`Clamp`
    /// tie with differing branch slopes, `Abs(0)` with nonzero slope, `Sqrt(0)` with
    /// nonzero slope, or `Pow(0, p)` with `p < 1`) so callers can cleanly fall back.
    pub fn eval_dual<'a>(
        &self,
        theta: impl Into<At<'a>>,
        param_idx: usize,
    ) -> Result<Option<Dual>, CoreError> {
        let theta: At = theta.into();
        let res = match self {
            Expr::Const { value } => Dual::new(*value, 0.0),
            Expr::Param { index } => {
                let v = theta.param(*index)?;
                Dual::new(v, if *index == param_idx { 1.0 } else { 0.0 })
            }
            Expr::Solved { index } => {
                let own = SOLVED + *index == param_idx;
                Dual::new(theta.solved(*index)?, if own { 1.0 } else { 0.0 })
            }
            Expr::Neg { a } => {
                let Some(da) = a.eval_dual(theta, param_idx)? else {
                    return Ok(None);
                };
                Dual::new(-da.real, -da.dual)
            }
            Expr::Add { a, b } => {
                let (Some(da), Some(db)) = (
                    a.eval_dual(theta, param_idx)?,
                    b.eval_dual(theta, param_idx)?,
                ) else {
                    return Ok(None);
                };
                Dual::new(da.real + db.real, da.dual + db.dual)
            }
            Expr::Sub { a, b } => {
                let (Some(da), Some(db)) = (
                    a.eval_dual(theta, param_idx)?,
                    b.eval_dual(theta, param_idx)?,
                ) else {
                    return Ok(None);
                };
                Dual::new(da.real - db.real, da.dual - db.dual)
            }
            Expr::Mul { a, b } => {
                let (Some(da), Some(db)) = (
                    a.eval_dual(theta, param_idx)?,
                    b.eval_dual(theta, param_idx)?,
                ) else {
                    return Ok(None);
                };
                Dual::new(da.real * db.real, da.dual * db.real + da.real * db.dual)
            }
            Expr::Div { a, b } => {
                let (Some(da), Some(db)) = (
                    a.eval_dual(theta, param_idx)?,
                    b.eval_dual(theta, param_idx)?,
                ) else {
                    return Ok(None);
                };
                if db.real == 0.0 {
                    return Err(CoreError::NonFiniteValue("division by zero".into()));
                }
                let q = da.real / db.real;
                Dual::new(q, (da.dual - q * db.dual) / db.real)
            }
            Expr::Pow { a, b } => {
                let (Some(da), Some(db)) = (
                    a.eval_dual(theta, param_idx)?,
                    b.eval_dual(theta, param_idx)?,
                ) else {
                    return Ok(None);
                };
                let val = da.real.powf(db.real);
                let deriv = if da.dual == 0.0 && db.dual == 0.0 {
                    0.0
                } else if db.dual == 0.0 {
                    if da.real == 0.0 && db.real < 1.0 {
                        return Ok(None);
                    }
                    if db.real == 0.0 {
                        0.0
                    } else {
                        db.real * da.real.powf(db.real - 1.0) * da.dual
                    }
                } else {
                    if da.real <= 0.0 {
                        return Ok(None);
                    }
                    db.real * da.real.powf(db.real - 1.0) * da.dual + val * da.real.ln() * db.dual
                };
                Dual::new(val, deriv)
            }
            Expr::Sin { a } => {
                let Some(da) = a.eval_dual(theta, param_idx)? else {
                    return Ok(None);
                };
                Dual::new(da.real.sin(), da.dual * da.real.cos())
            }
            Expr::Cos { a } => {
                let Some(da) = a.eval_dual(theta, param_idx)? else {
                    return Ok(None);
                };
                Dual::new(da.real.cos(), -da.dual * da.real.sin())
            }
            Expr::Tan { a } => {
                let Some(da) = a.eval_dual(theta, param_idx)? else {
                    return Ok(None);
                };
                let c = da.real.cos();
                if c.abs() < 1e-15 {
                    return Err(CoreError::NonFiniteValue("tan pole".into()));
                }
                Dual::new(da.real.tan(), da.dual / (c * c))
            }
            Expr::Asin { a } => {
                let Some(da) = a.eval_dual(theta, param_idx)? else {
                    return Ok(None);
                };
                if !(-1.0..=1.0).contains(&da.real) {
                    return Err(CoreError::NonFiniteValue(format!(
                        "asin domain error: {}",
                        da.real
                    )));
                }
                let rem = 1.0 - da.real * da.real;
                if rem <= 1e-15 {
                    if da.dual == 0.0 {
                        Dual::new(da.real.asin(), 0.0)
                    } else {
                        return Ok(None);
                    }
                } else {
                    Dual::new(da.real.asin(), da.dual / rem.sqrt())
                }
            }
            Expr::Acos { a } => {
                let Some(da) = a.eval_dual(theta, param_idx)? else {
                    return Ok(None);
                };
                if !(-1.0..=1.0).contains(&da.real) {
                    return Err(CoreError::NonFiniteValue(format!(
                        "acos domain error: {}",
                        da.real
                    )));
                }
                let rem = 1.0 - da.real * da.real;
                if rem <= 1e-15 {
                    if da.dual == 0.0 {
                        Dual::new(da.real.acos(), 0.0)
                    } else {
                        return Ok(None);
                    }
                } else {
                    Dual::new(da.real.acos(), -da.dual / rem.sqrt())
                }
            }
            Expr::Atan { a } => {
                let Some(da) = a.eval_dual(theta, param_idx)? else {
                    return Ok(None);
                };
                Dual::new(da.real.atan(), da.dual / (1.0 + da.real * da.real))
            }
            Expr::Atan2 { y, x } => {
                let (Some(dy), Some(dx)) = (
                    y.eval_dual(theta, param_idx)?,
                    x.eval_dual(theta, param_idx)?,
                ) else {
                    return Ok(None);
                };
                let r2 = dx.real * dx.real + dy.real * dy.real;
                if r2 <= 1e-24 {
                    if dx.dual == 0.0 && dy.dual == 0.0 {
                        Dual::new(dy.real.atan2(dx.real), 0.0)
                    } else {
                        return Ok(None);
                    }
                } else {
                    Dual::new(
                        dy.real.atan2(dx.real),
                        (dx.real * dy.dual - dy.real * dx.dual) / r2,
                    )
                }
            }
            Expr::Exp { a } => {
                let Some(da) = a.eval_dual(theta, param_idx)? else {
                    return Ok(None);
                };
                let e = da.real.exp();
                Dual::new(e, e * da.dual)
            }
            Expr::Log { a } => {
                let Some(da) = a.eval_dual(theta, param_idx)? else {
                    return Ok(None);
                };
                if da.real <= 0.0 {
                    return Err(CoreError::NonFiniteValue(format!(
                        "log domain error: {}",
                        da.real
                    )));
                }
                Dual::new(da.real.ln(), da.dual / da.real)
            }
            Expr::Sqrt { a } => {
                let Some(da) = a.eval_dual(theta, param_idx)? else {
                    return Ok(None);
                };
                if da.real < 0.0 {
                    return Err(CoreError::NonFiniteValue(format!(
                        "sqrt of negative {}",
                        da.real
                    )));
                }
                if da.real == 0.0 {
                    if da.dual == 0.0 {
                        Dual::new(0.0, 0.0)
                    } else {
                        return Ok(None);
                    }
                } else {
                    let s = da.real.sqrt();
                    Dual::new(s, da.dual / (2.0 * s))
                }
            }
            Expr::Abs { a } => {
                let Some(da) = a.eval_dual(theta, param_idx)? else {
                    return Ok(None);
                };
                if da.real > 0.0 {
                    da
                } else if da.real < 0.0 {
                    Dual::new(-da.real, -da.dual)
                } else if da.dual == 0.0 {
                    Dual::new(0.0, 0.0)
                } else {
                    return Ok(None);
                }
            }
            Expr::Min { a, b } => {
                let (Some(da), Some(db)) = (
                    a.eval_dual(theta, param_idx)?,
                    b.eval_dual(theta, param_idx)?,
                ) else {
                    return Ok(None);
                };
                if da.real < db.real {
                    da
                } else if db.real < da.real {
                    db
                } else if (da.dual - db.dual).abs() <= 1e-12 {
                    da
                } else {
                    return Ok(None);
                }
            }
            Expr::Max { a, b } => {
                let (Some(da), Some(db)) = (
                    a.eval_dual(theta, param_idx)?,
                    b.eval_dual(theta, param_idx)?,
                ) else {
                    return Ok(None);
                };
                if da.real > db.real {
                    da
                } else if db.real > da.real {
                    db
                } else if (da.dual - db.dual).abs() <= 1e-12 {
                    da
                } else {
                    return Ok(None);
                }
            }
            Expr::Clamp { a, lo, hi } => {
                let (Some(da), Some(dlo), Some(dhi)) = (
                    a.eval_dual(theta, param_idx)?,
                    lo.eval_dual(theta, param_idx)?,
                    hi.eval_dual(theta, param_idx)?,
                ) else {
                    return Ok(None);
                };
                if da.real < dlo.real {
                    dlo
                } else if da.real > dhi.real {
                    dhi
                } else if (da.real == dlo.real && (da.dual - dlo.dual).abs() > 1e-12)
                    || (da.real == dhi.real && (da.dual - dhi.dual).abs() > 1e-12)
                {
                    return Ok(None);
                } else {
                    da
                }
            }
        };
        if !res.real.is_finite() || !res.dual.is_finite() {
            return Err(CoreError::NonFiniteValue(format!(
                "non-finite dual ({}, {})",
                res.real, res.dual
            )));
        }
        Ok(Some(res))
    }

    /// The slots an expression reads.
    pub fn collect_params(&self, used: &mut BTreeSet<usize>) {
        match self {
            Expr::Const { .. } => {}
            Expr::Solved { index } => {
                used.insert(SOLVED + *index);
            }
            Expr::Param { index } => {
                used.insert(*index);
            }
            Expr::Neg { a }
            | Expr::Sin { a }
            | Expr::Cos { a }
            | Expr::Tan { a }
            | Expr::Asin { a }
            | Expr::Acos { a }
            | Expr::Atan { a }
            | Expr::Exp { a }
            | Expr::Log { a }
            | Expr::Sqrt { a }
            | Expr::Abs { a } => a.collect_params(used),
            Expr::Add { a, b }
            | Expr::Sub { a, b }
            | Expr::Mul { a, b }
            | Expr::Div { a, b }
            | Expr::Pow { a, b }
            | Expr::Min { a, b }
            | Expr::Max { a, b } => {
                a.collect_params(used);
                b.collect_params(used);
            }
            Expr::Atan2 { y, x } => {
                y.collect_params(used);
                x.collect_params(used);
            }
            Expr::Clamp { a, lo, hi } => {
                a.collect_params(used);
                lo.collect_params(used);
                hi.collect_params(used);
            }
        }
    }
}

pub fn collect_vec3(exprs: &[Expr; 3], used: &mut BTreeSet<usize>) {
    for e in exprs {
        e.collect_params(used);
    }
}
