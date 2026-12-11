use std::collections::BTreeSet;

use serde::{Deserialize, Serialize};

use crate::error::CoreError;

/// Scalar expression tree evaluated natively in Rust for zero-GIL probe builds.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(tag = "op", rename_all = "snake_case")]
pub enum Expr {
    Const { value: f64 },
    Param { index: usize },
    Neg { a: Box<Expr> },
    Add { a: Box<Expr>, b: Box<Expr> },
    Sub { a: Box<Expr>, b: Box<Expr> },
    Mul { a: Box<Expr>, b: Box<Expr> },
    Div { a: Box<Expr>, b: Box<Expr> },
    Pow { a: Box<Expr>, b: Box<Expr> },
    Sin { a: Box<Expr> },
    Cos { a: Box<Expr> },
    Tan { a: Box<Expr> },
    Asin { a: Box<Expr> },
    Acos { a: Box<Expr> },
    Atan { a: Box<Expr> },
    Atan2 { y: Box<Expr>, x: Box<Expr> },
    Exp { a: Box<Expr> },
    Log { a: Box<Expr> },
    Sqrt { a: Box<Expr> },
    Abs { a: Box<Expr> },
    Min { a: Box<Expr>, b: Box<Expr> },
    Max { a: Box<Expr>, b: Box<Expr> },
    Clamp { a: Box<Expr>, lo: Box<Expr>, hi: Box<Expr> },
}

impl Expr {
    pub fn constant(value: f64) -> Self {
        Self::Const { value }
    }

    pub fn param(index: usize) -> Self {
        Self::Param { index }
    }

    pub fn eval(&self, theta: &[f64]) -> Result<f64, CoreError> {
        let val = match self {
            Expr::Const { value } => *value,
            Expr::Param { index } => {
                *theta
                    .get(*index)
                    .ok_or(CoreError::ParamIndexOutOfBounds {
                        index: *index,
                        len: theta.len(),
                    })?
            }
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

    pub fn collect_params(&self, used: &mut BTreeSet<usize>) {
        match self {
            Expr::Const { .. } => {}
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

pub fn eval_vec3(exprs: &[Expr; 3], theta: &[f64]) -> Result<[f64; 3], CoreError> {
    Ok([
        exprs[0].eval(theta)?,
        exprs[1].eval(theta)?,
        exprs[2].eval(theta)?,
    ])
}

pub fn collect_vec3(exprs: &[Expr; 3], used: &mut BTreeSet<usize>) {
    for e in exprs {
        e.collect_params(used);
    }
}
