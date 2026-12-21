//! Local scalar linearization for operation adapters. Record the partials
//! once at the evaluated inputs. Both directions use exactly the same edges.
//! Slot zero is a constant, followed by parameters in authored order.
use super::Expr;
use std::collections::HashMap;
use std::mem::{discriminant, Discriminant};
use tang::{Dual, Scalar};

#[derive(Clone, Copy)]
pub(super) struct Value {
    pub value: f64,
    pub slot: usize,
}

impl Value {
    pub fn constant(value: f64) -> Self {
        Self { value, slot: 0 }
    }
}

struct Step {
    inputs: [usize; 2],
    partials: [f64; 2],
}

// An authored scalar tree has no persistent IDs. Intern only within this
// evaluation, by operator and ordered children. Parameter slots disambiguate
// equal-valued inputs. Slot zero stores constants, including signed zeros.
#[derive(Hash, Eq, PartialEq)]
struct Key(Discriminant<Expr>, [(usize, u64); 2]);

impl Key {
    fn new(e: &Expr, a: Value, b: Value) -> Self {
        Self(discriminant(e), [a, b].map(|v| (v.slot, v.value.to_bits())))
    }
}

pub(super) struct Linearization {
    params: usize,
    steps: Vec<Step>,
    expressions: Option<HashMap<Key, Value>>,
}

impl Linearization {
    pub fn new(params: usize) -> Self {
        Self {
            params,
            steps: Vec::new(),
            expressions: None,
        }
    }

    pub fn shared(params: usize) -> Self {
        Self {
            expressions: Some(HashMap::new()),
            ..Self::new(params)
        }
    }

    pub fn finish(&mut self) {
        self.expressions = None;
    }

    fn record(&mut self, value: f64, a: Value, b: Value, partials: [f64; 2]) -> Value {
        if a.slot == 0 && b.slot == 0 {
            return Value::constant(value);
        }
        self.steps.push(Step {
            inputs: [a.slot, b.slot],
            partials,
        });
        Value {
            value,
            slot: self.params + self.steps.len(),
        }
    }

    pub fn add(&mut self, a: Value, b: Value) -> Value {
        self.record(a.value + b.value, a, b, [1., 1.])
    }

    pub fn sub(&mut self, a: Value, b: Value) -> Value {
        // A repeated input cancels structurally. Equal current values at
        // different input slots do not prove equal velocities.
        if a.slot == b.slot {
            return Value::constant(a.value - b.value);
        }
        self.record(a.value - b.value, a, b, [1., -1.])
    }

    pub fn mul(&mut self, a: Value, b: Value) -> Value {
        self.record(a.value * b.value, a, b, [b.value, a.value])
    }

    pub fn unary(&mut self, a: Value, f: impl FnOnce(Dual<f64>) -> Dual<f64>) -> Value {
        let y = f(Dual::new(a.value, 1.));
        self.record(y.real, a, Value::constant(0.), [y.dual, 0.])
    }

    /// Smooth subset used by the first adapters. Never silently interpret
    /// an unsupported branch as a constant, even for zero loss weights.
    pub fn expr(&mut self, e: &Expr, theta: &[f64]) -> Option<Value> {
        use Expr::*;
        let (a, b) = match e {
            Const { value } => return value.is_finite().then(|| Value::constant(*value)),
            Param { index } => {
                let value = *theta.get(*index)?;
                return value.is_finite().then_some(Value {
                    value,
                    slot: index + 1,
                });
            }
            Neg { a }
            | Sin { a }
            | Cos { a }
            | Tan { a }
            | Asin { a }
            | Acos { a }
            | Atan { a }
            | Exp { a }
            | Log { a }
            | Sqrt { a } => (self.expr(a, theta)?, Value::constant(0.)),
            Add { a, b } | Sub { a, b } | Mul { a, b } | Div { a, b } | Pow { a, b } => {
                (self.expr(a, theta)?, self.expr(b, theta)?)
            }
            Atan2 { y, x } => (self.expr(y, theta)?, self.expr(x, theta)?),
            _ => return None,
        };
        let key = Key::new(e, a, b);
        if let Some(&v) = self.expressions.as_ref().and_then(|m| m.get(&key)) {
            return Some(v);
        }
        let result = match e {
            Neg { .. } => self.unary(a, |d| -d),
            Sin { .. } => self.unary(a, |d| d.sin()),
            Cos { .. } => self.unary(a, |d| d.cos()),
            Tan { .. } => {
                let c = a.value.cos();
                if c.abs() < 1e-15 {
                    return None;
                }
                self.record(a.value.tan(), a, Value::constant(0.), [1. / (c * c), 0.])
            }
            Asin { .. } => {
                let rem = 1. - a.value * a.value;
                if a.value.abs() > 1. || (rem <= 1e-15 && a.slot != 0) {
                    return None;
                }
                let p = if a.slot == 0 { 0. } else { 1. / rem.sqrt() };
                self.record(a.value.asin(), a, Value::constant(0.), [p, 0.])
            }
            Acos { .. } => {
                let rem = 1. - a.value * a.value;
                if a.value.abs() > 1. || (rem <= 1e-15 && a.slot != 0) {
                    return None;
                }
                let p = if a.slot == 0 { 0. } else { -1. / rem.sqrt() };
                self.record(a.value.acos(), a, Value::constant(0.), [p, 0.])
            }
            Atan { .. } => self.record(
                a.value.atan(),
                a,
                Value::constant(0.),
                [1. / (1. + a.value * a.value), 0.],
            ),
            Atan2 { .. } => {
                let r2 = a.value * a.value + b.value * b.value;
                if r2 <= 1e-24 {
                    if a.slot == 0 && b.slot == 0 {
                        Value::constant(a.value.atan2(b.value))
                    } else {
                        return None;
                    }
                } else {
                    self.record(a.value.atan2(b.value), a, b, [b.value / r2, -a.value / r2])
                }
            }
            Exp { .. } => {
                let y = a.value.exp();
                self.record(y, a, Value::constant(0.), [y, 0.])
            }
            Log { .. } => {
                if a.value <= 0. {
                    return None;
                }
                self.record(a.value.ln(), a, Value::constant(0.), [1. / a.value, 0.])
            }
            Sqrt { .. } => {
                if a.value < 0. || (a.value == 0. && a.slot != 0) {
                    return None;
                }
                let s = a.value.sqrt();
                let p = if a.slot == 0 { 0. } else { 0.5 / s };
                self.record(s, a, Value::constant(0.), [p, 0.])
            }
            Add { .. } => self.add(a, b),
            Sub { .. } => self.sub(a, b),
            Mul { .. } => self.mul(a, b),
            Div { .. } => {
                if b.value == 0. {
                    return None;
                }
                let y = a.value / b.value;
                self.record(y, a, b, [1. / b.value, -y / b.value])
            }
            Pow { .. } => {
                let y = a.value.powf(b.value);
                if a.slot == 0 && b.slot == 0 {
                    Value::constant(y)
                } else if b.slot == 0 {
                    if a.value == 0. && b.value < 1. {
                        return None;
                    }
                    let pa = if b.value == 0. {
                        0.
                    } else {
                        b.value * a.value.powf(b.value - 1.)
                    };
                    self.record(y, a, b, [pa, 0.])
                } else {
                    if a.value <= 0. {
                        return None;
                    }
                    let pa = b.value * a.value.powf(b.value - 1.);
                    let pb = y * a.value.ln();
                    self.record(y, a, b, [pa, pb])
                }
            }
            _ => return None,
        };
        if let Some(m) = &mut self.expressions {
            m.insert(key, result);
        }
        result.value.is_finite().then_some(result)
    }

    pub fn finite(&self) -> bool {
        self.steps
            .iter()
            .all(|s| s.partials.iter().all(|x| x.is_finite()))
    }

    pub fn forward(&self, direction: &[f64]) -> Vec<f64> {
        debug_assert_eq!(direction.len(), self.params);
        #[cfg(feature = "architecture-trace")]
        crate::trace::SCALAR_FORWARD
            .fetch_add(self.steps.len(), std::sync::atomic::Ordering::Relaxed);
        let mut rates = Vec::with_capacity(1 + self.params + self.steps.len());
        rates.push(0.);
        rates.extend_from_slice(direction);
        for step in &self.steps {
            let [a, b] = step.inputs;
            let [u, v] = step.partials;
            rates.push(u * rates[a] + v * rates[b]);
        }
        rates
    }

    /// Pull back a scalar loss or a motion constraint to parameter space.
    pub fn reverse(&self, seeds: &[(Value, f64)]) -> Vec<f64> {
        #[cfg(feature = "architecture-trace")]
        crate::trace::SCALAR_REVERSE
            .fetch_add(self.steps.len(), std::sync::atomic::Ordering::Relaxed);
        let mut adj = vec![0.; 1 + self.params + self.steps.len()];
        for &(output, weight) in seeds {
            adj[output.slot] += weight;
        }
        for (i, step) in self.steps.iter().enumerate().rev() {
            let g = adj[1 + self.params + i];
            for (slot, partial) in step.inputs.into_iter().zip(step.partials) {
                if slot != 0 {
                    adj[slot] += partial * g;
                }
            }
        }
        adj.truncate(self.params + 1);
        adj.remove(0);
        adj
    }
}
