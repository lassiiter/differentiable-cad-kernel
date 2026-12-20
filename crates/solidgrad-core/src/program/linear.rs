//! Local scalar linearization for operation adapters. Record the partials
//! once at the evaluated inputs. Both directions use exactly the same edges.
//! Slot zero is a constant, followed by parameters in authored order.
use super::Expr;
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

pub(super) struct Linearization {
    params: usize,
    steps: Vec<Step>,
}

impl Linearization {
    pub fn new(params: usize) -> Self {
        Self {
            params,
            steps: Vec::new(),
        }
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
        let result = match e {
            Const { value } => Value::constant(*value),
            Param { index } => Value {
                value: *theta.get(*index)?,
                slot: index + 1,
            },
            Neg { a } | Sin { a } | Cos { a } => {
                let x = self.expr(a, theta)?;
                self.unary(x, |d| match e {
                    Neg { .. } => -d,
                    Sin { .. } => d.sin(),
                    _ => d.cos(),
                })
            }
            Add { a, b } | Sub { a, b } | Mul { a, b } | Div { a, b } => {
                let a = self.expr(a, theta)?;
                let b = self.expr(b, theta)?;
                match e {
                    Add { .. } => self.add(a, b),
                    Sub { .. } => self.sub(a, b),
                    Mul { .. } => self.mul(a, b),
                    _ => {
                        let y = a.value / b.value;
                        self.record(y, a, b, [1. / b.value, -y / b.value])
                    }
                }
            }
            _ => return None,
        };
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
