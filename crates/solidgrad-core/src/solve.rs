//! Constraint systems: values found from equations, with their derivatives.
//!
//! A solution is the closest one to the values that were drawn, among those
//! nearby. That fixes whatever the equations leave free, and it makes the
//! solution and its derivatives independent of the path the solver took. The
//! derivatives come from the equations at the solution. Nothing is probed.

use std::collections::BTreeSet;

use crate::error::CoreError;
use crate::evaluate::Values;
use crate::expr::{At, Expr, SOLVED};
use crate::program::{Program, SystemSpec};
use crate::second::{second, Second};

/// Residuals count as zero below this share of the size of the values.
const ZERO: f64 = 1e-11;
/// An equation says nothing new if this little of its unit gradient is left
/// beside the equations before it.
const REPEATS: f64 = 1e-9;
/// It says something new if at least this much is left. In between, solutions
/// are about to appear or vanish, and neither answer can be trusted.
const NEW: f64 = 1e-5;

/// With more equations than this, a conflict is not narrowed down.
const MANY: usize = 60;

/// What the equations of one system leave open.
#[derive(Clone, Debug)]
pub struct Freedom {
    /// Which system of the program.
    pub system: usize,
    /// How many values could change independently with every equation kept.
    pub free: usize,
    /// Equations that follow from the ones before them.
    pub redundant: Vec<String>,
}

/// The values that a program's constraint systems find.
#[derive(Clone, Debug, Default)]
pub struct Solved {
    /// By number. Those that the output does not depend on are not finite.
    pub values: Vec<f64>,
    /// The derivatives of each value in every parameter.
    pub rates: Vec<Vec<f64>>,
    /// Parameters that cannot move alone in both directions with every equation kept.
    pub kinks: BTreeSet<usize>,
    pub freedom: Vec<Freedom>,
}

/// Solve the constraint systems that a program's output depends on.
pub fn solve(program: &Program, theta: &[f64]) -> Result<Solved, CoreError> {
    let spec = program.spec();
    if theta.len() != spec.num_params {
        return Err(CoreError::ParamCountMismatch {
            expected: spec.num_params,
            got: theta.len(),
        });
    }
    let count = spec.systems.iter().map(|s| s.unknowns.len()).sum();
    let mut out = Solved {
        values: vec![f64::NAN; count],
        rates: vec![vec![]; count],
        ..Default::default()
    };
    for (k, system) in spec.systems.iter().enumerate() {
        if program.needs_system(k) {
            System::new(system, theta, &out)?.solve(k, &mut out)?;
        }
    }
    Ok(out)
}

#[derive(Clone)]
struct Equation<'a> {
    name: &'a str,
    zero: &'a Expr,
    /// The slots it reads, and which unknown each one is.
    slots: Vec<usize>,
    unknown: Vec<Option<usize>>,
}

#[derive(Clone)]
struct System<'a> {
    theta: &'a [f64],
    /// Solved values of this system and those before it.
    values: Vec<f64>,
    /// The numbers of the unknowns.
    index: Vec<usize>,
    equations: Vec<Equation<'a>>,
    drawn: Vec<f64>,
    /// Derivatives of the drawn values, and the parameters without any.
    drawn_rates: Vec<Vec<f64>>,
    drawn_kinks: BTreeSet<usize>,
}

/// The equations at one point, each divided by the length of its gradient in
/// the unknowns. A residual is then about a distance to the nearest solution.
struct Local {
    parts: Vec<Second>,
    scale: Vec<f64>,
    miss: Vec<f64>,
    rows: Vec<Vec<f64>>,
}

impl Local {
    fn worst(&self) -> f64 {
        self.miss.iter().fold(0.0, |a, x| a.max(x.abs()))
    }
}

/// Orthonormal directions that the equations fix, and those they leave free.
struct Basis {
    /// Equations that say something new, and each as a sum of `fixed`.
    kept: Vec<usize>,
    lower: Vec<Vec<f64>>,
    /// The other equations, also as sums of `fixed`.
    repeats: Vec<(usize, Vec<f64>)>,
    /// An equation that is neither clearly new nor clearly a repeat.
    unclear: Option<usize>,
    fixed: Vec<Vec<f64>>,
    free: Vec<Vec<f64>>,
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
fn length(a: &[f64]) -> f64 {
    dot(a, a).sqrt()
}
fn axpy(to: &mut [f64], by: f64, a: &[f64]) {
    to.iter_mut().zip(a).for_each(|(t, x)| *t += by * x);
}
fn minus(a: &[f64], b: &[f64]) -> Vec<f64> {
    a.iter().zip(b).map(|(x, y)| x - y).collect()
}
fn biggest(a: &[f64]) -> f64 {
    a.iter().fold(0.0, |m, x| m.max(x.abs()))
}

/// Take the directions `q` out of `v`, and return how much of each it had.
fn project_out(v: &mut [f64], q: &[Vec<f64>]) -> Vec<f64> {
    let mut parts = vec![0.0; q.len()];
    // The second round removes what rounding left in the first.
    for _ in 0..2 {
        for (part, q) in parts.iter_mut().zip(q) {
            let along = dot(v, q);
            axpy(v, -along, q);
            *part += along;
        }
    }
    parts
}

impl Basis {
    fn new(rows: &[Vec<f64>], n: usize) -> Self {
        let mut out = Basis {
            kept: vec![],
            lower: vec![],
            repeats: vec![],
            unclear: None,
            fixed: vec![],
            free: vec![],
        };
        for (i, row) in rows.iter().enumerate() {
            let mut v = row.clone();
            let mut parts = project_out(&mut v, &out.fixed);
            let left = length(&v);
            if left < NEW {
                if left > REPEATS && out.unclear.is_none() {
                    out.unclear = Some(i);
                }
                out.repeats.push((i, parts));
                continue;
            }
            parts.push(left);
            out.kept.push(i);
            out.lower.push(parts);
            out.fixed.push(v.iter().map(|x| x / left).collect());
        }
        // Complete the basis with the axis that is furthest outside it.
        let mut all = out.fixed.clone();
        let mut outside = vec![1.0; n];
        for q in &all {
            outside.iter_mut().zip(q).for_each(|(o, x)| *o -= x * x);
        }
        while all.len() < n {
            let k = (0..n).max_by(|&a, &b| outside[a].total_cmp(&outside[b]));
            let mut v = vec![0.0; n];
            v[k.expect("there is an axis")] = 1.0;
            project_out(&mut v, &all);
            let len = length(&v);
            v.iter_mut().for_each(|x| *x /= len);
            outside.iter_mut().zip(&v).for_each(|(o, x)| *o -= x * x);
            out.free.push(v.clone());
            all.push(v);
        }
        out
    }

    /// The move within `fixed` that changes the kept equations by `by`.
    fn change(&self, by: &[f64]) -> Vec<f64> {
        let mut parts: Vec<f64> = Vec::new();
        for (row, b) in self.lower.iter().zip(by) {
            let known = dot(&parts, row);
            parts.push((b - known) / row[parts.len()]);
        }
        self.sum(&self.fixed, &parts)
    }

    /// Weights of the kept equations whose gradients add up to these parts.
    fn weights(&self, parts: &[f64]) -> Vec<f64> {
        let mut w = parts.to_vec();
        w.resize(self.kept.len(), 0.0);
        for i in (0..w.len()).rev() {
            w[i] /= self.lower[i][i];
            for j in 0..i {
                w[j] -= w[i] * self.lower[i][j];
            }
        }
        w
    }

    fn parts(&self, q: &[Vec<f64>], v: &[f64]) -> Vec<f64> {
        q.iter().map(|q| dot(q, v)).collect()
    }

    fn sum(&self, q: &[Vec<f64>], parts: &[f64]) -> Vec<f64> {
        let mut out = vec![0.0; q.first().map_or(0, |q| q.len())];
        q.iter().zip(parts).for_each(|(q, p)| axpy(&mut out, *p, q));
        out
    }
}

/// A square matrix as a lower triangle times its transpose.
struct Cholesky(Vec<Vec<f64>>);

impl Cholesky {
    /// `None` unless all pivots exceed `least`.
    fn new(a: &[Vec<f64>], least: f64) -> Option<Self> {
        let mut l: Vec<Vec<f64>> = Vec::with_capacity(a.len());
        for (i, a) in a.iter().enumerate() {
            let mut row = Vec::with_capacity(i + 1);
            for j in 0..i {
                let x = a[j] - dot(&row, &l[j]);
                row.push(x / l[j][j]);
            }
            let pivot = a[i] - dot(&row, &row);
            if pivot.is_nan() || pivot <= least {
                return None;
            }
            row.push(pivot.sqrt());
            l.push(row);
        }
        Some(Cholesky(l))
    }

    fn solve(&self, b: &[f64]) -> Vec<f64> {
        let l = &self.0;
        let mut x: Vec<f64> = Vec::with_capacity(b.len());
        for (i, b) in b.iter().enumerate() {
            let known = dot(&x, &l[i]);
            x.push((b - known) / l[i][i]);
        }
        for i in (0..x.len()).rev() {
            x[i] /= l[i][i];
            for j in 0..i {
                x[j] -= x[i] * l[i][j];
            }
        }
        x
    }
}

fn fail(text: String) -> CoreError {
    CoreError::CadBuild(format!("sketch constraints: {text}"))
}

/// Up to four names, for a message.
fn list(names: &[&str]) -> String {
    let some: Vec<String> = names.iter().take(4).map(|n| format!("`{n}`")).collect();
    let more = names.len().saturating_sub(4);
    match more {
        0 => some.join(", "),
        _ => format!("{} and {more} more", some.join(", ")),
    }
}

impl<'a> System<'a> {
    fn new(spec: &'a SystemSpec, theta: &'a [f64], before: &Solved) -> Result<Self, CoreError> {
        let mut read = Values::new(theta, before);
        read.kinks.clear();
        let index: Vec<usize> = spec.unknowns.iter().map(|u| u.index).collect();
        let drawn = spec.unknowns.iter().map(|u| read.get(&u.guess));
        let drawn: Vec<_> = drawn.collect::<Result<_, _>>()?;
        let drawn_kinks = read.kinks;
        let equations = spec.equations.iter().map(|e| {
            let mut slots = BTreeSet::new();
            e.zero.collect_params(&mut slots);
            let slots: Vec<usize> = slots.into_iter().collect();
            let own = |s: &usize| index.iter().position(|i| SOLVED + i == *s);
            Equation {
                name: &e.name,
                zero: &e.zero,
                unknown: slots.iter().map(own).collect(),
                slots,
            }
        });
        let rates = drawn.iter().map(|x| {
            let mut d = x.d.clone();
            d.resize(theta.len(), 0.0);
            d
        });
        Ok(System {
            theta,
            values: before.values.clone(),
            equations: equations.collect(),
            drawn_rates: rates.collect(),
            drawn: drawn.iter().map(|x| x.v).collect(),
            drawn_kinks,
            index,
        })
    }

    fn size(&self, x: &[f64]) -> f64 {
        let size = biggest(x).max(biggest(&self.drawn));
        if size > 0.0 {
            size
        } else {
            1.0
        }
    }

    /// Evaluate the equations, or say which one has no value or derivatives.
    fn local(&self, x: &[f64]) -> Result<Local, usize> {
        let mut values = self.values.clone();
        for (i, x) in self.index.iter().zip(x) {
            values[*i] = *x;
        }
        let at = At {
            params: self.theta,
            solved: &values,
        };
        let mut out = Local {
            parts: vec![],
            scale: vec![],
            miss: vec![],
            rows: vec![],
        };
        for (i, e) in self.equations.iter().enumerate() {
            let part = second(e.zero, at, &e.slots).ok_or(i)?;
            let mut row = vec![0.0; x.len()];
            for (g, u) in part.g.iter().zip(&e.unknown) {
                if let Some(u) = u {
                    row[*u] = *g;
                }
            }
            let len = length(&row);
            let scale = if len > 0.0 { 1.0 / len } else { 1.0 };
            row.iter_mut().for_each(|g| *g *= scale);
            out.miss.push(part.v * scale);
            out.scale.push(scale);
            out.rows.push(row);
            out.parts.push(part);
        }
        Ok(out)
    }

    /// A solution near `x`, by damped steps of least length. Equations that
    /// repeat others do no harm, and a step never overshoots what the
    /// derivatives can foresee, so the solution belongs to the start.
    fn reach(&self, x: Vec<f64>) -> Result<Vec<f64>, CoreError> {
        let here = self.local(&x).map_err(|i| {
            fail(format!(
                "`{}` has no direction to go in as drawn. Two of its points may be in one place",
                self.equations[i].name
            ))
        })?;
        self.descend(x, here).map_err(|here| self.conflict(&here))
    }

    /// The same equations without some of them.
    fn only(&self, kept: &[usize]) -> System<'a> {
        System {
            equations: kept.iter().map(|i| self.equations[*i].clone()).collect(),
            ..self.clone()
        }
    }

    fn solvable(&self) -> bool {
        let x = self.drawn.clone();
        self.local(&x)
            .is_ok_and(|here| self.descend(x, here).is_ok())
    }

    /// `reach` from a point where the equations are known. Fails with the
    /// equations where they come closest.
    fn descend(&self, mut x: Vec<f64>, mut here: Local) -> Result<Vec<f64>, Box<Local>> {
        let m = here.rows.len();
        let mut damp = 1e-3;
        for _ in 0..500 {
            let (size, worst) = (self.size(&x), here.worst());
            if worst <= 1e-15 * size {
                return Ok(x);
            }
            let total = dot(&here.miss, &here.miss);
            // Damping fades with the miss, so the last steps are Newton's.
            let mu = (damp * (total / (size * size)).min(1.0)).max(1e-13);
            let products = |(i, row): (usize, &Vec<f64>)| {
                let mut a: Vec<f64> = here.rows[..=i].iter().map(|r| dot(r, row)).collect();
                a[i] += mu;
                a
            };
            let a: Vec<_> = here.rows.iter().enumerate().map(products).collect();
            let mut step = vec![0.0; x.len()];
            if let Some(l) = Cholesky::new(&a, 0.0) {
                for (row, w) in here.rows.iter().zip(l.solve(&here.miss)) {
                    axpy(&mut step, -w, row);
                }
            }
            let left = |i: usize| here.miss[i] + dot(&here.rows[i], &step);
            let foreseen: f64 = (0..m).map(|i| left(i).powi(2)).sum();
            let mut next = x.clone();
            axpy(&mut next, 1.0, &step);
            let there = self.local(&next).ok();
            let found = there.as_ref().map(|t| {
                // Compare in the units of this point.
                let miss = |i: usize| t.parts[i].v * here.scale[i];
                (0..m).map(|i| miss(i).powi(2)).sum::<f64>()
            });
            let good = found.is_some_and(|f| f < total && total - f >= 0.25 * (total - foreseen));
            match there {
                Some(t) if good => {
                    (x, here) = (next, t);
                    damp = (damp * 0.2).max(1e-12);
                }
                _ if worst <= ZERO * size => return Ok(x),
                _ => {
                    damp *= 8.0;
                    if damp > 1e14 || length(&step) <= 1e-15 * size {
                        break;
                    }
                }
            }
        }
        if here.worst() <= ZERO * self.size(&x) {
            return Ok(x);
        }
        Err(Box::new(here))
    }

    /// Say which equations rule each other out.
    fn conflict(&self, here: &Local) -> CoreError {
        let off = |i: &usize| here.miss[*i].abs() > 1e-3 * here.worst();
        let mut left: Vec<usize> = (0..here.miss.len()).collect();
        if left.len() > MANY {
            left.retain(off);
        } else {
            // Leave out all that the rest cannot be solved without either.
            for i in 0..left.len() {
                let fewer: Vec<usize> = left.iter().copied().filter(|k| *k != i).collect();
                if !self.only(&fewer).solvable() {
                    left = fewer;
                }
            }
        }
        let mut names: Vec<&str> = left.iter().map(|i| self.equations[*i].name).collect();
        names.dedup();
        let verb = ["cannot all hold", "cannot hold"][(names.len() == 1) as usize];
        fail(format!("{} {verb} near the sketch as drawn", list(&names)))
    }

    /// The second derivatives of a sum of equations, in the unknowns.
    fn bend(&self, here: &Local, weights: &[(usize, f64)]) -> Vec<Vec<f64>> {
        let n = self.drawn.len();
        let mut out = vec![vec![0.0; n]; n];
        for (i, w) in weights {
            let e = &self.equations[*i];
            let (h, k) = (&here.parts[*i].h, e.slots.len());
            let own = || e.unknown.iter().enumerate();
            for (a, p) in own().filter_map(|(a, u)| Some((a, (*u)?))) {
                for (b, q) in own().filter_map(|(b, u)| Some((b, (*u)?))) {
                    out[p][q] += w * here.scale[*i] * h[a * k + b];
                }
            }
        }
        out
    }

    /// How a quadratic form acts within the free directions.
    fn within(&self, basis: &Basis, form: &[Vec<f64>]) -> Vec<Vec<f64>> {
        let turned = |z: &Vec<f64>| form.iter().map(|r| dot(r, z)).collect::<Vec<f64>>();
        let row = |z| basis.parts(&basis.free, &turned(z));
        basis.free.iter().map(row).collect()
    }

    /// The weights of the equations that hold the solution away from the drawn
    /// values, and the curvature of the distance to those along the solutions.
    fn pull(&self, x: &[f64], here: &Local, basis: &Basis) -> Pull {
        let gap = minus(&self.drawn, x);
        let weights = basis.weights(&basis.parts(&basis.fixed, &gap));
        let weights: Vec<_> = basis.kept.iter().copied().zip(weights).collect();
        let mut form = self.bend(here, &weights);
        form.iter_mut().enumerate().for_each(|(i, r)| r[i] += 1.0);
        let inner = self.within(basis, &form);
        Pull {
            toward: basis.parts(&basis.free, &gap),
            weights,
            form,
            inner,
        }
    }

    fn check(&self, x: &[f64]) -> Result<Local, CoreError> {
        self.local(x)
            .map_err(|i| fail(format!("`{}` has no derivatives", self.equations[i].name)))
    }

    /// Move along the solutions to the one closest to the drawn values.
    fn closest(&self, mut x: Vec<f64>) -> Result<Vec<f64>, CoreError> {
        for _ in 0..200 {
            let here = self.check(&x)?;
            let basis = Basis::new(&here.rows, x.len());
            if basis.free.is_empty() {
                return Ok(x);
            }
            let size = self.size(&x);
            let pull = self.pull(&x, &here, &basis);
            let parts = match Cholesky::new(&pull.inner, 1e-3) {
                Some(l) => l.solve(&pull.toward),
                None => pull.toward.clone(),
            };
            let mut step = basis.sum(&basis.free, &parts);
            let len = length(&step);
            if len <= 1e-14 * size {
                return Ok(x);
            }
            let far = length(&minus(&x, &self.drawn));
            let mut taken = None;
            for _ in 0..40 {
                let mut next = x.clone();
                axpy(&mut next, 1.0, &step);
                let there = self.local(&next).ok();
                if let Some(Ok(next)) = there.map(|t| self.descend(next, t)) {
                    if len <= 1e-7 * size || length(&minus(&next, &self.drawn)) < far {
                        taken = Some(next);
                        break;
                    }
                }
                step.iter_mut().for_each(|s| *s *= 0.5);
            }
            match taken {
                Some(next) => x = next,
                None => match basis.unclear {
                    Some(i) => return Err(self.touching(i)),
                    None => break,
                },
            }
            if len <= 1e-9 * size {
                // The error after a step is about the square of the step.
                return Ok(x);
            }
        }
        Err(fail(
            "the closest solution to the sketch as drawn is degenerate, such as a line \
             without length. Draw it nearer to what the constraints say"
                .into(),
        ))
    }

    fn touching(&self, i: usize) -> CoreError {
        fail(format!(
            "`{}` only just holds. A small change would leave two solutions or none",
            self.equations[i].name
        ))
    }

    fn solve(&self, system: usize, out: &mut Solved) -> Result<(), CoreError> {
        let x = self.closest(self.reach(self.drawn.clone())?)?;
        let here = self.check(&x)?;
        let (n, size) = (x.len(), self.size(&x));
        let basis = Basis::new(&here.rows, n);
        let name = |i: usize| self.equations[i].name;
        if let Some(i) = basis.unclear {
            return Err(self.touching(i));
        }
        for (i, parts) in &basis.repeats {
            // A true repeat holds all along the other equations' solutions. One
            // that only touches them bends away.
            let mut mix = vec![(*i, 1.0)];
            let weights = basis.weights(parts);
            mix.extend(basis.kept.iter().copied().zip(weights.iter().map(|w| -w)));
            let bend = self.within(&basis, &self.bend(&here, &mix));
            if bend.iter().any(|r| biggest(r) * size > 1e-5) {
                return Err(self.touching(*i));
            }
        }
        let pull = self.pull(&x, &here, &basis);
        let inner = Cholesky::new(&pull.inner, 1e-8).ok_or_else(|| {
            fail(
                "the sketch is drawn as close to one solution as to another. Draw it nearer to one"
                    .into(),
            )
        })?;

        // How far each equation moves off, and turns, as each parameter grows.
        let known = |i: usize, p: usize| -> Vec<(usize, f64)> {
            let e = &self.equations[i];
            let slots = e.slots.iter().zip(&e.unknown).enumerate();
            let outside = slots.filter(|(_, (_, u))| u.is_none());
            let rate = |s: usize| match s.checked_sub(SOLVED) {
                Some(k) => out.rates[k][p],
                None => (s == p) as u8 as f64,
            };
            let all = outside.map(|(a, (s, _))| (a, rate(*s)));
            all.filter(|(_, r)| *r != 0.0).collect()
        };
        let shift = |i: usize, moves: &[(usize, f64)]| -> f64 {
            let g = &here.parts[i].g;
            here.scale[i] * moves.iter().map(|(a, r)| g[*a] * r).sum::<f64>()
        };
        let mut rates = vec![vec![0.0; self.theta.len()]; n];
        let mut kinks = BTreeSet::new();
        for p in 0..self.theta.len() {
            let moves: Vec<_> = (0..self.equations.len()).map(|i| known(i, p)).collect();
            let drift: Vec<f64> = basis.kept.iter().map(|&i| -shift(i, &moves[i])).collect();
            let mut d = basis.change(&drift);
            d.resize(n, 0.0);
            if !basis.free.is_empty() {
                let mut push: Vec<f64> = self.drawn_rates.iter().map(|r| r[p]).collect();
                for (i, w) in &pull.weights {
                    let e = &self.equations[*i];
                    let (h, k) = (&here.parts[*i].h, e.slots.len());
                    for (b, u) in e.unknown.iter().enumerate() {
                        let turn = |(a, r): &(usize, f64)| h[a * k + b] * r;
                        if let Some(u) = u {
                            let turn: f64 = moves[*i].iter().map(turn).sum();
                            push[*u] -= w * here.scale[*i] * turn;
                        }
                    }
                }
                for (to, row) in push.iter_mut().zip(&pull.form) {
                    *to -= dot(row, &d);
                }
                let along = inner.solve(&basis.parts(&basis.free, &push));
                axpy(&mut d, 1.0, &basis.sum(&basis.free, &along));
                if self.drawn_kinks.contains(&p) {
                    kinks.insert(p);
                }
            }
            // A repeated equation must stay true by itself.
            for (i, _) in &basis.repeats {
                let (own, others) = (shift(*i, &moves[*i]), dot(&here.rows[*i], &d));
                let most = own.abs().max(length(&d));
                if (own + others).abs() > 1e-7 * most {
                    kinks.insert(p);
                }
            }
            for (row, d) in rates.iter_mut().zip(&d) {
                row[p] = *d;
            }
        }
        for ((i, v), r) in self.index.iter().zip(x).zip(rates) {
            out.values[*i] = v;
            out.rates[*i] = r;
        }
        out.kinks.extend(kinks);
        out.freedom.push(Freedom {
            system,
            free: basis.free.len(),
            redundant: basis.repeats.iter().map(|r| name(r.0).into()).collect(),
        });
        Ok(())
    }
}

struct Pull {
    /// The drawn values, seen along the free directions.
    toward: Vec<f64>,
    weights: Vec<(usize, f64)>,
    form: Vec<Vec<f64>>,
    inner: Vec<Vec<f64>>,
}
