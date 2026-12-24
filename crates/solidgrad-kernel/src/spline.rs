//! B-spline surfaces: evaluation, and a closest point found by elimination.
//!
//! The surface is divided into pieces. Each has a box that contains it, a cone
//! that contains its normals and a bound on its curvature, all taken from Bézier
//! control points. A query discards every piece whose box is too far away, so
//! the point returned is the closest on the whole surface and not only locally.

use crate::vec3::{add, along, cross, dist, dot, norm, scale, sub, unit, Bounds, P};
use std::sync::{Arc, Mutex, OnceLock};

/// The highest degree of a surface.
pub(crate) const MOST: usize = 25;
/// How far a surface continues past its edges, as a share of its extent.
pub(crate) const MARGIN: f64 = 0.1;
/// Even a surface that turns back at its very edge goes on this far.
const LEAST_MARGIN: f64 = 1e-4;
/// Pieces are divided until their normals fit in a cone this narrow (radians).
const CONE: f64 = 0.15;
/// Pieces are also divided until their tangents turn less than this in all.
const FAN: f64 = 0.15;
/// And until they are thinner than this share of their radius of curvature.
const THICK: f64 = 0.1;
/// Points are too far for a sure answer beyond this share of the radius of
/// curvature, past which the closest point could change.
const FAR: f64 = 0.5;
/// The same share where the curvature on the side of the point is known more closely.
const FARTHEST: f64 = 0.95;
/// Parts of a piece in each direction to find that curvature.
const PARTS: usize = 4;

/// Degrees and knots of a surface. Poles are stored apart, row by row in `v`.
#[derive(Clone, Debug, PartialEq)]
pub struct Grid {
    pub degree: [usize; 2],
    /// Full knot vectors. End knots are repeated unless the surface is closed.
    pub knots: [Vec<f64>; 2],
    /// Whether the surface returns to its start after a full turn of `u`. The
    /// first poles of each row are then repeated at its end.
    pub closed: bool,
    /// How far the surface goes on past its open ends, as a share of its length, in each
    /// direction.
    pub margin: [f64; 2],
    /// How strongly each pole pulls, if they do not all pull alike. Positive.
    pub weights: Option<Arc<Vec<f64>>>,
}

/// Basis functions that are not zero at a parameter, with two derivatives.
struct Basis {
    first: usize,
    count: usize,
    b: [[f64; 3]; MOST + 1],
}

impl Basis {
    fn all(&self) -> &[[f64; 3]] {
        &self.b[..self.count]
    }
}

impl Grid {
    /// Uniform knots on `[0, 1]` with the surface reaching its end poles.
    pub fn uniform(degree: [usize; 2], count: [usize; 2]) -> Self {
        let knots = std::array::from_fn(|k| {
            let (p, n) = (degree[k], count[k]);
            let inner = (n - p) as f64;
            (0..n + p + 1)
                .map(|i| (i.saturating_sub(p) as f64 / inner).min(1.0))
                .collect()
        });
        Grid {
            degree,
            knots,
            closed: false,
            margin: [MARGIN; 2],
            weights: None,
        }
    }

    /// Bézier pieces between these knots, joined at their ends.
    pub fn pieces(degree: usize, breaks: [&[f64]; 2]) -> Self {
        let knots = breaks.map(|b| {
            let last = b.len() - 1;
            let repeat = |(i, t): (usize, &f64)| vec![*t; degree + (i == 0 || i == last) as usize];
            b.iter().enumerate().flat_map(repeat).collect()
        });
        Grid {
            degree: [degree; 2],
            knots,
            closed: false,
            margin: [MARGIN; 2],
            weights: None,
        }
    }

    /// A surface with these knots in `u`, and even ones in `v`.
    pub fn along(degree: usize, knots: &[(f64, usize)], closed: bool, across: [usize; 2]) -> Self {
        let mut out = Grid::between([degree, 1], [knots, &[(0.0, 1), (1.0, 1)]], closed);
        out.degree[1] = across[0];
        out.knots[1] = Grid::uniform([1, across[0]], [2, across[1]]).knots[1].clone();
        out
    }

    /// A surface with these knots, each with its number of repeats. The first
    /// and last end the surface, unless it is closed around `u`. Then the last
    /// is one turn past the first.
    pub fn between(degree: [usize; 2], knots: [&[(f64, usize)]; 2], closed: bool) -> Self {
        let full = |k: usize| -> Vec<f64> {
            let (p, knots) = (degree[k], knots[k]);
            let last = knots.len() - 1;
            if k == 1 || !closed {
                let repeat = |(i, x): (usize, &(f64, usize))| {
                    vec![x.0; if i == 0 || i == last { p + 1 } else { x.1 }]
                };
                return knots.iter().enumerate().flat_map(repeat).collect();
            }
            let turn = knots[last].0 - knots[0].0;
            let ring: Vec<f64> = knots[..last].iter().flat_map(|x| vec![x.0; x.1]).collect();
            let n = ring.len() as i64;
            (-(p as i64)..=n + p as i64)
                .map(|i| ring[i.rem_euclid(n) as usize] + turn * i.div_euclid(n) as f64)
                .collect()
        };
        Grid {
            degree,
            knots: [full(0), full(1)],
            closed,
            margin: [MARGIN; 2],
            weights: None,
        }
    }

    /// Knots within the domain where fewer than five derivatives agree, with
    /// the number that do.
    pub fn kinks(&self, k: usize) -> Vec<(f64, usize)> {
        let p = self.degree[k];
        let (lo, hi) = (self.knots[k][p], self.knots[k][self.count(k)]);
        let inner = |t: &f64| (*t > lo || k == 0 && self.closed) && *t < hi;
        self.breaks(k)
            .into_iter()
            .filter(inner)
            .map(|t| {
                let repeats = self.knots[k].iter().filter(|x| **x == t).count();
                (t, p - repeats.min(p))
            })
            .filter(|x| x.1 < 5)
            .collect()
    }

    /// Parameters at which points determine the surface.
    pub fn nodes(&self, k: usize) -> Vec<f64> {
        let repeats = if k == 0 && self.closed {
            self.degree[0]
        } else {
            0
        };
        (0..self.count(k) - repeats)
            .map(|i| self.wrap(k, self.greville(k, i)))
            .collect()
    }

    /// Weights that turn points at the `nodes` into poles, a row for each pole.
    pub fn fit(&self, k: usize) -> Vec<Vec<f64>> {
        let nodes = self.nodes(k);
        let n = nodes.len();
        let mut rows = vec![vec![0.0; 2 * n]; n];
        for (i, t) in nodes.iter().enumerate() {
            let b = self.basis(k, *t);
            for (j, w) in b.all().iter().enumerate() {
                rows[i][(b.first + j) % n] += w[0];
            }
            rows[i][n + i] = 1.0;
        }
        for i in 0..n {
            let size = |r: &usize| rows[*r][i].abs();
            let best = (i..n).max_by(|a, b| size(a).total_cmp(&size(b))).unwrap();
            rows.swap(i, best);
            let lead = rows[i][i];
            rows[i].iter_mut().for_each(|x| *x /= lead);
            let pivot = rows[i].clone();
            for (_, row) in rows.iter_mut().enumerate().filter(|(j, _)| *j != i) {
                let share = row[i];
                if share != 0.0 {
                    row.iter_mut()
                        .zip(&pivot)
                        .for_each(|(x, p)| *x -= share * p);
                }
            }
        }
        rows.into_iter().map(|r| r[n..].to_vec()).collect()
    }

    /// Rings of evenly spaced poles, closed around `u`, with straight lines
    /// between two rings. Also returns the angle of each pole of a ring, and
    /// how far out poles must lie for the surface to follow a unit circle.
    pub fn ring(degree: usize, count: usize) -> (Self, Vec<f64>, f64) {
        let h = std::f64::consts::TAU / count as f64;
        let around = (0..=count + 2 * degree).map(|i| (i as f64 - degree as f64) * h);
        let grid = Grid {
            degree: [degree, 1],
            knots: [around.collect(), vec![0.0, 0.0, 1.0, 1.0]],
            closed: true,
            margin: [MARGIN; 2],
            weights: None,
        };
        let angles: Vec<f64> = (0..count + degree).map(|i| grid.greville(0, i)).collect();
        let start = grid.basis(0, 0.0);
        let near = start.all().iter().zip(&angles[start.first..]);
        let mean: f64 = near.map(|(b, t)| b[0] * t.cos()).sum();
        (grid, angles, 1.0 / mean)
    }

    /// Whether the weights stay positive over the margin too.
    pub(crate) fn pulls(&self) -> bool {
        let Some(w) = &self.weights else {
            return true;
        };
        let all: Vec<P> = w.iter().map(|w| [*w, 0.0, 0.0]).collect();
        let cells = [0, 1].map(|k| self.cells(k));
        cells[0].windows(2).all(|u| {
            cells[1].windows(2).all(|v| {
                let net = self.bezier([(u[0], u[1]), (v[0], v[1])], &all);
                net.iter().flatten().all(|w| w[0] > 0.0)
            })
        })
    }

    /// Bézier control points of the part over `rect`, row by row in `v`.
    fn bezier(&self, rect: [(f64, f64); 2], poles: &[P]) -> Vec<Vec<P>> {
        let g = self;
        let mid = rect.map(|(a, b)| 0.5 * (a + b));
        let spans = [0, 1].map(|k| g.span(k, mid[k]));
        // De Boor's recurrence with a different argument at each level.
        let blossom = |k: usize, c: &[P], m: usize| -> P {
            let (p, s, knots) = (g.degree[k], spans[k], &g.knots[k]);
            let mut c = c.to_vec();
            for d in 1..=p {
                let t = if d <= m { rect[k].1 } else { rect[k].0 };
                for i in (d..=p).rev() {
                    let (lo, hi) = (knots[s + i - p], knots[s + i + 1 - d]);
                    let w = (t - lo) / (hi - lo);
                    c[i] = add(&scale(&c[i - 1], &(1.0 - w)), &scale(&c[i], &w));
                }
            }
            c[p]
        };
        let [p, q] = g.degree;
        let row = g.count(0);
        let rows: Vec<Vec<P>> = (0..=q)
            .map(|j| {
                let at = (spans[1] - q + j) * row + spans[0] - p;
                (0..=p)
                    .map(|m| blossom(0, &poles[at..=at + p], m))
                    .collect()
            })
            .collect();
        (0..=q)
            .map(|m| {
                (0..=p)
                    .map(|i| {
                        let column: Vec<P> = rows.iter().map(|r| r[i]).collect();
                        blossom(1, &column, m)
                    })
                    .collect()
            })
            .collect()
    }

    /// Distinct knots, with the ends of the margin for those of the domain.
    fn cells(&self, k: usize) -> Vec<f64> {
        let mut b = self.breaks(k);
        let n = b.len() - 1;
        (b[0], b[n]) = self.reach(k);
        b
    }

    /// `t` brought into the domain, if the surface is closed that way.
    fn wrap(&self, k: usize, t: f64) -> f64 {
        if k == 1 || !self.closed {
            return t;
        }
        let (a, b) = self.reach(0);
        a + (t - a).rem_euclid(b - a)
    }

    /// The same grid walked backwards in `u`.
    pub fn reversed(&self) -> Self {
        let mut out = self.clone();
        let (a, b) = (self.knots[0][0], self.knots[0][self.knots[0].len() - 1]);
        out.knots[0] = self.knots[0].iter().rev().map(|t| a + b - t).collect();
        if let Some(w) = &mut out.weights {
            let rows = Arc::make_mut(w).chunks_mut(self.count(0));
            rows.for_each(|row| row.reverse());
        }
        out
    }

    /// The same surface with poles where its rows begin and end, also if it is closed.
    pub fn opened(&self, poles: &[P]) -> (Self, Vec<P>) {
        let (p, n) = (self.degree[0], self.count(0));
        let old = &self.knots[0];
        let [from, to] = [old[p], old[n]];
        let mut knots = vec![from; p + 1];
        knots.extend(old[p + 1..n].iter().filter(|t| **t > from && **t < to));
        knots.extend(vec![to; p + 1]);
        let pull = |i: usize| self.weights.as_ref().map_or(1.0, |w| w[i]);
        let heavy = |(i, q): (usize, &P)| [q[0] * pull(i), q[1] * pull(i), q[2] * pull(i), pull(i)];
        let all: Vec<[f64; 4]> = poles.iter().enumerate().map(heavy).collect();
        let mut made: Vec<[f64; 4]> = Vec::new();
        for row in all.chunks(n) {
            let first = made.len();
            for at in knots.windows(p + 2) {
                // De Boor's rule, with one of the new pole's own knots at each level.
                let k = old.partition_point(|t| *t <= at[0]) - 1;
                let mut d = row[k - p..=k].to_vec();
                for r in 1..=p {
                    for j in (r..=p).rev() {
                        let i = k - p + j;
                        let w = (at[r] - old[i]) / (old[i + p - r + 1] - old[i]);
                        d[j] = std::array::from_fn(|c| (1.0 - w) * d[j - 1][c] + w * d[j][c]);
                    }
                }
                made.push(d[p]);
            }
            if self.closed {
                *made.last_mut().unwrap() = made[first];
            }
        }
        let weights = made.iter().map(|q| q[3]).collect();
        let out = Grid {
            degree: self.degree,
            knots: [knots, self.knots[1].clone()],
            closed: false,
            margin: self.margin,
            weights: self.weights.as_ref().map(|_| Arc::new(weights)),
        };
        let point = |q: &[f64; 4]| [q[0] / q[3], q[1] / q[3], q[2] / q[3]];
        (out, made.iter().map(point).collect())
    }

    pub fn count(&self, k: usize) -> usize {
        self.knots[k].len() - self.degree[k] - 1
    }

    /// Distinct knots within the domain, its ends included.
    pub fn breaks(&self, k: usize) -> Vec<f64> {
        let mut out = self.knots[k][self.degree[k]..=self.count(k)].to_vec();
        out.dedup();
        out
    }

    /// The domain with its margin. A polynomial piece cannot be trusted far
    /// beyond its own knots, so short pieces at the ends make for less margin.
    pub fn reach(&self, k: usize) -> (f64, f64) {
        let inside = &self.knots[k][self.degree[k]..=self.count(k)];
        let (a, b) = (inside[0], inside[inside.len() - 1]);
        if k == 0 && self.closed {
            return (a, b);
        }
        let next = *inside.iter().find(|t| **t > a).unwrap();
        let last = *inside.iter().rfind(|t| **t < b).unwrap();
        let pad = |span: f64| (self.margin[k] * (b - a)).min(2.0 * span);
        (a - pad(next - a), b + pad(b - last))
    }

    /// Whether a coordinate lies in the outer half of the margin.
    pub fn runs_out(&self, k: usize, t: f64) -> bool {
        if k == 0 && self.closed {
            return false;
        }
        let breaks = self.breaks(k);
        let ((lo, hi), (a, b)) = (self.reach(k), (breaks[0], breaks[breaks.len() - 1]));
        t - lo < 0.48 * (a - lo) || hi - t < 0.48 * (hi - b)
    }

    /// The same grid with margins in which the surface with these poles still goes
    /// forward. A curve that starts slowly, because its first poles lie close together,
    /// turns back soon before its start. Its continuation would then cover the curve
    /// itself, and a point there would have two places.
    pub fn going_forward(mut self, poles: &[P]) -> Self {
        let wide = self.count(0);
        let at = |k: usize, line: usize, i: usize| match k {
            0 => poles[line * wide + i],
            _ => poles[i * wide + line],
        };
        for k in (0..2).filter(|k| *k == 1 || !self.closed) {
            let lines = if k == 0 { self.count(1) } else { wide };
            let way = |line: usize, t: f64| {
                let (first, row) = self.row(k, t);
                let terms = row.iter().enumerate();
                terms.fold([0.0; 3], |sum, (i, w)| {
                    along(&sum, w[1], &at(k, line, first + i))
                })
            };
            let breaks = self.breaks(k);
            let (a, b) = (breaks[0], breaks[breaks.len() - 1]);
            let forward = |margin: f64| {
                (0..lines).all(|line| {
                    [(a, a - b), (b, b - a)].iter().all(|(end, out)| {
                        let start = way(line, *end);
                        let least = 0.25 * dot(&start, &start);
                        (1..=8).all(|i| {
                            let t = end + margin * out * i as f64 / 8.0;
                            dot(&way(line, t), &start) >= least
                        })
                    })
                })
            };
            let mut margin = self.margin[k];
            while margin > LEAST_MARGIN && !forward(margin) {
                margin *= 0.5;
            }
            self.margin[k] = margin;
        }
        self
    }

    /// Average knots. Poles placed evenly by these give an evenly spaced map.
    pub fn greville(&self, k: usize, i: usize) -> f64 {
        let p = self.degree[k];
        self.knots[k][i + 1..=i + p].iter().sum::<f64>() / p as f64
    }

    /// Index of the knot interval that holds `t`. End intervals extend outwards.
    fn span(&self, k: usize, t: f64) -> usize {
        let (p, n) = (self.degree[k], self.count(k));
        self.knots[k][p + 1..n].partition_point(|x| *x <= t) + p
    }

    fn basis(&self, k: usize, t: f64) -> Basis {
        let t = self.wrap(k, t);
        let (p, s, knots) = (self.degree[k], self.span(k, t), &self.knots[k]);
        // Each entry is a value with two derivatives.
        let mut b = [[0.0; 3]; MOST + 1];
        b[0][0] = 1.0;
        for d in 1..=p {
            let mut carry = [0.0; 3];
            for i in 0..d {
                let (lo, hi) = (knots[s + 1 + i - d], knots[s + 1 + i]);
                let w = 1.0 / (hi - lo);
                let [x, y, z] = b[i];
                let ramp = |s: f64, slope: f64| -> [f64; 3] {
                    [s * x, s * y + slope * x, s * z + 2.0 * slope * y]
                };
                let (up, down) = (ramp((t - lo) * w, w), ramp((hi - t) * w, -w));
                b[i] = [carry[0] + down[0], carry[1] + down[1], carry[2] + down[2]];
                carry = up;
            }
            b[d] = carry;
        }
        Basis {
            first: s - p,
            count: p + 1,
            b,
        }
    }

    /// The first pole that matters at `t` in one direction, and the weights of it and
    /// those after it in the point and in two derivatives.
    pub fn row(&self, k: usize, t: f64) -> (usize, Vec<[f64; 3]>) {
        let b = self.basis(k, t);
        (b.first, b.all().to_vec())
    }

    /// Bézier control points of a curve on the knots of one direction, for the stretch
    /// between two neighbouring knots.
    pub fn controls<const N: usize>(
        &self,
        k: usize,
        from: f64,
        to: f64,
        poles: &[[f64; N]],
    ) -> Vec<[f64; N]> {
        let (p, s, knots) = (
            self.degree[k],
            self.span(k, 0.5 * (from + to)),
            &self.knots[k],
        );
        let control = |m: usize| {
            // De Boor's recurrence with a different argument at each level.
            let mut c = poles[s - p..=s].to_vec();
            for d in 1..=p {
                let t = if d <= m { to } else { from };
                for i in (d..=p).rev() {
                    let (lo, hi) = (knots[s + i - p], knots[s + i + 1 - d]);
                    let w = (t - lo) / (hi - lo);
                    c[i] = std::array::from_fn(|x| (1.0 - w) * c[i - 1][x] + w * c[i][x]);
                }
            }
            c[p]
        };
        (0..=p).map(control).collect()
    }

    /// Each pole that matters at `(u, v)` with its weight in the position and
    /// in both tangents.
    pub fn weights(&self, u: f64, v: f64) -> Vec<(usize, [f64; 3])> {
        let first = |(i, w): (usize, [f64; 6])| (i, [w[0], w[1], w[2]]);
        self.weights2(u, v).into_iter().map(first).collect()
    }

    /// `weights`, followed by those for `uu`, `uv` and `vv`.
    pub fn weights2(&self, u: f64, v: f64) -> Vec<(usize, [f64; 6])> {
        let (a, b) = (self.basis(0, u), self.basis(1, v));
        let row = self.count(0);
        let mut out = Vec::with_capacity(a.count * b.count);
        for (j, y) in b.all().iter().enumerate() {
            for (i, x) in a.all().iter().enumerate() {
                let at = (b.first + j) * row + a.first + i;
                let w = |i: usize, j: usize| x[i] * y[j];
                let w = [w(0, 0), w(1, 0), w(0, 1), w(2, 0), w(1, 1), w(0, 2)];
                out.push((at, w));
            }
        }
        let Some(pull) = &self.weights else {
            return out;
        };
        let mut sum = [0.0; 6];
        for (i, w) in &mut out {
            for (w, s) in w.iter_mut().zip(&mut sum) {
                *w *= pull[*i];
                *s += *w;
            }
        }
        out.iter_mut().for_each(|(_, w)| *w = shares(w, &sum));
        out
    }
}

/// A quotient with its derivatives in `u`, `v`, `uu`, `uv` and `vv`, from those of
/// both parts.
fn shares(a: &[f64; 6], b: &[f64; 6]) -> [f64; 6] {
    let r = a[0] / b[0];
    let ru = (a[1] - r * b[1]) / b[0];
    let rv = (a[2] - r * b[2]) / b[0];
    let ruu = (a[3] - 2.0 * ru * b[1] - r * b[3]) / b[0];
    let ruv = (a[4] - ru * b[2] - rv * b[1] - r * b[4]) / b[0];
    let rvv = (a[5] - 2.0 * rv * b[2] - r * b[5]) / b[0];
    [r, ru, rv, ruu, ruv, rvv]
}

/// Position with first and second derivatives.
struct Local {
    p: P,
    su: P,
    sv: P,
    suu: P,
    suv: P,
    svv: P,
}

#[derive(Clone, Debug)]
struct Piece {
    rect: [(f64, f64); 2],
    bounds: Bounds,
    /// A box that follows a leaf's own directions. A long slanted leaf fills little of
    /// `bounds`.
    slab: Option<([P; 3], Bounds)>,
    /// The same for its sides at the start and end of `u` and of `v`.
    sides: [Bounds; 4],
    axis: P,
    /// Half-angle of the normal cone, or more than a right angle if unknown.
    cone: f64,
    curvature: f64,
    parts: Option<[usize; 2]>,
    /// The largest curvature towards the side of the normal, and to the other. Known more
    /// closely than `curvature`, and only worked out where that is not enough.
    bends: OnceLock<[f64; 2]>,
}

/// The closest point of a surface to a query.
#[derive(Clone, Copy, Debug)]
pub struct Foot {
    pub u: f64,
    pub v: f64,
    pub distance: f64,
    pub normal: P,
    /// False beyond the surface's rim or so far away that several points could
    /// compete. `distance` is then only a lower bound.
    pub sure: bool,
}

/// A surface prepared for queries.
#[derive(Debug)]
pub struct Tree {
    grid: Grid,
    /// Each times its weight, if there are weights.
    poles: Vec<P>,
    pieces: Vec<Piece>,
    /// The piece that holds all others.
    root: usize,
    /// The last answer, since callers often repeat a question.
    last: Mutex<Option<(P, Foot)>>,
}

/// Bézier control points row by row.
type Net = Vec<Vec<P>>;

/// Rows for columns.
fn turned(net: &Net) -> Net {
    let column = |i: usize| net.iter().map(|r| r[i]).collect();
    (0..net[0].len()).map(column).collect()
}

/// The control points of the derivative along the rows.
fn slope(net: &Net) -> Net {
    let row = |r: &Vec<P>| {
        let n = r.len() as f64 - 1.0;
        let step = |w: &[P]| scale(&sub(&w[1], &w[0]), &n);
        r.windows(2).map(step).collect()
    };
    net.iter().map(row).collect()
}

/// The control points of a net times the first numbers of another.
fn product(a: &Net, b: &Net) -> Net {
    let choose = |n: usize, k: usize| (0..k).fold(1.0, |c, i| c * (n - i) as f64 / (i + 1) as f64);
    let share =
        |[m, n]: [usize; 2], [i, j]: [usize; 2]| choose(m, i) * choose(n, j) / choose(m + n, i + j);
    let ([m, n], [p, q]) = ([a.len() - 1, a[0].len() - 1], [b.len() - 1, b[0].len() - 1]);
    let mut out = vec![vec![[0.0; 3]; n + q + 1]; m + p + 1];
    for (i, k) in (0..=m).flat_map(|i| (0..=p).map(move |k| (i, k))) {
        let c = share([m, p], [i, k]);
        for (j, l) in (0..=n).flat_map(|j| (0..=q).map(move |l| (j, l))) {
            let at = &mut out[i + k][j + l];
            *at = along(at, c * share([n, q], [j, l]) * b[k][l][0], &a[i][j]);
        }
    }
    out
}

/// The control points of both tangents of a patch over the unit square. With
/// weights, a point is `net / pull`, and its tangents are given times `pull` squared.
/// That keeps them free of division and of where the patch is.
fn tangents(net: &Net, pull: Option<&Net>) -> [Net; 2] {
    let Some(pull) = pull else {
        return [slope(net), turned(&slope(&turned(net)))];
    };
    let middle = scale(&net[0][0], &(1.0 / pull[0][0][0]));
    let shift = |(r, w): (&Vec<P>, &Vec<P>)| {
        r.iter()
            .zip(w)
            .map(|(p, w)| along(p, -w[0], &middle))
            .collect()
    };
    let net: Net = net.iter().zip(pull).map(shift).collect();
    let along_rows = |net: &Net, pull: &Net| -> Net {
        let mut out = product(&slope(net), pull);
        let less = product(net, &slope(pull));
        for (a, b) in out.iter_mut().flatten().zip(less.iter().flatten()) {
            *a = sub(a, b);
        }
        out
    };
    [
        along_rows(&net, pull),
        turned(&along_rows(&turned(&net), &turned(pull))),
    ]
}

/// Control points of both halves of a Bézier curve.
fn halves(mut c: Vec<P>) -> (Vec<P>, Vec<P>) {
    let mut low = vec![c[0]];
    for left in (1..c.len()).rev() {
        for i in 0..left {
            c[i] = scale(&add(&c[i], &c[i + 1]), &0.5);
        }
        low.push(c[0]);
    }
    // What is left ends each round of means, last to first.
    (low, c)
}

/// How far a point is from a box.
fn off(b: &Bounds, q: &P) -> f64 {
    let d: P = std::array::from_fn(|i| (b.lo[i] - q[i]).max(q[i] - b.hi[i]).max(0.0));
    norm(&d)
}

impl Piece {
    /// How far a point is from the piece, at least.
    fn gap(&self, q: &P) -> f64 {
        let own = self
            .slab
            .as_ref()
            .map_or(0.0, |(to, b)| off(b, &to.map(|t| dot(&t, q))));
        off(&self.bounds, q).max(own)
    }

    /// A cone that holds the normals of two pieces.
    fn hull(&self, other: &Piece) -> (P, f64) {
        let axis = unit(&add(&self.axis, &other.axis));
        let wide = |p: &Piece| p.cone + dot(&p.axis, &axis).clamp(-1.0, 1.0).acos();
        (axis, wide(self).max(wide(other)))
    }
}

impl Tree {
    pub fn new(grid: Grid, mut poles: Vec<P>) -> Self {
        // Weights are divided like poles.
        let pull: Option<Vec<P>> =
            (grid.weights.as_ref()).map(|all| all.iter().map(|w| [*w, 0.0, 0.0]).collect());
        for (p, w) in poles.iter_mut().zip(pull.iter().flatten()) {
            *p = scale(p, &w[0]);
        }
        let mut tree = Tree {
            grid,
            poles,
            pieces: vec![],
            root: 0,
            last: Mutex::new(None),
        };
        let cells = [0, 1].map(|k| tree.grid.cells(k));
        let mut rows = Vec::new();
        for v in cells[1].windows(2) {
            let row = cells[0]
                .windows(2)
                .map(|u| {
                    let rect = [(u[0], u[1]), (v[0], v[1])];
                    let net = tree.grid.bezier(rect, &tree.poles);
                    let pull = pull.as_ref().map(|w| tree.grid.bezier(rect, w));
                    let ways = tangents(&net, pull.as_ref());
                    tree.divide(rect, net, pull, ways, 0)
                })
                .collect();
            rows.push(tree.gather(row, 0));
        }
        tree.root = tree.gather(rows, 1);
        tree
    }

    /// Join neighbouring pieces in pairs until one holds them all.
    fn gather(&mut self, mut pieces: Vec<usize>, k: usize) -> usize {
        while pieces.len() > 1 {
            let pairs = pieces.chunks(2);
            pieces = pairs
                .map(|pair| {
                    let &[a, b] = pair else { return pair[0] };
                    let [p, q] = [a, b].map(|i| &self.pieces[i]);
                    let mut rect = p.rect;
                    rect[k].1 = q.rect[k].1;
                    let (axis, cone) = p.hull(q);
                    let piece = Piece {
                        rect,
                        bounds: p.bounds.union(&q.bounds),
                        slab: None,
                        sides: [Bounds::empty(); 4],
                        axis,
                        cone,
                        curvature: p.curvature.max(q.curvature),
                        parts: Some([a, b]),
                        bends: OnceLock::new(),
                    };
                    self.pieces.push(piece);
                    self.pieces.len() - 1
                })
                .collect();
        }
        pieces[0]
    }

    pub fn bounds(&self) -> Bounds {
        self.pieces[self.root].bounds
    }

    /// A box around what lies over these ranges of `u` and `v`.
    pub(crate) fn bounds_over(&self, part: [(f64, f64); 2]) -> Bounds {
        let mut out = Bounds::empty();
        let mut todo = vec![self.root];
        while let Some(i) = todo.pop() {
            let p = &self.pieces[i];
            let apart = |k: usize| p.rect[k].1 < part[k].0 || p.rect[k].0 > part[k].1;
            match p.parts {
                _ if apart(0) || apart(1) => {}
                Some(parts) => todo.extend(parts),
                None => out = out.union(&p.bounds),
            }
        }
        out
    }

    /// `ways` holds both tangents as `tangents` gives them.
    fn divide(
        &mut self,
        rect: [(f64, f64); 2],
        whole: Net,
        pull: Option<Net>,
        ways: [Net; 2],
        depth: usize,
    ) -> usize {
        let weight = |i: usize| {
            pull.as_ref()
                .map_or(1.0, |w| w[i / w[0].len()][i % w[0].len()][0])
        };
        let points = || {
            whole
                .iter()
                .flatten()
                .enumerate()
                .map(|(i, p)| scale(p, &(1.0 / weight(i))))
        };
        let mut bounds = Bounds::empty();
        points().for_each(|p| bounds.include(&p, 0.0));
        let heaviest = pull
            .iter()
            .flatten()
            .flatten()
            .map(|w| w[0])
            .reduce(f64::max)
            .unwrap_or(1.0);
        let flat = |n: Net| -> Vec<P> { n.into_iter().flatten().collect() };
        let [duu, dvu] = [0, 1].map(|k| flat(slope(&ways[k])));
        let [duv, dvv] = [0, 1].map(|k| flat(slope(&turned(&ways[k]))));
        let fan = |d: &Net| -> (P, f64, f64) {
            let d = || d.iter().flatten();
            let axis = unit(&d().fold([0.0; 3], |s, x| add(&s, x)));
            let least = d().map(|x| dot(x, &axis)).fold(f64::INFINITY, f64::min);
            let sine = |x: &P| norm(&cross(x, &axis)) / norm(x);
            let widest = d().map(sine).fold(0.0, f64::max);
            (axis, least, if least > 0.0 { widest } else { 1.0 })
        };
        let ((tu, a, wu), (tv, b, wv)) = (fan(&ways[0]), fan(&ways[1]));
        let axis = unit(&cross(&tu, &tv));
        let turn = wu.asin() + wv.asin();
        let (mut cone, mut curvature) = (2.0, f64::INFINITY);
        // The tangents cross at an angle at least this far from none and half a turn.
        let lean = (dot(&tu, &tv).abs().acos() - turn).max(0.0);
        // A plane that holds two directions which leave another plane by little
        // is tilted by little, however much they fan out inside it.
        let lift = |d: &Net| {
            let sine = |x: &P| dot(x, &axis).abs() / norm(x);
            d.iter().flatten().map(sine).fold(0.0, f64::max)
        };
        let spread = (lift(&ways[0]) + lift(&ways[1])) / lean.sin();
        if spread < 1.0 && a > 0.0 && b > 0.0 {
            cone = spread.asin();
            // Along the normal, the slope of a tangent times a function is that
            // of the tangent alone, times the function.
            let most = |d: &[P]| {
                let along_normal = |x: &P| dot(x, &axis).abs() + spread * norm(x);
                d.iter().map(along_normal).fold(0.0, f64::max) * heaviest * heaviest
            };
            let twist = most(&duv).min(most(&dvu));
            let (l, m, n) = (most(&duu) / (a * a), twist / (a * b), most(&dvv) / (b * b));
            curvature = (l.max(n) + m) / (1.0 - lean.cos());
        }
        // Along the longer side, across, and out.
        let [x, y] = [0, 1].map(|k| ways[k].iter().flatten().map(norm).fold(0.0, f64::max));
        let ahead = if x > y { tu } else { tv };
        let ahead = unit(&along(&ahead, -dot(&ahead, &axis), &axis));
        let own = [ahead, cross(&axis, &ahead), axis];
        let mut sides = [Bounds::empty(); 4];
        let slab = (cone < 1.0).then(|| {
            let mut b = Bounds::empty();
            let (m, n) = (whole[0].len(), whole.len());
            for (i, p) in points().enumerate() {
                let p = own.map(|t| dot(&t, &p));
                b.include(&p, 0.0);
                let on = [i % m == 0, i % m == m - 1, i < m, i / m == n - 1];
                let on = sides.iter_mut().zip(on).filter(|s| s.1);
                on.for_each(|s| s.0.include(&p, 0.0));
            }
            (own, b)
        });
        let at = self.pieces.len();
        self.pieces.push(Piece {
            rect,
            bounds,
            slab,
            sides,
            axis,
            cone,
            curvature,
            parts: None,
            bends: OnceLock::new(),
        });
        // Even so, a thick box says little about where the piece is.
        let long = slab.is_some_and(|(_, b)| (b.hi[2] - b.lo[2]) * curvature > THICK);
        if (cone > CONE || turn > FAN || long) && depth < 24 {
            // Split across the direction in which the tangents change most. What only
            // makes them longer does not matter, unless they shrink to nothing and turn back.
            let k = if cone > CONE || turn > FAN {
                let turns = |d: &[P], t: &P, least: f64| {
                    let part = |d: &P| {
                        if least > 0.0 {
                            norm(&cross(d, t))
                        } else {
                            norm(d)
                        }
                    };
                    d.iter().map(part).fold(0.0, f64::max)
                };
                let bend = |du: &[P], dv: &[P]| turns(du, &tu, a) / x + turns(dv, &tv, b) / y;
                (bend(&duv, &dvv) > bend(&duu, &dvu)) as usize
            } else {
                let swell = |d: &[P]| d.iter().map(|d| dot(d, &axis).abs()).fold(0.0, f64::max);
                (swell(&dvv) > swell(&duu)) as usize
            };
            let mid = 0.5 * (rect[k].0 + rect[k].1);
            let (mut low, mut high) = (rect, rect);
            low[k].1 = mid;
            high[k].0 = mid;
            let part = |net: Net| -> (Net, Net) {
                if k == 0 {
                    return net.into_iter().map(halves).unzip();
                }
                let (a, b): (Vec<_>, Vec<_>) = turned(&net).into_iter().map(halves).unzip();
                (turned(&a), turned(&b))
            };
            let ((a, b), (wa, wb)) = (part(whole), pull.map(part).unzip());
            let [mut us, mut vs] = ways;
            // Tangents belong to the whole range of a piece.
            let own = if k == 0 { &mut us } else { &mut vs };
            own.iter_mut().flatten().for_each(|d| *d = scale(d, &0.5));
            let ((ua, ub), (va, vb)) = (part(us), part(vs));
            let parts = [
                self.divide(low, a, wa, [ua, va], depth + 1),
                self.divide(high, b, wb, [ub, vb], depth + 1),
            ];
            self.pieces[at].parts = Some(parts);
            // A wide cone may still follow from its parts.
            let [p, q] = parts.map(|i| &self.pieces[i]);
            let ((axis, cone), curvature) = (p.hull(q), p.curvature.max(q.curvature));
            let piece = &mut self.pieces[at];
            piece.curvature = curvature;
            if cone < piece.cone {
                (piece.cone, piece.axis) = (cone, axis);
            }
        }
        at
    }

    fn local(&self, u: f64, v: f64) -> Local {
        let (a, b) = (self.grid.basis(0, u), self.grid.basis(1, v));
        let row = self.grid.count(0);
        let mut s = [[[0.0; 3]; 3]; 3];
        let mut pull = [[0.0; 3]; 3];
        for (j, y) in b.all().iter().enumerate() {
            let at = (b.first + j) * row + a.first;
            for m in 0..3 {
                let mut c = [0.0; 3];
                for (x, p) in a.all().iter().zip(&self.poles[at..]) {
                    c = along(&c, x[m], p);
                }
                for n in 0..3 - m {
                    s[m][n] = along(&s[m][n], y[n], &c);
                }
            }
            for (x, w) in a
                .all()
                .iter()
                .zip(self.grid.weights.iter().flat_map(|w| &w[at..]))
            {
                for m in 0..3 {
                    for n in 0..3 - m {
                        pull[m][n] += x[m] * y[n] * w;
                    }
                }
            }
        }
        if self.grid.weights.is_some() {
            const ORDER: [(usize, usize); 6] = [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)];
            let sum = ORDER.map(|(m, n)| pull[m][n]);
            for k in 0..3 {
                let part = shares(&ORDER.map(|(m, n)| s[m][n][k]), &sum);
                ORDER
                    .iter()
                    .zip(part)
                    .for_each(|((m, n), x)| s[*m][*n][k] = x);
            }
        }
        Local {
            p: s[0][0],
            su: s[1][0],
            sv: s[0][1],
            suu: s[2][0],
            suv: s[1][1],
            svv: s[0][2],
        }
    }

    /// Bounds on how sharply a piece bends towards the side of its normal and away from it.
    fn bends(&self, piece: &Piece) -> [f64; 2] {
        *piece.bends.get_or_init(|| {
            let mut out = [0.0_f64; 2];
            for k in 0..PARTS * PARTS {
                let part = |(a, b): (f64, f64), i: usize| {
                    let at = |i: usize| a + (b - a) * i as f64 / PARTS as f64;
                    (at(i), at(i + 1))
                };
                let [u, v] = piece.rect;
                let own = self.bends_over([part(u, k % PARTS), part(v, k / PARTS)]);
                out = [0, 1].map(|i| out[i].max(own[i]));
            }
            out.map(|k| k.min(piece.curvature))
        })
    }

    /// The same over a small rectangle of parameters.
    fn bends_over(&self, rect: [(f64, f64); 2]) -> [f64; 2] {
        let unknown = [f64::INFINITY; 2];
        if self.grid.weights.is_some() {
            return unknown;
        }
        let net = self.grid.bezier(rect, &self.poles);
        let ways = tangents(&net, None);
        let middle = ways
            .each_ref()
            .map(|d| unit(&d.iter().flatten().fold([0.0; 3], |sum, x| add(&sum, x))));
        let axis = unit(&cross(&middle[0], &middle[1]));
        // The shortest tangents, and the widest angles they make with the middle ones.
        let least = [0, 1].map(|k| {
            let ahead = |x: &P| dot(x, &middle[k]);
            ways[k]
                .iter()
                .flatten()
                .map(ahead)
                .fold(f64::INFINITY, f64::min)
        });
        if least[0] <= 0.0 || least[1] <= 0.0 {
            return unknown;
        }
        let most = |k: usize, to: &P| {
            let sine = |x: &P| norm(&cross(x, to)) / norm(x);
            ways[k].iter().flatten().map(sine).fold(0.0, f64::max)
        };
        let turn = most(0, &middle[0]).asin() + most(1, &middle[1]).asin();
        let lean = (dot(&middle[0], &middle[1]).abs().acos() - turn).max(0.0);
        let lift = |k: usize| {
            let sine = |x: &P| dot(x, &axis).abs() / norm(x);
            ways[k].iter().flatten().map(sine).fold(0.0, f64::max)
        };
        let spread = (lift(0) + lift(1)) / lean.sin();
        if spread.is_nan() || spread >= 1.0 {
            return unknown;
        }
        let across = |net: &Net| slope(&turned(net));
        let bent = |net: Net, side: f64| {
            let ahead = |x: &P| side * dot(x, &axis) + spread * norm(x);
            net.iter().flatten().map(ahead).fold(0.0, f64::max)
        };
        let [a, b] = least;
        [1.0, -1.0].map(|side| {
            let own =
                (bent(slope(&ways[0]), side) / (a * a)).max(bent(across(&ways[1]), side) / (b * b));
            let twist = bent(across(&ways[0]), 1.0).max(bent(across(&ways[0]), -1.0));
            (own + twist / (a * b)) / (1.0 - lean.cos())
        })
    }

    /// Where the line from `q` meets the surface squarely, starting from
    /// `(u, v)`. `None` if that leaves the surface.
    fn drop(&self, q: &P, mut u: f64, mut v: f64) -> Option<(f64, f64, f64, P)> {
        let reach = [0, 1].map(|k| self.grid.reach(k));
        let mut last = f64::INFINITY;
        for _ in 0..30 {
            let s = self.local(u, v);
            let w = sub(q, &s.p);
            let (f, g) = (dot(&w, &s.su), dot(&w, &s.sv));
            let mut h = [
                dot(&s.su, &s.su) - dot(&w, &s.suu),
                dot(&s.su, &s.sv) - dot(&w, &s.suv),
                dot(&s.sv, &s.sv) - dot(&w, &s.svv),
            ];
            let first = [dot(&s.su, &s.su), dot(&s.su, &s.sv), dot(&s.sv, &s.sv)];
            // Far from the surface, drop the bending term to keep descending.
            if h[0] <= 0.0 || h[0] * h[2] - h[1] * h[1] <= 0.01 * first[0] * first[2] {
                h = first;
            }
            let det = h[0] * h[2] - h[1] * h[1];
            let du = (f * h[2] - g * h[1]) / det;
            let dv = (g * h[0] - f * h[1]) / det;
            let step = norm(&add(&scale(&s.su, &du), &scale(&s.sv, &dv)));
            let old = (u, v);
            u = self.grid.wrap(0, u + du).clamp(reach[0].0, reach[0].1);
            v = (v + dv).clamp(reach[1].0, reach[1].1);
            let size = norm(&s.p) + norm(q) + 1.0;
            if (u, v) == old && step > 1e-9 * size {
                return None;
            }
            if step <= 1e-15 * size || (step <= 1e-12 * size && step >= 0.5 * last) {
                let n = unit(&cross(&s.su, &s.sv));
                return Some((old.0, old.1, dot(&w, &n), n));
            }
            last = step;
        }
        None
    }

    /// Closest distance to the outer rim along the sides of a piece on it, and
    /// where on the rim that is. Leaves out sides farther than `within`.
    fn rim(&self, q: &P, piece: &Piece, within: f64) -> (f64, [f64; 2]) {
        let mut best = (f64::INFINITY, [0.5; 2]);
        for k in self.grid.closed as usize..2 {
            let ends = self.grid.reach(k);
            let sides = [(piece.rect[k].0, ends.0), (piece.rect[k].1, ends.1)];
            for (i, (side, end)) in sides.into_iter().enumerate() {
                let far = |(to, _): &([P; 3], Bounds)| {
                    off(&piece.sides[2 * k + i], &to.map(|t| dot(&t, q))) > within
                };
                if side != end || piece.slab.as_ref().is_some_and(far) {
                    continue;
                }
                let (lo, hi) = piece.rect[1 - k];
                let at = |t: f64| {
                    if k == 0 {
                        self.local(end, t)
                    } else {
                        self.local(t, end)
                    }
                };
                let mut t = 0.5 * (lo + hi);
                for _ in 0..8 {
                    let s = at(t);
                    let d = if k == 0 { s.sv } else { s.su };
                    t = (t + dot(&sub(q, &s.p), &d) / dot(&d, &d)).clamp(lo, hi);
                }
                let d = dist(&at(t).p, q);
                if d < best.0 {
                    best = (d, if k == 0 { [end, t] } else { [t, end] });
                }
            }
        }
        best
    }

    pub fn foot(&self, q: &P) -> Foot {
        if let Some((p, f)) = *self.last.lock().unwrap() {
            if p == *q {
                return f;
            }
        }
        let f = self.search(q);
        *self.last.lock().unwrap() = Some((*q, f));
        f
    }

    fn search(&self, q: &P) -> Foot {
        let mut best: Option<(f64, f64, f64, P)> = None;
        // Least distance that could not be settled.
        let mut open = f64::INFINITY;
        let mut near = f64::INFINITY;
        let mut todo = vec![(0.0, self.root)];
        let mut closest = (f64::INFINITY, 0.5, 0.5);
        while let Some((gap, i)) = todo.pop() {
            if gap > near.min(open) {
                continue;
            }
            let piece = &self.pieces[i];
            if let Some(parts) = piece.parts {
                let mut next = parts.map(|k| (self.pieces[k].gap(q), k));
                if next[0].0 < next[1].0 {
                    next.swap(0, 1);
                }
                todo.extend(next);
                continue;
            }
            let [u, v] = piece.rect.map(|(a, b)| 0.5 * (a + b));
            if gap < closest.0 {
                closest = (gap, u, v);
            }
            let inside = |&(u, v, _, _): &(f64, f64, f64, P)| {
                let [a, b] = piece.rect;
                u >= a.0 && u <= a.1 && v >= b.0 && v <= b.1
            };
            // A foot found earlier in this piece is its only one if it is close
            // compared with how sharply the piece bends.
            let mut found = match best.filter(inside) {
                Some(f) => Some(f),
                None => self.drop(q, u, v),
            };
            if let Some(f) = found {
                if f.2.abs() < near {
                    near = f.2.abs();
                    best = found;
                }
            }
            let away = found.map_or(gap, |f| f.2.abs().max(gap));
            let mut far = away * piece.curvature > FAR;
            if let (true, Some(f)) = (far && piece.curvature.is_finite(), found) {
                far = away * self.bends(piece)[(f.2 < 0.0) as usize] > FARTHEST;
                if !far && !inside(&f) {
                    // This far out, look for one inside from more than one place.
                    let [(a, b), (c, d)] = piece.rect;
                    let quarter = |k: usize| {
                        let share = |k: usize| 0.25 + 0.5 * (k % 2) as f64;
                        self.drop(q, a + share(k) * (b - a), c + share(k / 2) * (d - c))
                    };
                    let other = (0..4).filter_map(quarter).find(inside);
                    if let Some(f) = other {
                        found = other;
                        if f.2.abs() < near {
                            (near, best) = (f.2.abs(), other);
                        }
                    }
                }
            }
            if far {
                open = open.min(gap);
            } else if !found.as_ref().is_some_and(inside) {
                let (d, at) = self.rim(q, piece, near.min(open));
                if d < open {
                    open = d;
                    closest = (0.0, at[0], at[1]);
                }
            }
        }
        match best {
            Some((u, v, distance, normal)) if near <= open => Foot {
                u,
                v,
                distance,
                normal,
                sure: true,
            },
            _ => {
                let (u, v, normal) = match best {
                    Some((u, v, d, n)) if d.abs() < open => (u, v, n),
                    _ => {
                        let s = self.local(closest.1, closest.2);
                        (closest.1, closest.2, unit(&cross(&s.su, &s.sv)))
                    }
                };
                let side = best.map_or(1.0, |f| f.2.signum());
                Foot {
                    u,
                    v,
                    distance: side * open.min(near),
                    normal,
                    sure: false,
                }
            }
        }
    }

    /// Bound on how far the normal at the closest point turns as the query
    /// moves by `r`. It is `2` unless one gently bent sheet is all there is.
    pub fn normal_change(&self, q: &P, r: f64) -> f64 {
        const UNKNOWN: f64 = 2.0;
        let foot = self.foot(q);
        if !foot.sure {
            return UNKNOWN;
        }
        let d = foot.distance.abs();
        let range = d + 2.0 * r;
        let mut curvature: f64 = 0.0;
        let mut within = Vec::new();
        let mut rect = [(foot.u, foot.u), (foot.v, foot.v)];
        // On a closed surface, count `u` from the foot both ways.
        let turn = if self.grid.closed {
            let ends = self.grid.reach(0);
            ends.1 - ends.0
        } else {
            0.0
        };
        let beside = |p: &Piece| {
            let middle = 0.5 * (p.rect[0].0 + p.rect[0].1);
            let laps = if turn > 0.0 {
                turn * ((foot.u - middle) / turn).round()
            } else {
                0.0
            };
            [(p.rect[0].0 + laps, p.rect[0].1 + laps), p.rect[1]]
        };
        let steep = |p: &Piece| p.cone + dot(&p.axis, &foot.normal).clamp(-1.0, 1.0).acos() > 1.0;
        let mut todo = vec![self.root];
        while let Some(i) = todo.pop() {
            let p = &self.pieces[i];
            if p.gap(q) > range {
                continue;
            }
            // Look closer unless all of the piece is in range.
            let whole = p.bounds.corners().iter().all(|c| dist(c, q) <= range);
            if let (true, Some(parts)) = (steep(p) || !whole, p.parts) {
                todo.extend(parts);
                continue;
            }
            if steep(p) {
                return UNKNOWN;
            }
            if self.rim(q, p, range).0 <= range {
                return UNKNOWN;
            }
            curvature = curvature.max(p.curvature);
            within.push(i);
            for (r, s) in rect.iter_mut().zip(&beside(p)) {
                *r = (r.0.min(s.0), r.1.max(s.1));
            }
        }
        // How far the query can get to either side, and how much the normal then turns.
        let mut turned = curvature * r / (1.0 - curvature * (d + r));
        if curvature * (d + r) > FAR {
            let mut most = [0.0_f64; 2];
            for i in within {
                let bends = self.bends(&self.pieces[i]);
                most = [0, 1].map(|k| most[k].max(bends[k]));
            }
            if foot.distance < 0.0 {
                most.reverse();
            }
            let bend = [most[0] * (d + r), most[1] * (r - d).max(0.0)];
            if !(bend[0].max(bend[1]) <= FARTHEST) {
                return UNKNOWN;
            }
            turned = [0, 1]
                .map(|k| most[k] * r / (1.0 - bend[k]))
                .into_iter()
                .fold(0.0, f64::max);
        }
        // Everything between the parts found must face the same way too, or
        // they could be separate sheets.
        let mut todo = vec![self.root];
        while let Some(i) = todo.pop() {
            let p = &self.pieces[i];
            let misses = |a: (f64, f64), b: (f64, f64), by: f64| a.0 + by >= b.1 || a.1 + by <= b.0;
            let apart = misses(p.rect[1], rect[1], 0.0)
                || [-turn, 0.0, turn]
                    .iter()
                    .all(|by| misses(p.rect[0], rect[0], *by));
            if apart || !steep(p) {
                continue;
            }
            match p.parts {
                Some(parts) => todo.extend(parts),
                None => return UNKNOWN,
            }
        }

        turned
    }

    /// Tangents at a parameter.
    pub fn tangents(&self, u: f64, v: f64) -> (P, P) {
        let s = self.local(u, v);
        (s.su, s.sv)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The same net with uneven weights.
    fn weighted(amplitude: f64) -> Tree {
        let even = wavy(amplitude);
        let mut draw = draws(11);
        let weights = even.poles.iter().map(|_| 0.6 + draw()).collect();
        let grid = Grid {
            weights: Some(Arc::new(weights)),
            ..even.grid
        };
        Tree::new(grid, even.poles)
    }

    fn wavy(amplitude: f64) -> Tree {
        let grid = Grid::uniform([3, 3], [6, 5]);
        let mut poles = Vec::new();
        for j in 0..5 {
            for i in 0..6 {
                let (x, y) = (grid.greville(0, i), grid.greville(1, j));
                let wave = (1.3 * i as f64 + 0.4).sin() * (0.9 * j as f64 - 0.3).cos();
                poles.push([40.0 * x, 30.0 * y, 12.0 + amplitude * wave]);
            }
        }
        Tree::new(grid, poles)
    }

    fn draws(seed: u64) -> impl FnMut() -> f64 {
        let mut s = seed;
        move || {
            s = s
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (s >> 11) as f64 / (1u64 << 53) as f64
        }
    }

    /// Against the nearest of many points of the surface.
    #[test]
    fn closest_points_are_closest() {
        let even = [0.0, 3.0, 12.0].map(|a| (a, wavy(a)));
        for (amplitude, tree) in even.into_iter().chain([(6.0, weighted(6.0))]) {
            let [a, b] = [0, 1].map(|k| tree.grid.reach(k));
            let n = 300;
            let mut cloud = Vec::new();
            for i in 0..=n {
                for j in 0..=n {
                    let t = |(a, b): (f64, f64), i: usize| a + (b - a) * i as f64 / n as f64;
                    cloud.push(tree.local(t(a, i), t(b, j)).p);
                }
            }
            // No point of the surface is further than this from the cloud.
            let steps = cloud.windows(2).chain(cloud.windows(n + 2));
            let near_steps = steps.filter(|w| w.len() > 2 || dist(&w[0], &w[1]) < 20.0);
            let spacing = near_steps
                .map(|w| dist(&w[0], &w[w.len() - 1]))
                .fold(0.0, f64::max);
            let mut draw = draws(7);
            let mut settled = 0;
            for _ in 0..1000 {
                let q = [
                    60.0 * draw() - 10.0,
                    50.0 * draw() - 10.0,
                    40.0 * draw() - 8.0,
                ];
                let f = tree.foot(&q);
                let near = cloud
                    .iter()
                    .map(|p| dist(p, &q))
                    .fold(f64::INFINITY, f64::min);
                assert!(f.distance.abs() <= near + 1e-12, "{q:?}: {f:?} but {near}");
                if f.sure {
                    settled += 1;
                    let most = f.distance.hypot(spacing);
                    assert!(near <= most, "{q:?}: {f:?} but {near}");
                    let p = tree.local(f.u, f.v).p;
                    assert!(dist(&along(&p, f.distance, &f.normal), &q) < 1e-11);
                }
            }
            println!(
                "amplitude {amplitude}: {settled} of 1000 settled, {} pieces",
                tree.pieces.len()
            );
        }
    }

    /// The bound on the normal's turn holds for nearby queries.
    /// A side that shrinks to a point halfway and opens again.
    #[test]
    fn a_collapsed_row_stays_small() {
        let grid = Grid::uniform([1, 1], [2, 2]);
        let [a, b] = [[-1.0, -1.0, 0.0], [1.0, -1.0, 0.0]];
        let up = |p: P| [-3.0 * p[0], -3.0 * p[1], 8.0];
        let tree = Tree::new(grid, vec![a, b, up(a), up(b)]);
        assert!(tree.pieces.len() < 5000, "{} pieces", tree.pieces.len());
    }

    #[test]
    fn normals_turn_no_more_than_the_bound() {
        for tree in [wavy(6.0), weighted(6.0)] {
            turns_no_more(&tree);
        }
    }

    fn turns_no_more(tree: &Tree) {
        let mut draw = draws(3);
        let mut bounded = 0;
        for _ in 0..3000 {
            let q = [40.0 * draw(), 30.0 * draw(), 40.0 * draw() - 8.0];
            let r = 2.0 * draw() * draw();
            let bound = tree.normal_change(&q, r);
            if bound >= 2.0 {
                continue;
            }
            bounded += 1;
            let f = tree.foot(&q);
            for _ in 0..10 {
                let d = [draw() - 0.5, draw() - 0.5, draw() - 0.5];
                let g = tree.foot(&along(&q, r / norm(&d), &d));
                let turn = dist(&f.normal, &g.normal);
                assert!(
                    g.sure && turn <= bound + 1e-12,
                    "{q:?} {r}: {turn} over {bound}"
                );
                let moved = (f.distance - g.distance).abs();
                assert!(moved <= r + 1e-12);
            }
        }
        println!("{bounded} of 3000 bounded");
        assert!(bounded > 300);
    }

    /// Weights make an exact ball, and the bounds on how it bends are close.
    #[test]
    fn a_weighted_net_is_a_ball() {
        let c = std::f64::consts::FRAC_1_SQRT_2;
        // A quarter turn, by a quarter of the way up and stopping short of the pole.
        let arc = |to: f64| {
            let half = 0.5 * to;
            let far = 1.0 / half.cos();
            let at = |t: f64, r: f64| [r * t.cos(), r * t.sin()];
            ([at(0.0, 1.0), at(half, far), at(to, 1.0)], half.cos())
        };
        let ((around, w), (up, x)) = (arc(2.0 * c.acos()), arc(1.0));
        let (mut poles, mut weights) = (vec![], vec![]);
        for (j, q) in up.iter().enumerate() {
            for (i, p) in around.iter().enumerate() {
                poles.push([5.0 * p[0] * q[0], 5.0 * p[1] * q[0], 5.0 * q[1]]);
                weights.push([1.0, w, 1.0][i] * [1.0, x, 1.0][j]);
            }
        }
        let grid = Grid {
            weights: Some(Arc::new(weights)),
            ..Grid::uniform([2, 2], [3, 3])
        };
        let tree = Tree::new(grid.clone(), poles.clone());
        let leaves = tree.pieces.iter().filter(|p| p.parts.is_none());
        let worst = leaves.map(|p| p.curvature).fold(0.0, f64::max);
        assert!(worst >= 0.2 && worst < 0.5);
        for q in [[3.0, 2.0, 1.0], [4.0, 4.0, 2.5]] {
            let f = tree.foot(&q);
            assert!(f.sure && (f.distance - (norm(&q) - 5.0)).abs() < 1e-13);
            assert!(dist(&f.normal, &unit(&q)) < 1e-13);
            let sum = |s: P, (i, w): (usize, [f64; 6])| along(&s, w[3], &poles[i]);
            let bend = grid.weights2(f.u, f.v).into_iter().fold([0.0; 3], sum);
            assert!(dist(&bend, &tree.local(f.u, f.v).suu) < 1e-12);
        }
    }
}
