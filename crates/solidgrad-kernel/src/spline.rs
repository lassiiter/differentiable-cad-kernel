//! B-spline surfaces: evaluation, and a closest point found by elimination.
//!
//! The surface is divided into pieces. Each has a box that contains it, a cone
//! that contains its normals and a bound on its curvature, all taken from Bézier
//! control points. A query discards every piece whose box is too far away, so
//! the point returned is the closest on the whole surface and not only locally.

use crate::vec3::{add, along, cross, dist, dot, norm, scale, sub, unit, Bounds, P};
use std::sync::Mutex;

/// How far a surface continues past its edges, as a share of its extent.
const MARGIN: f64 = 0.1;
/// Even a surface that turns back at its very edge goes on this far.
const LEAST_MARGIN: f64 = 1e-4;
/// Pieces are divided until their normals fit in a cone this narrow (radians).
const CONE: f64 = 0.15;
/// Pieces are also divided until their tangents turn less than this in all.
const FAN: f64 = 0.15;
/// And until they are shorter than this share of their radius of curvature.
const LONG: f64 = 0.5;
/// Points are too far for a sure answer beyond this share of the radius of
/// curvature, past which the closest point could change.
const FAR: f64 = 0.5;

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
}

/// Basis functions that are not zero at a parameter, with two derivatives.
struct Basis {
    first: usize,
    b: Vec<[f64; 3]>,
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
            for (j, w) in b.b.iter().enumerate() {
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
        };
        let angles: Vec<f64> = (0..count + degree).map(|i| grid.greville(0, i)).collect();
        let start = grid.basis(0, 0.0);
        let near = start.b.iter().zip(&angles[start.first..]);
        let mean: f64 = near.map(|(b, t)| b[0] * t.cos()).sum();
        (grid, angles, 1.0 / mean)
    }

    /// A closed surface as an open one whose first and last poles agree.
    pub fn opened(&self, poles: &[P]) -> (Self, Vec<P>) {
        let count = |t: &f64| self.knots[0].iter().filter(|x| *x == t).count();
        let around: Vec<(f64, usize)> = self.breaks(0).iter().map(|t| (*t, count(t))).collect();
        let mut out = Grid::between([self.degree[0], 1], [&around, &[(0.0, 1), (1.0, 1)]], false);
        (out.degree[1], out.knots[1]) = (self.degree[1], self.knots[1].clone());
        out.margin = self.margin;
        let (nodes, solve) = (out.nodes(0), out.fit(0));
        let mix = |terms: &mut dyn Iterator<Item = (f64, &P)>| -> P {
            terms.fold([0.0; 3], |sum, (w, p)| along(&sum, w, p))
        };
        let mut made = Vec::new();
        for row in poles.chunks(self.count(0)) {
            let at = |t: &f64| {
                let b = self.basis(0, *t);
                mix(&mut b.b.iter().map(|w| w[0]).zip(&row[b.first..]))
            };
            let points: Vec<P> = nodes.iter().map(at).collect();
            let from = made.len();
            made.extend((solve.iter()).map(|w| mix(&mut w.iter().copied().zip(&points))));
            *made.last_mut().unwrap() = made[from];
        }
        (out, made)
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
        out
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
        let breaks = self.breaks(k);
        let n = breaks.len() - 1;
        let (a, b) = (breaks[0], breaks[n]);
        if k == 0 && self.closed {
            return (a, b);
        }
        let pad = |span: f64| (self.margin[k] * (b - a)).min(2.0 * span);
        (a - pad(breaks[1] - a), b + pad(b - breaks[n - 1]))
    }

    /// Whether `t` lies in the outer half of a margin, past an open end.
    pub fn runs_out(&self, k: usize, t: f64) -> bool {
        if k == 0 && self.closed {
            return false;
        }
        let (breaks, (lo, hi)) = (self.breaks(k), self.reach(k));
        let (a, b) = (breaks[0], breaks[breaks.len() - 1]);
        t - lo < 0.5 * (a - lo) || hi - t < 0.5 * (hi - b)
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
        let mut b = vec![[0.0; 3]; p + 1];
        b[0][0] = 1.0;
        for d in 1..=p {
            let mut carry = [0.0; 3];
            for i in 0..d {
                let (lo, hi) = (knots[s + 1 + i - d], knots[s + 1 + i]);
                let w = 1.0 / (hi - lo);
                let old = b[i];
                let ramp = |x: f64, slope: f64| -> [f64; 3] {
                    std::array::from_fn(|m| x * old[m] + m as f64 * slope * old[m.max(1) - 1])
                };
                let (up, down) = (ramp((t - lo) * w, w), ramp((hi - t) * w, -w));
                b[i] = std::array::from_fn(|m| carry[m] + down[m]);
                carry = up;
            }
            b[d] = carry;
        }
        Basis { first: s - p, b }
    }

    /// The first pole that matters at `t` in one direction, and the weights of it and
    /// those after it in the point and in two derivatives.
    pub fn row(&self, k: usize, t: f64) -> (usize, Vec<[f64; 3]>) {
        let b = self.basis(k, t);
        (b.first, b.b)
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
        let mut out = Vec::with_capacity(a.b.len() * b.b.len());
        for (j, y) in b.b.iter().enumerate() {
            for (i, x) in a.b.iter().enumerate() {
                let at = (b.first + j) * row + a.first + i;
                let w = |i: usize, j: usize| x[i] * y[j];
                let w = [w(0, 0), w(1, 0), w(0, 1), w(2, 0), w(1, 1), w(0, 2)];
                out.push((at, w));
            }
        }
        out
    }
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
    axis: P,
    /// Half-angle of the normal cone, or more than a right angle if unknown.
    cone: f64,
    curvature: f64,
    parts: Option<[usize; 2]>,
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
    poles: Vec<P>,
    pieces: Vec<Piece>,
    /// The piece that holds all others.
    root: usize,
    /// The last answer, since callers often repeat a question.
    last: Mutex<Option<(P, Foot)>>,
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

impl Piece {
    /// A cone that holds the normals of two pieces.
    fn hull(&self, other: &Piece) -> (P, f64) {
        let axis = unit(&add(&self.axis, &other.axis));
        let wide = |p: &Piece| p.cone + dot(&p.axis, &axis).clamp(-1.0, 1.0).acos();
        (axis, wide(self).max(wide(other)))
    }
}

impl Tree {
    pub fn new(grid: Grid, poles: Vec<P>) -> Self {
        let mut tree = Tree {
            grid,
            poles,
            pieces: vec![],
            root: 0,
            last: Mutex::new(None),
        };
        let cells = [0, 1].map(|k| {
            let mut b = tree.grid.breaks(k);
            let n = b.len() - 1;
            (b[0], b[n]) = tree.grid.reach(k);
            b
        });
        let mut rows = Vec::new();
        for v in cells[1].windows(2) {
            let row = cells[0]
                .windows(2)
                .map(|u| {
                    let rect = [(u[0], u[1]), (v[0], v[1])];
                    tree.divide(rect, tree.bezier(rect), 0)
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
                        axis,
                        cone,
                        curvature: p.curvature.max(q.curvature),
                        parts: Some([a, b]),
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

    /// Bézier control points of the part over `rect`, row by row in `v`.
    fn bezier(&self, rect: [(f64, f64); 2]) -> Vec<Vec<P>> {
        let g = &self.grid;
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
                    .map(|m| blossom(0, &self.poles[at..=at + p], m))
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

    fn divide(&mut self, rect: [(f64, f64); 2], net: Vec<Vec<P>>, depth: usize) -> usize {
        let mut bounds = Bounds::empty();
        net.iter().flatten().for_each(|p| bounds.include(p, 0.0));
        let flip = |net: &[Vec<P>]| -> Vec<Vec<P>> {
            (0..net[0].len())
                .map(|i| net.iter().map(|r| r[i]).collect())
                .collect()
        };
        let slope = |net: &[Vec<P>]| -> Vec<Vec<P>> {
            net.iter()
                .map(|r| {
                    let n = (r.len() - 1) as f64;
                    r.windows(2)
                        .map(|w| scale(&sub(&w[1], &w[0]), &n))
                        .collect()
                })
                .collect()
        };
        // Derivatives over the unit square, by their control vectors.
        let flat = |n: Vec<Vec<P>>| -> Vec<P> { n.into_iter().flatten().collect() };
        let (du, dv) = (slope(&net), slope(&flip(&net)));
        let twice = |n: &[Vec<P>]| {
            if n[0].len() > 1 {
                flat(slope(n))
            } else {
                vec![]
            }
        };
        let (duu, dvv, duv) = (twice(&du), twice(&dv), flat(slope(&flip(&du))));
        let (du, dv) = (flat(du), flat(dv));
        let fan = |d: &[P]| -> (P, f64, f64) {
            let axis = unit(&d.iter().fold([0.0; 3], |s, x| add(&s, x)));
            let least = d
                .iter()
                .map(|x| dot(x, &axis))
                .fold(f64::INFINITY, f64::min);
            let sine = |x: &P| norm(&cross(x, &axis)) / norm(x);
            let widest = d.iter().map(sine).fold(0.0, f64::max);
            (axis, least, if least > 0.0 { widest } else { 1.0 })
        };
        let ((tu, a, wu), (tv, b, wv)) = (fan(&du), fan(&dv));
        // The normal is a mean of the products of the control tangents. Those
        // of a flat piece agree, however much its tangents fan out.
        let normals: Vec<P> = du
            .iter()
            .flat_map(|x| dv.iter().map(move |y| cross(x, y)))
            .collect();
        let (axis, least, widest) = fan(&normals);
        let spread = if least > 0.0 { widest } else { 1.0 };
        let turn = wu.asin() + wv.asin();
        let (mut cone, mut curvature) = (2.0, f64::INFINITY);
        if spread < 1.0 && a > 0.0 && b > 0.0 {
            cone = spread.asin();
            let most = |d: &[P]| {
                let along_normal = |x: &P| dot(x, &axis).abs() + spread * norm(x);
                d.iter().map(along_normal).fold(0.0, f64::max)
            };
            let lean = (dot(&tu, &tv).abs().acos() - turn).max(0.0).cos();
            let (l, m, n) = (
                most(&duu) / (a * a),
                most(&duv) / (a * b),
                most(&dvv) / (b * b),
            );
            curvature = (l.max(n) + m) / (1.0 - lean);
        }
        let at = self.pieces.len();
        self.pieces.push(Piece {
            rect,
            bounds,
            axis,
            cone,
            curvature,
            parts: None,
        });
        // A long box around a slanted piece says little about where it is.
        let long = bounds.diagonal() * curvature.min(1e300) > LONG;
        if (cone > CONE || turn > FAN || long) && depth < 24 {
            // Split across the direction in which the tangents change most.
            let most = |d: &[P]| d.iter().map(norm).fold(0.0, f64::max);
            let (x, y, twist) = (most(&du), most(&dv), most(&duv));
            let bend = [most(&duu) / x + twist / y, most(&dvv) / y + twist / x];
            let k = if cone > CONE || turn > FAN {
                (bend[1] > bend[0]) as usize
            } else {
                (y > x) as usize
            };
            let mid = 0.5 * (rect[k].0 + rect[k].1);
            let (mut low, mut high) = (rect, rect);
            low[k].1 = mid;
            high[k].0 = mid;
            let (a, b) = if k == 0 {
                net.into_iter().map(halves).unzip()
            } else {
                let (a, b): (Vec<_>, Vec<_>) = flip(&net).into_iter().map(halves).unzip();
                (flip(&a), flip(&b))
            };
            let parts = [
                self.divide(low, a, depth + 1),
                self.divide(high, b, depth + 1),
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
        for (j, y) in b.b.iter().enumerate() {
            let at = (b.first + j) * row + a.first;
            for m in 0..3 {
                let mut c = [0.0; 3];
                for (x, p) in a.b.iter().zip(&self.poles[at..]) {
                    c = along(&c, x[m], p);
                }
                for n in 0..3 - m {
                    s[m][n] = along(&s[m][n], y[n], &c);
                }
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
    /// where on the rim that is.
    fn rim(&self, q: &P, piece: &Piece) -> (f64, [f64; 2]) {
        let mut best = (f64::INFINITY, [0.5; 2]);
        for k in self.grid.closed as usize..2 {
            let ends = self.grid.reach(k);
            for (side, end) in [(piece.rect[k].0, ends.0), (piece.rect[k].1, ends.1)] {
                if side != end {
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

    fn gap(b: &Bounds, q: &P) -> f64 {
        let d: P = std::array::from_fn(|i| (b.lo[i] - q[i]).max(q[i] - b.hi[i]).max(0.0));
        norm(&d)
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
                let mut next = parts.map(|k| (Self::gap(&self.pieces[k].bounds, q), k));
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
            let found = match best.filter(inside) {
                Some(f) => Some(f),
                None => self.drop(q, u, v),
            };
            if let Some(f) = found {
                if f.2.abs() < near {
                    near = f.2.abs();
                    best = found;
                }
            }
            let far = found.map_or(gap, |f| f.2.abs().max(gap)) * piece.curvature > FAR;
            if far {
                open = open.min(gap);
            } else if !found.as_ref().is_some_and(inside) {
                let (d, at) = self.rim(q, piece);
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
            if Self::gap(&p.bounds, q) > range {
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
            if self.rim(q, p).0 <= range {
                return UNKNOWN;
            }
            curvature = curvature.max(p.curvature);
            for (r, s) in rect.iter_mut().zip(&beside(p)) {
                *r = (r.0.min(s.0), r.1.max(s.1));
            }
        }
        let bend = curvature * (d + r);
        if bend > FAR {
            return UNKNOWN;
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

        curvature * r / (1.0 - bend)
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
        for amplitude in [0.0, 3.0, 12.0] {
            let tree = wavy(amplitude);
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
    #[test]
    fn normals_turn_no_more_than_the_bound() {
        let tree = wavy(6.0);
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
}
