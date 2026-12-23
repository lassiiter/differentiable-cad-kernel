//! The surfaces of a STEP file.

use super::file::{Entity, Value};
use super::path::{check_net, moved, plain_knots, Axes, Shape, Space, Thread};
use super::{about, fail, ReadResult};
use crate::offset::lifted;
use crate::primitive::{frame, record};
use crate::scalar::Var;
use crate::spline::{Grid, MARGIN};
use crate::surface::{Kind, Surface};
use crate::vec3::{along, cross, dist, dot, norm, scale, sub, unit, Bounds, P};
use std::f64::consts::{FRAC_1_SQRT_2, TAU};
use std::sync::Arc;

/// A surface, and whether its normal points the other way than in the file.
#[derive(Clone)]
pub struct Form {
    pub shape: Surface<Var>,
    pub flipped: bool,
}

/// What two points of a net may differ by, as a share of its size, to be one.
const SAME: f64 = 1e-7;

fn round(kind: Kind, f: &Axes, a: f64, b: f64) -> Form {
    Form {
        shape: frame(kind, f.at.map(Var::from), f.x, f.z, a.into(), b.into()),
        flipped: false,
    }
}

impl Space<'_> {
    /// A surface as far as it covers these points of the edges on it.
    pub fn form(&self, id: u64, cover: &[P]) -> ReadResult<Form> {
        let e = self.get(id)?;
        let size = |i: usize| Ok(e.number(i)? * self.length);
        let axes = || self.axes(e.link(1)?);
        Ok(match e.name() {
            "PLANE" => round(Kind::Plane, &axes()?, 0.0, 0.0),
            "CYLINDRICAL_SURFACE" => round(Kind::Cylinder, &axes()?, size(2)?, 0.0),
            "SPHERICAL_SURFACE" => round(Kind::Sphere, &axes()?, size(2)?, 0.0),
            "CONICAL_SURFACE" => {
                let half = e.number(3)? * self.angle;
                if !(half.sin().abs() > 1e-9 && half.cos() > 1e-9) {
                    return fail(Some(id), "a cone is flat or has no slope");
                }
                round(Kind::Cone, &axes()?, size(2)?, half)
            }
            "TOROIDAL_SURFACE" => round(Kind::Torus, &axes()?, size(2)?, size(3)?),
            "DEGENERATE_TOROIDAL_SURFACE" => {
                // The part near the axis is that of a centre beyond it.
                let far = if e.yes(4) { 1.0 } else { -1.0 };
                round(Kind::Torus, &axes()?, far * size(2)?, size(3)?)
            }
            "SURFACE_OF_LINEAR_EXTRUSION" => self.extruded(&e, cover)?,
            "SURFACE_OF_REVOLUTION" => self.turned(&e, cover)?,
            "OFFSET_SURFACE" => {
                let base = self.form(e.link(1)?, cover)?;
                let by = if base.flipped { -size(2)? } else { size(2)? };
                let reach = extent(cover.iter()).diagonal();
                let shape = lifted(&record("", "", base.shape), &by.into(), reach);
                Form {
                    shape: about(id, shape)?,
                    flipped: base.flipped,
                }
            }
            "RECTANGULAR_TRIMMED_SURFACE" => {
                let base = self.form(e.link(1)?, cover)?;
                // Trims can run backwards, which turns the surface over.
                let turned = e.yes(6) != e.yes(7);
                Form {
                    flipped: base.flipped != turned,
                    ..base
                }
            }
            "CURVE_BOUNDED_SURFACE" => self.form(e.link(1)?, cover)?,
            _ if e.has("B_SPLINE_SURFACE") || e.name().contains("_SURFACE") => self.net(&e)?,
            other => return fail(Some(id), format!("surfaces of type {other} cannot be read")),
        })
    }

    fn net(&self, e: &Entity) -> ReadResult<Form> {
        let (basic, knots) = if e.has("B_SPLINE_SURFACE") {
            let own = |name: &str| e.part(name).unwrap_or(&[]);
            (
                e.part("B_SPLINE_SURFACE")?,
                own("B_SPLINE_SURFACE_WITH_KNOTS"),
            )
        } else {
            let all = &e.values()[1..];
            (all, all.get(7..).unwrap_or(&[]))
        };
        let [p, q, columns, ..] = basic else {
            return fail(Some(e.id), "a spline lacks its poles");
        };
        let degree = [p.number(e.id)? as usize, q.number(e.id)? as usize];
        // STEP lists poles by `u` first.
        let columns = columns.list(e.id)?;
        let count = [
            columns.len(),
            columns
                .first()
                .map_or(0, |c| c.list(e.id).map_or(0, <[_]>::len)),
        ];
        let by_rows = |all: Vec<Vec<f64>>| -> Vec<f64> {
            (0..count[1])
                .flat_map(|j| all.iter().map(move |c| c[j]))
                .collect()
        };
        let mut poles = vec![[0.0; 3]; count[0] * count[1]];
        for (i, column) in columns.iter().enumerate() {
            let column = column.links(e.id)?;
            if column.len() != count[1] {
                return fail(Some(e.id), "the poles of a spline are no grid");
            }
            for (j, p) in column.into_iter().enumerate() {
                poles[j * count[0] + i] = self.point(p)?;
            }
        }
        let knots = match knots {
            [mu, mv, ku, kv, ..] => [
                self.knots(e.id, [mu, ku], count[0] + degree[0] + 1)?,
                self.knots(e.id, [mv, kv], count[1] + degree[1] + 1)?,
            ],
            _ => [0, 1]
                .map(|k| plain_knots(e, degree[k], count[k]))
                .into_iter()
                .collect::<ReadResult<Vec<_>>>()?
                .try_into()
                .unwrap(),
        };
        let weights = match e.part("RATIONAL_B_SPLINE_SURFACE") {
            Ok(w) => {
                let all = w.first().unwrap_or(&Value::Nothing).list(e.id)?;
                let all: Vec<Vec<f64>> = all
                    .iter()
                    .map(|c| c.numbers(e.id))
                    .collect::<ReadResult<_>>()?;
                if all.len() != count[0] || all.iter().any(|c| c.len() != count[1]) {
                    return fail(Some(e.id), "the weights of a spline do not fit its poles");
                }
                Some(by_rows(all))
            }
            Err(_) => None,
        };
        Net {
            degree,
            knots,
            poles,
            weights,
        }
        .form(e.id)
    }

    /// A curve moved along a straight line.
    fn extruded(&self, e: &Entity, cover: &[P]) -> ReadResult<Form> {
        let way = unit(&self.vector(e.link(2)?)?);
        let (shape, same) = self.curve(e.link(1)?)?;
        let flipped = !same;
        match &shape {
            Shape::Line { at, way: x } => {
                let z = cross(x, &way);
                if norm(&z) < 1e-9 {
                    return fail(Some(e.id), "a swept surface has no area");
                }
                let (x, z) = (*x, unit(&z));
                let f = Axes {
                    at: *at,
                    x,
                    y: cross(&z, &x),
                    z,
                };
                return Ok(Form {
                    flipped,
                    ..round(Kind::Plane, &f, 0.0, 0.0)
                });
            }
            Shape::Round { at, x, y } => {
                let z = unit(&cross(x, y));
                let equal = (norm(x) - norm(y)).abs() < 1e-12 * norm(x);
                if equal && norm(&cross(&z, &way)) < 1e-12 {
                    let turned = dot(&z, &way) < 0.0;
                    let f = Axes {
                        at: *at,
                        x: unit(x),
                        y: unit(y),
                        z,
                    };
                    // Its normal points out if the curve runs left around the way.
                    return Ok(Form {
                        flipped: flipped != turned,
                        ..round(Kind::Cylinder, &f, norm(x), 0.0)
                    });
                }
            }
            _ => {}
        }
        let Some(curve) = self.whole(&shape, cover, &way) else {
            return fail(Some(e.id), "a swept curve has no end");
        };
        // How far along the way the points can lie from the curve.
        let span = |all: &mut dyn Iterator<Item = &P>| {
            all.map(|p| dot(p, &way))
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), x| {
                    (a.min(x), b.max(x))
                })
        };
        let (own, far) = (span(&mut curve.poles.iter()), span(&mut cover.iter()));
        let (mut lo, mut hi) = (far.0 - own.1, far.1 - own.0);
        if !(lo < hi) {
            (lo, hi) = (-0.5 * (own.1 - own.0), 0.5 * (own.1 - own.0));
        }
        let mut poles = moved(&curve, &scale(&way, &lo));
        poles.extend(moved(&curve, &scale(&way, &hi)));
        let made = Net {
            degree: [curve.grid.degree[0], 1],
            knots: [curve.grid.knots[0].clone(), vec![lo, lo, hi, hi]],
            poles,
            weights: curve.grid.weights.as_ref().map(|w| (**w).clone()),
        };
        let form = made.form(e.id)?;
        Ok(Form {
            flipped: form.flipped != flipped,
            ..form
        })
    }

    /// All of a curve that ends or closes, or else what lies beside the points.
    fn whole(&self, shape: &Shape, cover: &[P], way: &P) -> Option<Thread> {
        if let Some(t) = shape.thread(None) {
            return Some(t);
        }
        // The points may have moved off the curve along the way of a sweep.
        let (at, x, y) = match shape {
            Shape::Line { at, way } => (at, way, None),
            Shape::Hyperbola { at, x, y } | Shape::Parabola { at, x, y } => (at, x, Some(y)),
            _ => return None,
        };
        let main = y.unwrap_or(x);
        let side = along(main, -dot(main, way), way);
        let of = |p: &P| dot(&sub(p, at), &side) / dot(main, &side);
        let mut ts: Vec<f64> = cover.iter().map(of).collect();
        if let Shape::Hyperbola { .. } = shape {
            ts.iter_mut().for_each(|t| *t = t.asinh());
        }
        let (lo, hi) = ts
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), t| {
                (a.min(*t), b.max(*t))
            });
        let pad = 0.05 * (hi - lo);
        (hi > lo).then(|| shape.thread(Some((lo - pad, hi + pad))))?
    }

    /// A curve turned around an axis.
    fn turned(&self, e: &Entity, cover: &[P]) -> ReadResult<Form> {
        let axis = self.axes(e.link(2)?)?;
        let (z, o) = (axis.z, axis.at);
        let (shape, same) = self.curve(e.link(1)?)?;
        let flipped = !same;
        // Distance from the axis with its direction, and height.
        let place = |p: &P| {
            let w = sub(p, &o);
            let up = dot(&w, &z);
            let out = along(&w, -up, &z);
            (norm(&out), up, out)
        };
        let reach = extent(cover.iter()).diagonal();
        let simple = |s: Surface, way: &dyn Fn(&P) -> P, at: &P| {
            // The normal of a turned curve is that of the turn times that of the curve.
            let n = cross(&cross(&z, &sub(at, &o)), &way(at));
            let flat = dot(&s.project(at).normal, &n) < 0.0;
            let none = vec![vec![]; s.params().len()];
            Form {
                shape: s.moving(&none),
                flipped: flat != flipped,
            }
        };
        match &shape {
            Shape::Line { at, way } => {
                // A point of the line that is not on the axis.
                let far = [*at, along(at, reach, way)];
                let at = if place(&far[0]).0 > place(&far[1]).0 {
                    far[0]
                } else {
                    far[1]
                };
                let (r, up, out) = place(&at);
                let skew = dot(&cross(&unit(&out), &z), way).abs();
                if r > 1e-9 * reach && skew < 1e-9 {
                    let n = unit(&cross(&cross(&z, &unit(&out)), way));
                    let s = Surface::ring(along(&o, up, &z), &z, &out, &n);
                    return Ok(simple(s, &|_| *way, &at));
                }
            }
            Shape::Round { at, x, y } => {
                let (r, up, out) = place(at);
                let own = unit(&cross(x, y));
                let size = norm(x);
                let equal = (size - norm(y)).abs() < 1e-12 * size;
                let flat = dot(&own, &z).abs() < 1e-9
                    && (r < 1e-9 * size || dot(&own, &unit(&out)).abs() < 1e-9);
                if equal && flat {
                    let side = |p: &P| cross(&own, &sub(p, at));
                    if r < 1e-9 * size {
                        let x = unit(&cross(&own, &z));
                        let f = Axes {
                            at: *at,
                            x,
                            y: cross(&z, &x),
                            z,
                        };
                        let s = round(Kind::Sphere, &f, size, 0.0).shape.value();
                        return Ok(simple(s, &side, &along(at, size, &x)));
                    }
                    let x = unit(&out);
                    let c = along(&o, up, &z);
                    // Of a ring that meets its axis, the curve covers one side.
                    let ends = [1.0, -1.0].map(|k| along(at, k * size, &x));
                    let near = size > r
                        && cover.iter().any(|p| {
                            let (d, h, _) = place(p);
                            let off = |far: f64| ((d - far).hypot(h - up) - size).abs();
                            off(-r) + 1e-6 * size < off(r)
                        });
                    let f = Axes {
                        at: c,
                        x,
                        y: cross(&z, &x),
                        z,
                    };
                    let s = round(Kind::Torus, &f, if near { -r } else { r }, size)
                        .shape
                        .value();
                    return Ok(simple(s, &side, &ends[near as usize]));
                }
            }
            _ => {}
        }
        let Some(curve) = self.whole(&shape, cover, &[0.0; 3]) else {
            return fail(Some(e.id), "a turned curve has no end");
        };
        // Four quarter turns, each a parabola with a weight in the middle.
        const RING: [[f64; 3]; 9] = {
            let c = FRAC_1_SQRT_2;
            [
                [1.0, 0.0, 1.0],
                [1.0, 1.0, c],
                [0.0, 1.0, 1.0],
                [-1.0, 1.0, c],
                [-1.0, 0.0, 1.0],
                [-1.0, -1.0, c],
                [0.0, -1.0, 1.0],
                [1.0, -1.0, c],
                [1.0, 0.0, 1.0],
            ]
        };
        let (mut poles, mut weights) = (vec![], vec![]);
        for (i, p) in curve.poles.iter().enumerate() {
            let (_, up, out) = place(p);
            let (c, side) = (along(&o, up, &z), cross(&z, &out));
            let own = curve.grid.weights.as_ref().map_or(1.0, |w| w[i]);
            for [a, b, w] in RING {
                poles.push(along(&along(&c, a, &out), b, &side));
                weights.push(own * w);
            }
        }
        let quarter = |k: usize| 0.25 * TAU * k as f64;
        let made = Net {
            degree: [2, curve.grid.degree[0]],
            knots: [
                [0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4].map(quarter).to_vec(),
                curve.grid.knots[0].clone(),
            ],
            poles,
            weights: Some(weights),
        };
        let form = made.form(e.id)?;
        Ok(Form {
            flipped: form.flipped != flipped,
            ..form
        })
    }
}

fn extent<'a>(all: impl Iterator<Item = &'a P>) -> Bounds {
    let mut b = Bounds::empty();
    all.for_each(|p| b.include(p, 0.0));
    b
}

#[derive(Clone)]
/// A spline surface as files give it, with full knots and poles row by row in `v`.
struct Net {
    degree: [usize; 2],
    knots: [Vec<f64>; 2],
    poles: Vec<P>,
    weights: Option<Vec<f64>>,
}

impl Net {
    fn count(&self, k: usize) -> usize {
        self.knots[k].len() - self.degree[k] - 1
    }

    /// The other way around: `u` for `v`.
    fn swapped(self) -> Net {
        let [m, n] = [self.count(0), self.count(1)];
        let at = || (0..m).flat_map(|i| (0..n).map(move |j| j * m + i));
        let [p, q] = self.degree;
        let [u, v] = self.knots;
        Net {
            degree: [q, p],
            knots: [v, u],
            poles: at().map(|i| self.poles[i]).collect(),
            weights: self.weights.map(|w| at().map(|i| w[i]).collect()),
        }
    }

    /// The same surface with poles where its rows begin and end. Files leave out the
    /// repeats of the end knots of a closed spline.
    fn clamped(mut self) -> Net {
        let p = self.degree[0];
        let n = self.count(0);
        let [from, to] = [self.knots[0][p], self.knots[0][n]];
        let ends = [&self.knots[0][..=p], &self.knots[0][n..]];
        if ends[0].iter().all(|t| *t == from) && ends[1].iter().all(|t| *t == to) {
            return self;
        }
        let even = vec![1.0; self.poles.len()];
        let weights = self.weights.as_ref().unwrap_or(&even);
        let heavy = |(p, w): (&P, &f64)| [p[0] * w, p[1] * w, p[2] * w, *w];
        let all: Vec<[f64; 4]> = self.poles.iter().zip(weights).map(heavy).collect();
        let old = self.knots[0].clone();
        let inside = old[p + 1..n].iter().filter(|t| **t > from && **t < to);
        let mut knots = vec![from; p + 1];
        knots.extend(inside);
        knots.extend(vec![to; p + 1]);
        let mut out: Vec<[f64; 4]> = vec![];
        for row in all.chunks(n) {
            for at in knots.windows(p + 2).take(knots.len() - p - 1) {
                // De Boor's rule, with one of the new pole's own knots at each level.
                let k = old.partition_point(|t| *t <= at[0]) - 1;
                let mut d = row[k - p..=k].to_vec();
                for r in 1..=p {
                    for j in (r..=p).rev() {
                        let i = k - p + j;
                        let w = (at[r] - old[i]) / (old[i + p - r + 1] - old[i]);
                        d[j] = [0, 1, 2, 3].map(|c| (1.0 - w) * d[j - 1][c] + w * d[j][c]);
                    }
                }
                out.push(d[p]);
            }
        }
        self.knots[0] = knots;
        self.poles = out
            .iter()
            .map(|q| [q[0] / q[3], q[1] / q[3], q[2] / q[3]])
            .collect();
        self.weights = self.weights.map(|_| out.iter().map(|q| q[3]).collect());
        self
    }

    /// Whether the first and the last pole of every row agree.
    fn closes(&self, size: f64) -> bool {
        let (n, p) = (self.count(0), self.degree[0]);
        let knots = &self.knots[0];
        let clamped = knots[0] == knots[p] && knots[n] == knots[n + p];
        let meets = |row: &[P]| dist(&row[0], &row[n - 1]) <= SAME * size;
        let even = |row: &[f64]| (row[0] / row[n - 1] - 1.0).abs() < 1e-9;
        clamped
            && self.poles.chunks(n).all(meets)
            && self.weights.iter().all(|w| w.chunks(n).all(even))
    }

    fn form(mut self, id: u64) -> ReadResult<Form> {
        let weights = self.weights.as_deref();
        let [u, v] = &self.knots;
        check_net(id, [u, v], self.degree, self.poles.len(), weights)?;
        self.weights = self
            .weights
            .filter(|w| w.iter().any(|x| (x / w[0] - 1.0).abs() > 1e-14));
        self = self.clamped().swapped().clamped().swapped();
        let size = extent(self.poles.iter()).diagonal();
        let closed = self.closes(size);
        let turned = self.clone().swapped();
        let flipped = turned.closes(size);
        if closed && flipped {
            return fail(
                Some(id),
                "spline surfaces that close both ways cannot be read yet",
            );
        }
        if flipped {
            self = turned;
        }
        // A side that shrinks to a point has no normal there.
        let n = self.count(0);
        let row = |r: &[P]| r.iter().all(|p| dist(p, &r[0]) <= SAME * size);
        let ends = [&self.poles[..n], &self.poles[self.poles.len() - n..]];
        let column = |i: usize| {
            self.poles
                .iter()
                .skip(i)
                .step_by(n)
                .copied()
                .collect::<Vec<P>>()
        };
        if ends.into_iter().any(row) || row(&column(0)) || row(&column(n - 1)) {
            return fail(
                Some(id),
                "spline surfaces with a side that shrinks to a point cannot be read yet",
            );
        }
        let grid = if closed || flipped {
            self.close_up()
        } else {
            self.open()
        };
        let shape = Surface::spline(
            Arc::new(grid),
            self.poles.into_iter().map(|p| p.map(Var::from)).collect(),
        );
        Ok(Form { shape, flipped })
    }

    fn open(&self) -> Grid {
        let mut grid = Grid::uniform([1, 1], [2, 2]);
        grid.degree = self.degree;
        grid.knots = self.knots.clone();
        grid.weights = self.weights.clone().map(Arc::new);
        with_margin(grid)
    }

    /// The same net without its last column, closed around `u`.
    fn close_up(&mut self) -> Grid {
        let (n, p) = (self.count(0), self.degree[0]);
        let knots = &self.knots[0];
        let (a, b) = (knots[p], knots[n]);
        let turn = |t: f64| TAU * (t - a) / (b - a);
        let mut each: Vec<(f64, usize)> = vec![(0.0, p)];
        for t in &knots[p + 1..n] {
            match each.last_mut() {
                Some((x, n)) if *x == turn(*t) => *n += 1,
                _ => each.push((turn(*t), 1)),
            }
        }
        each.push((TAU, p));
        // Rows start `p - 1` poles before the seam.
        let place = |k: usize| (k + n - p) % (n - 1);
        let columns = n - 1 + p;
        let rows = self.poles.len() / n;
        let at: Vec<usize> = (0..rows)
            .flat_map(|j| (0..columns).map(move |k| j * n + place(k)))
            .collect();
        self.poles = at.iter().map(|i| self.poles[*i]).collect();
        self.weights = self
            .weights
            .take()
            .map(|w| at.iter().map(|i| w[*i]).collect());
        let mut grid = Grid::between([p, 1], [&each, &[(0.0, 1), (1.0, 1)]], true);
        grid.degree[1] = self.degree[1];
        grid.knots[1] = self.knots[1].clone();
        grid.weights = self.weights.clone().map(Arc::new);
        with_margin(grid)
    }
}

/// How far the surface can go on past its ends. A polynomial means little far outside its
/// own strip, and weights must not fall to zero there.
fn with_margin(mut grid: Grid) -> Grid {
    let open = grid.closed as usize..2;
    let share = open.map(|k| {
        let b = grid.breaks(k);
        let n = b.len() - 1;
        0.2 * (b[1] - b[0]).min(b[n] - b[n - 1]) / (b[n] - b[0])
    });
    grid.margin = share.fold(MARGIN, f64::min);
    while !grid.pulls() && grid.margin > 1e-6 {
        grid.margin *= 0.5;
    }
    grid
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn clamping_keeps_the_shape() {
        let knots = vec![-2.0, -1.0, 0.0, 0.0, 1.0, 2.5, 3.0, 4.0, 4.0, 5.0, 6.0];
        let row = |v: f64| (0..7).map(move |i| [i as f64, v, (1.7 * i as f64).sin() * (1.0 + v)]);
        let net = Net {
            degree: [3, 1],
            knots: [knots, vec![0.0, 0.0, 1.0, 1.0]],
            poles: row(0.0).chain(row(1.0)).collect(),
            weights: Some((0..14).map(|i| 1.0 + 0.1 * (i % 5) as f64).collect()),
        };
        let at = |n: &Net, u: f64| {
            let sum = |s: P, (i, w): (usize, [f64; 3])| along(&s, w[0], &n.poles[i]);
            n.open().weights(u, 0.3).into_iter().fold([0.0; 3], sum)
        };
        let tight = net.clone().clamped();
        assert!(tight.knots[0][..4] == [0.0; 4] && tight.knots[0][tight.count(0)..] == [4.0; 4]);
        for k in 0..=40 {
            let u = 0.1 * k as f64;
            assert!(dist(&at(&net, u), &at(&tight, u)) < 1e-13, "{u}");
        }
    }
}
