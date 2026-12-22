//! Bounded intersection of any two surfaces, and of a path with a surface.
//!
//! A signed distance changes by at most the distance travelled. That one fact
//! discards space that cannot hold an intersection.

use crate::curve::{crosses_cleanly, tangent_change, Curve, Junction, Lookup, Sample};
use crate::error::{Error, Result};
use crate::surface::Surface;
use crate::vec3::{add, along, cross, dist, dot, norm, scale, solve3, unit, Bounds, P};

/// Smallest box or interval examined, relative to the model size.
const FLOOR: f64 = 1e-5;
/// Padding for rounding in otherwise exact bounds, relative to the model size.
const ROUNDING: f64 = 1e-12;

/// Whether a gap between nearly parallel surfaces stays open within `r` of `c`.
/// The difference of the two distances vanishes wherever the surfaces meet, and
/// changes slowly where the normals agree.
fn apart(a: &Surface, b: &Surface, c: &P, r: f64) -> bool {
    let (pa, pb) = (a.project(c), b.project(c));
    let flip = dot(&pa.normal, &pb.normal).signum();
    let gap = (pa.distance - flip * pb.distance).abs();
    let turn = dist(&pa.normal, &scale(&pb.normal, &flip));
    gap > r * (turn + a.normal_change(c, r) + b.normal_change(c, r))
}

/// The nearest point of both surfaces, moving only along their normals.
fn drop_onto(a: &Surface, b: &Surface, mut x: P, limit: f64) -> Option<P> {
    let start = x;
    for _ in 0..30 {
        let (pa, pb) = (a.project(&x), b.project(&x));
        let c = dot(&pa.normal, &pb.normal);
        let det = 1.0 - c * c;
        if det < 1e-14 {
            return None;
        }
        let ka = (c * pb.distance - pa.distance) / det;
        let kb = (c * pa.distance - pb.distance) / det;
        let step = add(&scale(&pa.normal, &ka), &scale(&pb.normal, &kb));
        x = add(&x, &step);
        if dist(&x, &start) > limit {
            return None;
        }
        if norm(&step) < 1e-14 * (1.0 + norm(&x)) {
            return Some(x);
        }
    }
    None
}

/// Every branch of the intersection of `a` and `b` that enters `bounds`.
/// Open branches run past the boundary.
pub fn intersect(
    a: &Surface,
    b: &Surface,
    bounds: &Bounds,
    size: f64,
    tol: f64,
) -> Result<Vec<Curve>> {
    Ok(intersect_where(a, b, bounds, size, tol, |_, _| Ok(true))?.0)
}

/// Find the junction of two surfaces near `x`, if there is one.
///
/// On the first surface, the distance to the second is stationary where the
/// normals agree. The surfaces are tangent if that distance is also zero.
fn junction(a: &Surface, b: &Surface, mut x: P, size: f64) -> Result<Option<Junction>> {
    let start = x;
    let h = 1e-4 * size;
    let na = a.project(&x).normal;
    let flip = dot(&na, &b.project(&x).normal).signum();
    let lean = |x: &P| add(&b.project(x).normal, &scale(&a.project(x).normal, &-flip));
    let frame = |x: &P| {
        let n = a.project(x).normal;
        let side = if n[0].abs() < 0.6 {
            [1.0, 0.0, 0.0]
        } else {
            [0.0, 1.0, 0.0]
        };
        let u = unit(&cross(&n, &side));
        (n, u, cross(&n, &u))
    };
    // Rate of `lean` as the point moves along `t`.
    let turning = |x: &P, t: &P| {
        let back = scale(&lean(&along(x, -h, t)), &-1.0);
        scale(&add(&lean(&along(x, h, t)), &back), &(0.5 / h))
    };
    let mut last = f64::INFINITY;
    for _ in 0..12 {
        let (n, u, v) = frame(&x);
        let (off, d) = (lean(&x), a.project(&x).distance);
        let (hu, hv) = (turning(&x, &u), turning(&x, &v));
        let row = |t: &P| add(&scale(&u, &dot(&hu, t)), &scale(&v, &dot(&hv, t)));
        let rhs = [-d, -dot(&off, &u), -dot(&off, &v)];
        // Rows have the size of a curvature, so scale them to compare.
        let rows = [n, scale(&row(&u), &size), scale(&row(&v), &size)];
        let Some(step) = solve3(&rows, [rhs[0], size * rhs[1], size * rhs[2]]) else {
            return Ok(None);
        };
        x = add(&x, &step);
        last = norm(&step);
        if dist(&x, &start) > 0.05 * size {
            return Ok(None);
        }
        if last < 1e-13 * size {
            break;
        }
    }
    if last > 1e-10 * size {
        return Ok(None);
    }
    let gap = b.project(&x).distance.abs();
    if gap > 1e-7 * size {
        return Ok(None);
    }
    if gap > 1e-9 * size {
        return Err(Error::Tangent { at: x });
    }
    // The gap between the surfaces is a quadratic form in the tangent plane.
    let (_, u, v) = frame(&x);
    let (hu, hv) = (turning(&x, &u), turning(&x, &v));
    let (p, q, r) = (
        dot(&hu, &u),
        0.5 * (dot(&hu, &v) + dot(&hv, &u)),
        dot(&hv, &v),
    );
    let (mean, half) = (0.5 * (p + r), (0.5 * (p - r)).hypot(q));
    let (high, low) = (mean + half, mean - half);
    let most = (a.normal_change(&x, h) + b.normal_change(&x, h)) / h;
    let least = high.abs().min(low.abs());
    if least < 1e-3 * most {
        return Ok(None);
    }
    let mut arms = Vec::new();
    if high > 0.0 && low < 0.0 {
        let angle = 0.5 * q.atan2(0.5 * (p - r));
        let main = along(&scale(&u, &angle.cos()), angle.sin(), &v);
        let other = along(&scale(&u, &-angle.sin()), angle.cos(), &v);
        let (s, t) = ((-low).sqrt(), high.sqrt());
        for (i, j) in [(1.0, 1.0), (-1.0, 1.0), (-1.0, -1.0), (1.0, -1.0)] {
            arms.push(unit(&along(&scale(&main, &(i * s)), j * t, &other)));
        }
    }
    Ok(Some(Junction {
        p: x,
        arms,
        reach: 0.2 * least / (most * most),
    }))
}

/// `intersect`, but tangency is ignored inside balls that do not `matter`. Also
/// returns the junctions of the curves, and points where the surfaces only touch.
pub fn intersect_where(
    a: &Surface,
    b: &Surface,
    bounds: &Bounds,
    size: f64,
    tol: f64,
    matters: impl Fn(&P, f64) -> Result<bool>,
) -> Result<(Vec<Curve>, Vec<Junction>)> {
    let mut seeds: Vec<P> = Vec::new();
    let mut junctions: Vec<Junction> = Vec::new();
    let mut stack = vec![*bounds];
    while let Some(cell) = stack.pop() {
        let c = cell.center();
        let r = 0.5 * cell.diagonal();
        let reach = r + ROUNDING * size;
        let (pa, pb) = (a.project(&c), b.project(&c));
        if pa.distance.abs() > reach || pb.distance.abs() > reach || apart(a, b, &c, reach) {
            continue;
        }
        if junctions.iter().any(|j| dist(&j.p, &c) + r < j.reach) {
            continue;
        }
        if crosses_cleanly(a, b, &c, 3.0 * r) {
            // One arc at most. If it enters the cell it passes within 2r.
            let Some(q) = drop_onto(a, b, c, 3.0 * r).filter(|q| dist(q, &c) <= 2.0 * r) else {
                continue;
            };
            if bounds.contains(&q) {
                if !a.runs_out(&q) && !b.runs_out(&q) {
                    seeds.push(q);
                }
                continue;
            }
            if r < FLOOR * size {
                continue;
            }
        } else {
            if r < 0.002 * size {
                if let Some(j) = junction(a, b, c, size)? {
                    let known = junctions.iter().any(|k| dist(&k.p, &j.p) < 1e-7 * size);
                    if !known && bounds.contains(&j.p) {
                        junctions.push(j);
                        // Look at this cell again with the junction known.
                        stack.push(cell);
                        continue;
                    }
                }
            }
            if !matters(&c, r)? {
                continue;
            }
            if r < FLOOR * size {
                return Err(Error::Tangent { at: c });
            }
        }
        stack.extend(cell.split());
    }
    let mut found: Vec<Curve> = Vec::new();
    for j in &junctions {
        for arm in &j.arms {
            let ends_here = |c: &Curve| {
                let (s, e) = (&c.nodes[0], &c.nodes[c.nodes.len() - 1]);
                let same = |p: &P, d: P| dist(p, &j.p) < 1e-7 * size && dot(&d, arm) > 1.0 - 1e-6;
                same(&s.p, s.tangent) || same(&e.p, scale(&e.tangent, &-1.0))
            };
            if !found.iter().any(ends_here) {
                found.push(Curve::arm(a, b, j, *arm, bounds, tol, &junctions)?);
            }
        }
    }
    // Seeds that no curve so far passes through start a new one.
    let mut checked = 0;
    loop {
        for curve in &found[checked..] {
            let known = Lookup::new(curve);
            let mut left = Vec::new();
            for q in seeds {
                if !known.holds(a, b, &q, 1e-9 * size)? {
                    left.push(q);
                }
            }
            seeds = left;
        }
        checked = found.len();
        let Some(q) = seeds.first() else {
            return Ok((found, junctions));
        };
        found.push(Curve::trace(a, b, *q, bounds, tol)?);
    }
}

/// Something that can be cut by a surface.
pub trait Path {
    fn at(&self, t: f64) -> Result<Sample>;
    /// Largest turn of the tangent within `r` of `c`.
    fn turn(&self, c: &P, r: f64) -> f64;
}

/// A straight probe.
pub struct Line {
    pub from: P,
    pub dir: P,
}

impl Path for Line {
    fn at(&self, t: f64) -> Result<Sample> {
        Ok(Sample {
            p: along(&self.from, t, &self.dir),
            tangent: self.dir,
            speed: 1.0,
        })
    }
    fn turn(&self, _: &P, _: f64) -> f64 {
        0.0
    }
}

/// A curve together with its surfaces.
pub struct Bound<'a> {
    pub curve: &'a Curve,
    pub a: &'a Surface,
    pub b: &'a Surface,
}

impl Path for Bound<'_> {
    fn at(&self, t: f64) -> Result<Sample> {
        self.curve.eval(self.a, self.b, t)
    }
    fn turn(&self, c: &P, r: f64) -> f64 {
        tangent_change(self.a, self.b, c, r)
    }
}

/// A place where a path meets a surface.
#[derive(Clone, Copy, Debug)]
pub struct Hit {
    pub t: f64,
    pub at: Sample,
    /// False when the path is tangent there or ends on the surface.
    pub clean: bool,
}

/// All places where `path` meets `s` for `t0 <= t <= t1` inside `bounds`.
pub fn crossings(
    path: &impl Path,
    (t0, t1): (f64, f64),
    s: &Surface,
    bounds: &Bounds,
    size: f64,
) -> Result<Vec<Hit>> {
    let near = 1e-8 * size;
    let mut hits: Vec<Hit> = Vec::new();
    let mut stack = vec![(t0, t1)];
    while let Some((lo, hi)) = stack.pop() {
        let mid = 0.5 * (lo + hi);
        let at = path.at(mid)?;
        // Arc length exceeds stored length slightly on curved spans.
        let r = 0.55 * (hi - lo) + near;
        let foot = s.project(&at.p);
        if foot.distance.abs() > r || !bounds.touches_ball(&at.p, r) {
            continue;
        }
        let slope = dot(&at.tangent, &foot.normal).abs();
        let bend = path.turn(&at.p, r) + s.normal_change(&at.p, r);
        if foot.distance.abs() > r * (slope + bend) + near {
            // The path stays on one side, however close it passes.
            continue;
        }
        if slope <= bend {
            if hi - lo < FLOOR * size {
                hits.push(Hit {
                    t: mid,
                    at,
                    clean: false,
                });
                continue;
            }
            stack.extend([(lo, mid), (mid, hi)]);
            continue;
        }
        let value = |t: f64| -> Result<(f64, Sample)> {
            let x = path.at(t)?;
            Ok((s.project(&x.p).distance, x))
        };
        let ((mut fa, xa), (mut fb, xb)) = (value(lo)?, value(hi)?);
        let ends = [(lo, t0, fa, xa), (hi, t1, fb, xb)];
        if let Some(e) = ends.iter().find(|e| e.1 == e.0 && e.2.abs() <= near) {
            hits.push(Hit {
                t: e.0,
                at: e.3,
                clean: false,
            });
            continue;
        }
        // Half-open, so a root shared by two intervals is counted once.
        if (fa >= 0.0) == (fb >= 0.0) {
            continue;
        }
        let (mut a, mut b) = (lo, hi);
        for i in 0..100 {
            let mut t = b - fb * (b - a) / (fb - fa);
            if i % 3 == 2 || !(t > a && t < b) {
                t = 0.5 * (a + b);
            }
            let f = value(t)?.0;
            if (f >= 0.0) == (fa >= 0.0) {
                (a, fa) = (t, f);
            } else {
                (b, fb) = (t, f);
            }
            if f == 0.0 || b - a < 1e-15 * (1.0 + b.abs()) {
                break;
            }
        }
        let t = if fa.abs() < fb.abs() { a } else { b };
        hits.push(Hit {
            t,
            at: path.at(t)?,
            clean: true,
        });
    }
    hits.sort_by(|a, b| a.t.total_cmp(&b.t));
    Ok(hits)
}
