//! Bounded intersection of any two surfaces, and of a path with a surface.
//!
//! A signed distance changes by at most the distance travelled. That one fact
//! discards space that cannot hold an intersection.

use crate::curve::{crosses_cleanly, tangent_change, Curve, Sample};
use crate::error::{Error, Result};
use crate::surface::Surface;
use crate::vec3::{add, along, dist, dot, norm, scale, sub, Bounds, P};

/// Smallest box or interval examined, relative to the model size.
const FLOOR: f64 = 1e-5;
/// Padding for rounding in otherwise exact bounds, relative to the model size.
const ROUNDING: f64 = 1e-12;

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
    let mut found: Vec<Curve> = Vec::new();
    let mut stack = vec![*bounds];
    while let Some(cell) = stack.pop() {
        let c = cell.center();
        let r = 0.5 * cell.diagonal();
        let reach = r + ROUNDING * size;
        if a.project(&c).distance.abs() > reach || b.project(&c).distance.abs() > reach {
            continue;
        }
        if crosses_cleanly(a, b, &c, 3.0 * r) {
            // One arc at most. If it enters the cell it passes within 2r.
            let Some(q) = drop_onto(a, b, c, 3.0 * r).filter(|q| dist(q, &c) <= 2.0 * r) else {
                continue;
            };
            if bounds.contains(&q) {
                let mut known = false;
                for curve in &found {
                    known |= curve.locate(a, b, &q, 1e-9 * size)?.is_some();
                }
                if !known {
                    found.push(Curve::trace(a, b, q, bounds, tol)?);
                }
                continue;
            }
            if r < FLOOR * size {
                continue;
            }
        } else if r < FLOOR * size {
            return Err(Error::Tangent { at: c });
        }
        stack.extend(cell.split());
    }
    Ok(found)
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
        if slope <= path.turn(&at.p, r) + s.normal_change(&at.p, r) {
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

/// Distance from `p` to the stretch `t0..t1` of a curve, if below `within`.
pub fn is_near(path: &Bound, (t0, t1): (f64, f64), p: &P, within: f64) -> Result<bool> {
    let mut ts = vec![t0];
    ts.extend(path.curve.breaks(t0, t1));
    ts.push(t1);
    for w in ts.windows(2) {
        let (a, b) = (path.at(w[0])?.p, path.at(w[1])?.p);
        let chord = sub(&b, &a);
        let len = norm(&chord);
        let s = (dot(&sub(p, &a), &chord) / (len * len)).clamp(0.0, 1.0);
        if dist(p, &along(&a, s, &chord)) > 0.3 * len + within {
            continue;
        }
        let mut t = w[0] + s * (w[1] - w[0]);
        let mut x = path.at(t)?;
        for _ in 0..8 {
            let step = dot(&sub(p, &x.p), &x.tangent) / x.speed;
            t = (t + step).clamp(w[0], w[1]);
            x = path.at(t)?;
            if step.abs() < 1e-3 * within {
                break;
            }
        }
        if dist(&x.p, p) <= within {
            return Ok(true);
        }
    }
    Ok(false)
}
