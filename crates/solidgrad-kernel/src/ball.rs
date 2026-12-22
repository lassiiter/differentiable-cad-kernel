//! Points on the unit sphere and the triangles between them.

use crate::error::{Error, Result};
use crate::vec3::{add, cross, dot, scale, sub, unit, P};
use std::collections::HashMap;

/// Evenly spread points, at most `step` radians apart.
pub(crate) fn spread(step: f64) -> Vec<P> {
    let g = 0.5 * (1.0 + 5f64.sqrt());
    let mut corners: Vec<P> = Vec::new();
    for k in 0..3 {
        for (a, b) in [(1.0, g), (-1.0, g), (1.0, -g), (-1.0, -g)] {
            let mut p = [0.0; 3];
            (p[(k + 1) % 3], p[(k + 2) % 3]) = (a, b);
            corners.push(unit(&p));
        }
    }
    let close = |a: usize, b: usize| dot(&corners[a], &corners[b]) > 0.4;
    let n = (corner_angle() / step).ceil().max(1.0) as usize;
    let mut out = corners.clone();
    for a in 0..12 {
        for b in (a + 1..12).filter(|&b| close(a, b)) {
            for i in 1..n {
                let t = i as f64 / n as f64;
                let p = add(&scale(&corners[a], &(1.0 - t)), &scale(&corners[b], &t));
                out.push(unit(&p));
            }
            for c in (b + 1..12).filter(|&c| close(a, c) && close(b, c)) {
                for i in 1..n {
                    for j in 1..n - i {
                        let k = n - i - j;
                        let part = |v: usize, k: usize| scale(&corners[v], &(k as f64));
                        out.push(unit(&add(&add(&part(a, i), &part(b, j)), &part(c, k))));
                    }
                }
            }
        }
    }
    out
}

/// Angle between neighbouring corners of an icosahedron.
fn corner_angle() -> f64 {
    (1.0 / 5f64.sqrt()).acos()
}

/// Triangles between points of the unit sphere, seen from outside. No point
/// lies inside the circle through a triangle's corners.
pub(crate) fn hull(p: &[P]) -> Result<Vec<[usize; 3]>> {
    const FLAT: f64 = 1e-12;
    let failed = Error::Inconsistent("points on a sphere could not be connected");
    // Four corners that are far from one plane.
    let far = |f: &dyn Fn(&P) -> f64| {
        let best = |a: usize, b: usize| if f(&p[b]) > f(&p[a]) + 1e-6 { b } else { a };
        (0..p.len()).reduce(best)
    };
    let a = 0;
    let b = far(&|x| -dot(x, &p[a])).ok_or(failed.clone())?;
    let c = far(&|x| dot(&cross(&p[a], x), &cross(&p[a], x)) - (dot(x, &p[b]) + 1.0).min(0.1))
        .ok_or(failed.clone())?;
    let n = cross(&sub(&p[b], &p[a]), &sub(&p[c], &p[a]));
    let d = far(&|x| dot(&sub(x, &p[a]), &n).abs()).ok_or(failed.clone())?;
    let height = |t: &[usize; 3], x: &P| {
        let [a, b, c] = t.map(|i| p[i]);
        let n = cross(&sub(&b, &a), &sub(&c, &a));
        dot(&n, &sub(x, &a)) / dot(&n, &n).sqrt().max(1e-300)
    };
    if height(&[a, b, c], &p[d]).abs() < 1e-6 {
        return Err(failed);
    }
    let mut net = Net::default();
    for (t, o) in [
        ([a, b, c], d),
        ([a, c, d], b),
        ([a, d, b], c),
        ([b, d, c], a),
    ] {
        let out = height(&t, &p[o]) < 0.0;
        net.add(if out { t } else { [t[0], t[2], t[1]] });
    }
    for i in (0..p.len()).filter(|i| ![a, b, c, d].contains(i)) {
        let above = |t: &[usize; 3]| height(t, &p[i]) > FLAT;
        // Walk towards the point, then look at all triangles if that fails.
        let mut at = net.tris.len() - 1;
        for _ in 0..net.tris.len() {
            if net.alive[at] && above(&net.tris[at]) {
                break;
            }
            let t = net.tris[at];
            let side = |k: usize| dot(&cross(&p[t[k]], &p[t[(k + 1) % 3]]), &p[i]);
            let k = (0..3).min_by(|&x, &y| side(x).total_cmp(&side(y))).unwrap();
            at = net.left[&(t[(k + 1) % 3], t[k])];
        }
        if !above(&net.tris[at]) {
            let all = (0..net.tris.len()).find(|&t| net.alive[t] && above(&net.tris[t]));
            at = all.ok_or(failed.clone())?;
        }
        // Everything the point can see is one patch. Replace it by a fan.
        let mut seen = vec![at];
        let mut rim = Vec::new();
        net.alive[at] = false;
        let mut next = 0;
        while let Some(&t) = seen.get(next) {
            next += 1;
            let t = net.tris[t];
            for k in 0..3 {
                let (x, y) = (t[k], t[(k + 1) % 3]);
                let other = net.left[&(y, x)];
                if net.alive[other] && above(&net.tris[other]) {
                    net.alive[other] = false;
                    seen.push(other);
                } else if net.alive[other] {
                    rim.push((x, y));
                }
            }
        }
        rim.into_iter().for_each(|(x, y)| net.add([x, y, i]));
    }
    let mut alive = net.alive.into_iter();
    Ok(net
        .tris
        .into_iter()
        .filter(|_| alive.next().unwrap())
        .collect())
}

/// Triangles by index, and by the directed edges they lie to the left of.
#[derive(Default)]
struct Net {
    tris: Vec<[usize; 3]>,
    alive: Vec<bool>,
    left: HashMap<(usize, usize), usize>,
}

impl Net {
    fn add(&mut self, t: [usize; 3]) {
        for k in 0..3 {
            self.left.insert((t[k], t[(k + 1) % 3]), self.tris.len());
        }
        self.tris.push(t);
        self.alive.push(true);
    }
}

/// The triangles to the left of the directed sides, or all without sides.
pub(crate) fn inside(tris: Vec<[usize; 3]>, sides: &[(usize, usize)]) -> Result<Vec<[usize; 3]>> {
    if sides.is_empty() {
        return Ok(tris);
    }
    let mut left = HashMap::new();
    for (i, t) in tris.iter().enumerate() {
        for k in 0..3 {
            left.insert((t[k], t[(k + 1) % 3]), i);
        }
    }
    let walls: std::collections::HashSet<_> = sides.iter().copied().collect();
    let missing = Error::Inconsistent("an edge on a sphere needs more points");
    let mut keep = vec![false; tris.len()];
    let mut todo = Vec::new();
    for s in sides {
        todo.push(*left.get(s).ok_or(missing.clone())?);
        if !left.contains_key(&(s.1, s.0)) {
            return Err(missing);
        }
    }
    while let Some(i) = todo.pop() {
        if std::mem::replace(&mut keep[i], true) {
            continue;
        }
        let t = tris[i];
        for k in 0..3 {
            let side = (t[k], t[(k + 1) % 3]);
            if walls.contains(&side) {
                continue;
            }
            if walls.contains(&(side.1, side.0)) {
                return Err(missing);
            }
            todo.push(left[&(side.1, side.0)]);
        }
    }
    let mut keep = keep.into_iter();
    Ok(tris.into_iter().filter(|_| keep.next().unwrap()).collect())
}
