//! Fillets that narrow to a point, where the walls beside them become tangent: at the
//! places where equal rods touch, and where a small fillet runs out between two large ones.

#[path = "common/rates.rs"]
mod rates;

use rates::rates_match;
use solidgrad_kernel::*;
use std::f64::consts::PI;

const UP: [f64; 3] = [0.0, 0.0, 1.0];
const X: [f64; 3] = [1.0, 0.0, 0.0];

fn c(x: f64) -> Var {
    Var::from(x)
}

/// Two rods 40 long through the origin, across each other at an angle.
fn rods(r: &Var, angle: &Var) -> Result<[Solid; 2]> {
    let down = [c(0.0), c(0.0), c(-20.0)];
    let rod = |name| Ok(cylinder(name, r.clone(), c(40.0))?.moved(UP, c(0.0), down.clone()));
    let still = [c(0.0), c(0.0), c(0.0)];
    Ok([rod("a")?, rod("b")?.moved(X, angle.clone(), still)])
}

/// The edges of the joined rods that are not at their ends.
fn joint(s: &Solid) -> Vec<usize> {
    let sharp = s.sharp_edges().unwrap().into_iter();
    let middle = |e: &usize| {
        let ends = s.edges[*e].ends;
        ends.is_some_and(|v| s.vertices[v[0]].p.iter().all(|x| x.abs() < 10.0))
    };
    sharp.filter(middle).collect()
}

/// radius of the rods, radius of the fillets, angle
fn joined(p: &[Var]) -> Result<Solid> {
    let [a, b] = rods(&p[0], &p[2])?;
    let s = boolean(&a, &b, Op::Union)?;
    s.blended("fillet", &joint(&s), &Shape::Round(p[1].clone()))
}

/// Nodes and weights of Simpson's rule after a change of variable that makes both ends flat.
fn rule(n: usize) -> impl Iterator<Item = (f64, f64)> {
    (0..=n).map(move |i| {
        let t = i as f64 / n as f64;
        let w = [2.0, 4.0][i % 2] / if i == 0 || i == n { 2.0 } else { 1.0 };
        (
            t * t * t * (10.0 + t * (6.0 * t - 15.0)),
            w / (3.0 * n as f64) * 30.0 * (t * (1.0 - t)).powi(2),
        )
    })
}

/// What fillets fill in between rods that cross at right angles, or with `side` at -1 what
/// they take off the part that both rods share.
///
/// At each height the balls' far sides enclose a region in the corner between the rods.
/// Its depth comes from the ball that reaches furthest.
fn between(big: f64, r: f64, side: f64) -> f64 {
    let path = big + side * r;
    let depth = |h: f64, v: f64| {
        let half = |t: f64| (path * path - t * t).max(0.0).sqrt();
        let drop = |t: f64| (r * r - v * v - (h - t).powi(2)).max(0.0).sqrt();
        let last = (h + side * (r * r - v * v).max(0.0).sqrt()).clamp(0.0, path);
        let (mut near, mut far) = (h.min(path), last);
        for _ in 0..80 {
            let t = 0.5 * (near + far);
            if 2f64.sqrt() * t * drop(t) > side * (t - h) * half(t) {
                near = t;
            } else {
                far = t;
            }
        }
        2f64.sqrt() * half(near) - side * drop(near)
    };
    let mut sum = 0.0;
    for (a, wa) in rule(200) {
        let (h, half) = (big * (a * PI / 2.0).sin(), big * (a * PI / 2.0).cos());
        let wide = half * r / (big * 2f64.sqrt());
        for (b, wb) in rule(200) {
            let v = b * wide;
            let deep = side * (depth(h, v) - 2f64.sqrt() * half) - v;
            sum += wa * PI / 2.0 * half * wb * wide * deep;
        }
    }
    16.0 * sum
}

fn sharp(r: f64) -> f64 {
    80.0 * PI * r * r - 16.0 / 3.0 * r.powi(3)
}

#[test]
fn equal_rods_match_an_independent_integral() {
    for r in [1.0, 4.0] {
        let s = joined(&Var::parameters(&[5.0, r, PI / 2.0])[..]).unwrap();
        let m = s.measure().unwrap();
        let exact = sharp(5.0) + between(5.0, r, 1.0);
        let off = (m.volume.value / exact - 1.0).abs();
        assert!(off < 1e-8, "{} against {exact}", m.volume.value);
        assert_eq!(s.euler(), 2);
    }
}

#[test]
fn rates_match_rebuilds() {
    rates_match(&joined, &[5.0, 1.0, 1.2], 1e-7);
}

#[test]
fn edges_that_stick_out_narrow_too() {
    let part = |p: &[Var]| {
        let [a, b] = rods(&c(5.0), &c(PI / 2.0))?;
        let s = boolean(&a, &b, Op::Intersection)?;
        s.blended("fillet", &s.sharp_edges()?, &Shape::Round(p[0].clone()))
    };
    rates_match(&part, &[1.0], 1e-7);
}

#[test]
fn half_of_the_edges_give_half_of_the_fillet() {
    let [a, b] = rods(&c(5.0), &c(PI / 2.0)).unwrap();
    let s = boolean(&a, &b, Op::Union).unwrap();
    // The edge goes on smoothly past the point where the rods touch.
    let one = s
        .blended("fillet", &joint(&s)[..1], &Shape::Round(c(1.0)))
        .unwrap();
    let v = one.measure().unwrap().volume.value;
    let exact = sharp(5.0) + 0.5 * between(5.0, 1.0, 1.0);
    assert!((v / exact - 1.0).abs() < 1e-8, "{v} against {exact}");
}

/// Rods of slightly different radius have no fillets of this kind.
#[test]
fn there_is_no_rate_where_the_rods_part() {
    let p = Var::parameters(&[5.0, 5.0, 1.0]);
    let long = [c(0.0), c(0.0), c(-20.0)];
    let rod = |name, k: usize| {
        let rod = cylinder(name, p[k].clone(), c(40.0)).unwrap();
        rod.moved(UP, c(0.0), long.clone())
    };
    let b = rod("b", 1).moved(X, c(PI / 2.0), [c(0.0), c(0.0), c(0.0)]);
    let s = boolean(&rod("a", 0), &b, Op::Union).unwrap();
    let fillet = Shape::Round(p[2].clone());
    let s = s.blended("fillet", &joint(&s), &fillet).unwrap();
    let m = s.measure().unwrap();
    for q in [&m.volume, &m.area] {
        let known = [0, 1, 2].map(|k| q.gradient[k].is_some());
        assert_eq!(known, [false, false, true]);
    }
}

/// A cube with two edges at one corner rounded by the first radius and the third by the
/// second. The base can lean and be skewed.
fn corner(skew: f64, p: &[Var]) -> Result<Solid> {
    let k = c(skew);
    let base = [
        [c(0.0), c(0.0)],
        [c(20.0), k.clone()],
        [c(20.0) + k.clone(), c(20.0)],
        [c(0.0), c(20.0)],
    ];
    let up = [c(0.3) * k, c(0.0), c(20.0)];
    let s = extrude("block", &Frame::ground(), &[polygon(&base)], &up)?;
    let large = [[10.0, 0.5 * skew, 0.0], [0.0, 10.0, 0.0]];
    let large = large.map(|q| s.edge_near(&q).unwrap()).to_vec();
    let small = vec![s.edge_near(&[0.15 * skew, 0.0, 10.0])?];
    let sets = [
        (large, Shape::Round(p[0].clone())),
        (small, Shape::Round(p[1].clone())),
    ];
    s.blended_each("fillet", &sets)
}

/// The small fillet follows the edge between the two large ones up to the flat face.
#[test]
fn a_small_fillet_runs_out_between_two_large_ones() {
    let (big, r) = (3.0, 1.0);
    let m = rates_match(&|p| corner(0.0, p), &[big, r], 1e-7);
    // What an arc between a corner's sides leaves out, and where two such bars overlap.
    let corner = |r: f64| r * r * (1.0 - PI / 4.0);
    let shared: f64 = rule(400)
        .map(|(a, w)| {
            let cos = (a * PI / 2.0).cos();
            w * PI / 2.0 * big * cos * (big * (1.0 - cos)).powi(2)
        })
        .sum();
    // The edge between the large ones is an eighth of all edges of two crossing rods.
    let exact = 8000.0 - 40.0 * corner(big) + shared
        - (20.0 - big) * corner(r)
        - between(big, r, -1.0) / 8.0;
    let off = (m.volume.value / exact - 1.0).abs();
    assert!(off < 1e-8, "{} against {exact}", m.volume.value);
}

#[test]
fn a_small_fillet_runs_out_at_a_skewed_corner() {
    rates_match(&|p| corner(3.0, p), &[3.0, 1.0], 1e-7);
}
