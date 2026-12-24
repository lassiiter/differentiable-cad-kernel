//! Fillets whose ball leaves the walls beside its edge: it rolls onto the next wall,
//! turns around the edge at the end of a wall, or goes on far past the end of the edge.

#[path = "common/rates.rs"]
mod rates;

use rates::rates_match;
use solidgrad_kernel::*;
use std::f64::consts::PI;

const UP: [f64; 3] = [0.0, 0.0, 1.0];

fn c(x: f64) -> Var {
    Var::from(x)
}

fn close(a: f64, b: f64, tol: f64, what: &str) {
    assert!((a - b).abs() <= tol * b.abs(), "{what}: {a} against {b}");
}

fn volume(s: &Solid) -> f64 {
    s.measure().unwrap().volume.value
}

/// An upright prism between two heights.
fn prism(name: &str, corners: &[[Var; 2]], z: Var, height: Var) -> Result<Solid> {
    let up = [c(0.0), c(0.0), height];
    let s = extrude(name, &Frame::ground(), &[polygon(corners)], &up)?;
    Ok(s.moved(UP, c(0.0), [c(0.0), c(0.0), z]))
}

fn boxed(name: &str, from: [Var; 3], size: [Var; 3]) -> Result<Solid> {
    Ok(block(name, size)?.moved(UP, c(0.0), from))
}

fn post(name: &str, r: Var, h: Var, at: [Var; 3]) -> Result<Solid> {
    Ok(cylinder(name, r, h)?.moved(UP, c(0.0), at))
}

fn rounded(s: Solid, at: [f64; 3], r: Var) -> Result<Solid> {
    let edge = s.edge_near(&at)?;
    s.blended("fillet", &[edge], &Shape::Round(r))
}

/// A wall on a floor that ends `strip` beside it, with the inner corner filled.
/// strip, height of the wall, radius
fn ledge(p: &[Var]) -> Result<Solid> {
    let wall = boxed(
        "wall",
        [c(-6.0), c(0.0), c(0.0)],
        [c(6.0), c(20.0), p[1].clone()],
    )?;
    let floor = boxed(
        "floor",
        [c(-6.0), c(0.0), c(-5.0)],
        [p[0].clone() + c(6.0), c(20.0), c(5.0)],
    )?;
    let s = boolean(&wall, &floor, Op::Union)?;
    rounded(s, [0.0, 10.0, 0.0], p[2].clone())
}

/// What a ball of radius `r` with its centre at (x, y) leaves of the corner (0, 0) up
/// to its contacts at (a, 0) and (0, b).
fn under(r: f64, [x, y]: [f64; 2], a: f64, b: f64) -> f64 {
    // The polygon to the centre and the contacts, less the sector.
    let polygon = 0.5 * (a * y + b * x);
    let [u, v] = [[a - x, -y], [-x, b - y]];
    let turn = (u[0] * v[1] - u[1] * v[0])
        .abs()
        .atan2(u[0] * v[0] + u[1] * v[1]);
    polygon - 0.5 * r * r * turn
}

/// A ball turns around the edge of a strip that is narrower than its radius.
#[test]
fn a_ball_rests_on_the_edge_of_a_narrow_strip() {
    let (d, h, r) = (2.0, 15.0, 5.0);
    let m = rates_match(&ledge, &[d, h, r], 1e-7);
    let whole = 6.0 * 20.0 * h + (d + 6.0) * 20.0 * 5.0;
    let y = (r * r - (r - d) * (r - d)).sqrt();
    let filled = 20.0 * under(r, [r, y], d, y);
    close(m.volume.value, whole + filled, 1e-12, "strip");
}

/// It can rest on two edges at once.
#[test]
fn a_ball_rests_on_two_edges() {
    let (d, h, r) = (2.0_f64, 3.0_f64, 5.0_f64);
    let m = rates_match(&ledge, &[d, h, r], 1e-7);
    let whole = 6.0 * 20.0 * h + (d + 6.0) * 20.0 * 5.0;
    // The centre lies on the bisector of (d, 0) and (0, h), away from the corner.
    let half = 0.5 * d.hypot(h);
    let off = (r * r - half * half).sqrt();
    let centre = [
        0.5 * d + off * h / (2.0 * half),
        0.5 * h + off * d / (2.0 * half),
    ];
    let filled = 20.0 * under(r, centre, d, h);
    close(m.volume.value, whole + filled, 1e-12, "two edges");
}

/// A ball inside a step rolls from the strip beside the edge onto the round that
/// continues it.
#[test]
fn a_ball_rolls_onto_a_smooth_wall() {
    let make = |p: &[Var]| {
        let wall = boxed(
            "wall",
            [c(0.0), c(0.0), c(0.0)],
            [c(10.0), c(20.0), c(20.0)],
        )?;
        let floor = boxed(
            "floor",
            [c(0.0), c(0.0), c(0.0)],
            [p[0].clone(), c(20.0), c(8.0)],
        )?;
        let step = boolean(&wall, &floor, Op::Union)?;
        let step = rounded(step, [10.0, 10.0, 8.0], p[1].clone())?;
        let outer = step.edge_near(&[p[0].v, 10.0, 8.0])?;
        step.blended("outer", &[outer], &Shape::Round(p[2].clone()))
    };
    let (w, big, r) = (17.0, 5.0, 3.0_f64);
    let m = rates_match(&make, &[w, big, r], 1e-7);
    let whole = 20.0 * (200.0 + (w - 10.0) * 8.0 + big * big * (1.0 - PI / 4.0));
    // Both centres, the contact between them, and what lies above the ball.
    let a = [10.0 + big, 8.0 + big];
    let x = w - r;
    let y = a[1] - ((big + r).powi(2) - (x - a[0]).powi(2)).sqrt();
    let steps = 20000;
    let from = a[0] + (x - a[0]) * big / (big + r);
    let top = |q: f64| {
        if q < a[0] {
            a[1] - (big * big - (q - a[0]).powi(2)).sqrt()
        } else {
            8.0
        }
    };
    let ball = |q: f64| y + (r * r - (q - x).powi(2)).max(0.0).sqrt();
    // By angle around the ball, where nothing has an infinite slope.
    let start = ((from - x) / r).asin();
    let h = (PI / 2.0 - start) / steps as f64;
    let mut cut = 0.0;
    for k in 0..steps {
        let q = x + r * (start + (k as f64 + 0.5) * h).sin();
        cut += (top(q) - ball(q)) * r * (start + (k as f64 + 0.5) * h).cos() * h;
    }
    close(m.volume.value, whole - 20.0 * cut, 1e-8, "smooth wall");
}

/// A post beside the edge of a plate. The ball around its foot turns around that edge
/// for a part of its way. x of the edge, radius of the post, radius of the ball, slope
#[test]
fn a_ball_turns_around_an_edge_and_comes_back() {
    let make = |p: &[Var]| {
        let edge = p[0].clone();
        let lean = p[3].clone();
        let corners = [
            [c(-20.0), c(-15.0)],
            [edge.clone() - lean.clone(), c(-15.0)],
            [edge + lean, c(15.0)],
            [c(-20.0), c(15.0)],
        ];
        let plate = prism("plate", &corners, c(-4.0), c(4.0))?;
        let post = post("post", p[1].clone(), c(12.0), [c(0.0), c(0.0), c(0.0)])?;
        let s = boolean(&plate, &post, Op::Union)?;
        rounded(s, [-p[1].v, 0.0, 0.0], p[2].clone())
    };
    let m = rates_match(&make, &[6.5, 5.0, 3.0, 0.7], 1e-6);
    assert!(m.volume.value > 0.0);
}

/// The same with a rounded edge on the plate: the ball rolls over the round.
#[test]
fn a_ball_rolls_over_a_rounded_edge() {
    let make = |p: &[Var]| {
        let plate = boxed(
            "plate",
            [c(-20.0), c(-15.0), c(-6.0)],
            [p[0].clone() + c(20.0), c(30.0), c(6.0)],
        )?;
        let plate = rounded(plate, [p[0].v, 0.0, 0.0], p[3].clone())?;
        let post = post("post", p[1].clone(), c(12.0), [c(0.0), c(0.0), c(-2.0)])?;
        let s = boolean(&plate, &post, Op::Union)?;
        let foot = s.edge_near(&[-p[1].v, 0.0, 0.0])?;
        s.blended("foot", &[foot], &Shape::Round(p[2].clone()))
    };
    let m = rates_match(&make, &[8.0, 5.0, 2.5, 1.5], 1e-6);
    assert!(m.volume.value > 0.0);
}

/// A floor that gets narrower along the wall. The ball leaves it halfway.
#[test]
fn a_ball_leaves_a_floor_that_narrows() {
    let make = |p: &[Var]| {
        let corners = [
            [c(-6.0), c(0.0)],
            [p[0].clone(), c(0.0)],
            [p[1].clone(), c(20.0)],
            [c(-6.0), c(20.0)],
        ];
        let floor = prism("floor", &corners, c(-5.0), c(5.0))?;
        let wall = boxed(
            "wall",
            [c(-6.0), c(0.0), c(0.0)],
            [c(6.0), c(20.0), c(15.0)],
        )?;
        let s = boolean(&wall, &floor, Op::Union)?;
        rounded(s, [0.0, 10.0, 0.0], p[2].clone())
    };
    let m = rates_match(&make, &[8.0, 2.0, 5.0], 1e-6);
    assert!(m.volume.value > 0.0);
}

/// The ball does not fit into a plate, or it would have to rest on a corner.
#[test]
fn balls_without_a_place_are_refused() {
    let plate = boxed("plate", [0.0, 0.0, 0.0].map(c), [30.0, 20.0, 4.0].map(c)).unwrap();
    assert!(rounded(plate.clone(), [0.0, 10.0, 4.0], c(5.0)).is_err());
    // A post at the corner of the plate.
    let post = post("post", c(3.0), c(10.0), [4.0, 4.0, 4.0].map(c)).unwrap();
    let s = boolean(&plate, &post, Op::Union).unwrap();
    assert!(volume(&rounded(s.clone(), [7.0, 4.0, 4.0], c(0.9)).unwrap()) > volume(&s));
    assert!(rounded(s, [7.0, 4.0, 4.0], c(5.0)).is_err());
}

/// A block whose front wall bulges out along one freeform curve, with its lower rim rounded.
/// The wall leaves both ends squarely, and nowhere bends more sharply than a radius of 9.6.
/// bulge, radius
fn bulging(p: &[Var]) -> Result<Solid> {
    let line = |a: [f64; 2], b: [f64; 2]| {
        let middle = [0, 1].map(|i| c(0.5 * (a[i] + b[i])));
        Side::bezier(a.map(c), vec![middle])
    };
    let front = vec![
        [c(13.0), c(0.0)],
        [c(20.0), c(0.0) - p[0].clone()],
        [c(27.0), c(0.0)],
    ];
    let outline = vec![
        Side::bezier([c(0.0), c(0.0)], front),
        line([40.0, 0.0], [40.0, 40.0]),
        line([40.0, 40.0], [0.0, 40.0]),
        line([0.0, 40.0], [0.0, 0.0]),
    ];
    let up = [c(0.0), c(0.0), c(40.0)];
    let s = extrude("block", &Frame::ground(), &[outline], &up)?;
    // The middle of the curve is at 6/16 of the way to its middle control point.
    rounded(s, [20.0, -0.375 * p[0].v, 0.0], p[1].clone())
}

/// The ball has three quarters of the least radius of the wall. What the fillet takes off
/// has the same section all along. The wall turns as much one way as the other, so its
/// volume is that section times the length of the wall.
#[test]
fn a_ball_rolls_inside_a_wall_that_bends_nearly_as_sharply() {
    let (bulge, r) = (20.0, 7.2);
    let m = rates_match(&bulging, &[bulge, r], 1e-6);
    let steps = 20_000;
    let (mut length, mut area) = (0.0, 0.0);
    for k in 0..steps {
        let t = (k as f64 + 0.5) / steps as f64;
        let s = 1.0 - t;
        let depth = 6.0 * s * s * t * t * bulge;
        let fall = 12.0 * s * t * (s - t) * bulge;
        let ahead = 4.0
            * (13.0 * s.powi(3) + 3.0 * 7.0 * s * s * t + 3.0 * 7.0 * s * t * t + 13.0 * t.powi(3));
        length += ahead.hypot(fall) / steps as f64;
        area += depth * ahead / steps as f64;
    }
    let exact = 40.0 * (1600.0 + area) - (1.0 - PI / 4.0) * r * r * length;
    close(m.volume.value, exact, 1e-8, "volume");
}

/// A plate with a straight wall that a round one goes on from. The corner between
/// them points into the plate by a small angle.
/// rise of the straight wall, size of the blend
fn nearly_smooth(p: &[Var], shape: &dyn Fn(Var) -> Shape) -> Result<Solid> {
    let r = 20.0;
    let top = c(r) + p[0].clone();
    let ring = vec![
        Side::line([c(-15.0), c(-10.0)]),
        Side::line([c(r), c(-10.0)]),
        Side::arc([c(r), c(0.0)], [c(0.0), c(0.0)], true),
        Side::line([c(0.0), c(r)]),
        Side::line([c(-15.0), top]),
    ];
    let up = [c(0.0), c(0.0), c(8.0)];
    let s = extrude("plate", &Frame::ground(), &[ring], &up)?;
    let edge = s.edge_near(&[-7.5, r + 0.5 * p[0].v, 8.0])?;
    s.blended("blend", &[edge], &shape(p[1].clone()))
}

/// What the chamfer takes off, from the length of each slice at one depth behind the
/// straight wall.
fn slices(rise: f64, h: f64) -> f64 {
    let (r, n, lean) = (20.0f64, 200_000, (rise / 15.0).atan());
    let foot = r * lean.cos();
    let round = |d: f64| (r * r - (foot - d).powi(2)).max(0.0).sqrt();
    let part = |from: f64, to: f64, length: &dyn Fn(f64) -> f64| -> f64 {
        let step = (to - from) / n as f64;
        let at = |k: usize| from + (k as f64 + 0.5) * step;
        (0..n).map(|k| (h - at(k)) * length(at(k)) * step).sum()
    };
    let behind = |d: f64| round(d) + (15.0 + (foot - d) * lean.sin()) / lean.cos();
    part(0.0, h, &behind) + part(foot - r, 0.0, &|d| 2.0 * round(d))
}

/// A chamfer goes on along a round wall that is almost straight ahead at the end of its
/// edge, and does not stop where that wall would cross it if it went back. A wall that
/// turns away more ends it.
#[test]
fn a_chamfer_leaves_through_a_wall_at_a_small_angle() {
    let whole = |rise: f64| 8.0 * (35.0 * 10.0 + 100.0 * PI + 15.0 * 20.0 + 7.5 * rise);
    let made = |rise, h| nearly_smooth(&[c(rise), c(h)], &Shape::Flat).unwrap();
    for (rise, h) in [(0.15, 0.4), (0.3, 0.8), (0.8, 1.5), (0.15, 1.6), (1.5, 1.0)] {
        let off = whole(rise) - volume(&made(rise, h));
        close(off, slices(rise, h), 1e-9, "taken off");
    }
    rates_match(&|p| nearly_smooth(p, &Shape::Flat), &[0.8, 1.5], 1e-7);
    // The same as Open CASCADE.
    close(
        whole(2.5) - volume(&made(2.5, 1.0)),
        6.824729,
        1e-6,
        "taken off",
    );
    // A ball would have to roll over the shallow corner.
    assert!(nearly_smooth(&[c(0.3), c(0.8)], &Shape::Round).is_err());
}
