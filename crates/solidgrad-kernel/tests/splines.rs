//! Freeform sides of sketches, against integrals of
//! their definition and against rebuilds.

#[path = "common/rates.rs"]
mod rates;

use rates::rates_match;
use solidgrad_kernel::*;
use std::f64::consts::{PI, TAU};

fn c(v: f64) -> Var {
    v.into()
}
fn at(x: f64, y: f64) -> Point2 {
    [c(x), c(y)]
}

fn up(h: &Var) -> [Var; 3] {
    [c(0.0), c(0.0), h.clone()]
}

fn arch(p: &[Var]) -> Vec<Side> {
    vec![
        Side::line(at(0.0, 0.0)),
        Side::bezier([p[0].clone(), c(0.0)], vec![[p[1].clone(), p[2].clone()]]),
    ]
}

#[test]
fn a_bezier_side_encloses_its_exact_area() {
    let make = |p: &[Var]| extrude("arch", &Frame::ground(), &[arch(p)], &up(&p[3]));
    let m = rates_match(&make, &[4.0, 1.5, 3.0, 5.0], 1e-8);
    // Two thirds of the triangle around a parabola.
    assert!((m.volume.value - 5.0 * 4.0).abs() < 1e-10);
    let rates: Vec<f64> = m.volume.gradient.iter().map(|g| g.unwrap()).collect();
    for (own, exact) in rates.iter().zip([5.0, 0.0, 20.0 / 3.0, 4.0]) {
        assert!((own - exact).abs() < 1e-9, "{rates:?}");
    }
}

#[test]
fn a_curve_that_starts_slowly_can_be_meshed() {
    // A printed `j`. The first two poles of its first curve nearly agree, so the curve
    // turns back soon before its start, where the last one ends.
    let side = |x: f64, y: f64, pole: &[[f64; 2]]| match pole {
        [] => Side::line(at(x, y)),
        _ => Side::bezier(at(x, y), pole.iter().map(|q| at(q[0], q[1])).collect()),
    };
    let outline = vec![
        side(1.47, 3.93, &[[1.465011074210717, 3.929667404947381]]),
        side(1.02, 3.9, &[]),
        side(1.02, 4.06, &[[1.82, 4.31]]),
        side(2.58, 4.6, &[]),
        side(2.63, 4.57, &[]),
        side(2.63, 0.0, &[[2.63, -1.06]]),
        side(2.2, -1.62, &[[1.77, -2.18]]),
        side(0.94, -2.18, &[[0.53, -2.18]]),
        side(0.265, -2.025, &[[0.0, -1.87]]),
        side(0.0, -1.63, &[[0.0, -1.47]]),
        side(0.12, -1.355, &[[0.24, -1.24]]),
        side(0.41, -1.24, &[[0.62, -1.24]]),
        side(0.87, -1.54, &[[1.12, -1.84]]),
        side(1.31, -1.84, &[[1.61, -1.84]]),
        side(1.7, -1.53, &[[1.79, -1.22]]),
        side(1.79, -0.45, &[]),
        side(1.79, 3.34, &[[1.79, 3.66]]),
        side(1.715, 3.795, &[[1.64, 3.93]]),
    ];
    let s = extrude("j", &Frame::ground(), &[outline], &up(&c(2.0))).unwrap();
    for segments in [8, 24, 64] {
        s.mesh(segments).unwrap();
    }
}

/// Points on an ellipse that `p` stretches unevenly.
fn egg(p: &[Var], n: usize) -> Vec<Point2> {
    let point = |i: usize| {
        let (s, k) = (TAU * i as f64 / n as f64 + 0.3 * (i as f64).sin()).sin_cos();
        [
            p[0].clone() * c(k),
            p[1].clone() * c(s) + p[2].clone() * c(k * k),
        ]
    };
    (0..n).map(point).collect()
}

#[test]
fn a_closed_curve_through_points_makes_one_wall() {
    let make = |p: &[Var]| {
        let outline = Side::around(&egg(p, 7))?;
        extrude("egg", &Frame::ground(), &[vec![outline]], &up(&p[3]))
    };
    let at = [6.0, 4.0, 1.0, 5.0];
    let s = make(&Var::parameters(&at)).unwrap();
    assert_eq!((s.faces.len(), s.edges.len(), s.vertices.len()), (3, 2, 0));
    rates_match(&make, &at, 1e-7);
    s.mesh(32).unwrap();
}

#[test]
fn a_curve_can_leave_a_line_smoothly() {
    // A slot whose ends are splines, tangent to its straight sides.
    let make = |p: &[Var]| {
        let (l, r) = (&p[0], &p[1]);
        let ahead = |x: f64| Some(at(x, 0.0));
        let turn = |s: f64| {
            let end = |y: f64| [l.clone() * c(s), r.clone() * c(y)];
            let tip = [l.clone() * c(s) + p[2].clone() * c(s), c(0.0)];
            Side::through(&[end(-s), tip, end(s)], [ahead(s), ahead(-s)])
        };
        let line = |s: f64| Side::line([l.clone() * c(s), r.clone() * c(s)]);
        let outline = vec![turn(1.0)?, line(1.0), turn(-1.0)?, line(-1.0)];
        extrude("slot", &Frame::ground(), &[outline], &up(&c(3.0)))
    };
    let s = make(&Var::parameters(&[5.0, 2.0, 2.0])).unwrap();
    assert_eq!((s.faces.len(), s.edges.len()), (6, 12));
    rates_match(&make, &[5.0, 2.0, 2.0], 1e-7);
}

fn vase(p: &[Var], angle: Var) -> Result<Solid> {
    let axis = |k: usize| std::array::from_fn(|i| c((i == k) as u8 as f64));
    let frame = Frame {
        origin: axis(3),
        x: axis(0),
        y: axis(2),
    };
    let wall = [
        [p[0].clone(), c(0.0)],
        [p[1].clone(), c(4.0)],
        [p[2].clone(), c(10.0)],
    ];
    let mut sides = vec![
        Side::line(at(0.0, 0.0)),
        Side::through(&wall, [None, None])?,
    ];
    sides.push(Side::line(wall[2].clone()));
    sides.push(Side::line(at(0.0, 10.0)));
    revolve("vase", &frame, &sides, &axis(3), &axis(2), &angle)
}

#[test]
fn a_turned_spline_matches_its_integral() {
    let at = [3.0, 5.0, 2.0];
    let whole = rates_match(&|p| vase(p, c(TAU)), &at, 1e-7);
    // The cubic through three points with straight ends, by arithmetic.
    let (h0, h1) = (2.0f64.hypot(4.0), 3.0f64.hypot(6.0));
    let bend = |a: f64, b: f64, d: f64| 3.0 * ((d - b) / h1 - (b - a) / h0) / (h0 + h1);
    let (mr, mz) = (bend(3.0, 5.0, 2.0), bend(0.0, 4.0, 10.0));
    let n = 2000;
    let mut volume = 0.0;
    for (h, r, z, m) in [
        (h0, [3.0, 5.0], [0.0, 4.0], [0.0, 1.0]),
        (h1, [5.0, 2.0], [4.0, 10.0], [1.0, 0.0]),
    ] {
        let value = |t: f64, y: [f64; 2], k: f64| {
            let bump = |s: f64| (s * s * s - s) * h * h / 6.0;
            (1.0 - t) * y[0] + t * y[1] + k * (m[0] * bump(1.0 - t) + m[1] * bump(t))
        };
        let slope = |t: f64, y: [f64; 2], k: f64| {
            let rise = |s: f64| (3.0 * s * s - 1.0) * h * h / 6.0;
            y[1] - y[0] + k * (m[1] * rise(t) - m[0] * rise(1.0 - t))
        };
        for i in 0..=2 * n {
            let t = i as f64 / (2 * n) as f64;
            let w = if i == 0 || i == 2 * n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            volume += w / (6 * n) as f64 * PI * value(t, r, mr).powi(2) * slope(t, z, mz);
        }
    }
    assert!(
        (whole.volume.value / volume - 1.0).abs() < 1e-10,
        "{} {volume}",
        whole.volume.value
    );
    let part = rates_match(&|p| vase(p, c(1.2)), &at, 1e-7);
    assert!((part.volume.value / volume - 1.2 / TAU).abs() < 1e-10);
}

#[test]
fn a_loop_of_one_spline_can_be_turned() {
    let make = |p: &[Var]| {
        let ring: Vec<Point2> = egg(p, 7)
            .into_iter()
            .map(|[x, y]| [x + c(15.0), y])
            .collect();
        let axis = |k: usize| std::array::from_fn(|i| c((i == k) as u8 as f64));
        let sides = [Side::around(&ring)?];
        revolve(
            "ring",
            &Frame::ground(),
            &sides,
            &axis(3),
            &axis(1),
            &c(2.0),
        )
    };
    rates_match(&make, &[4.0, 3.0, 1.0], 1e-7);
}

#[test]
fn curved_parts_can_be_cut_joined_and_rounded() {
    let make = |p: &[Var]| {
        let hole = Side::around(&egg(&[c(1.5), c(1.0), c(0.1)], 5))?;
        let body = Side::around(&egg(&[c(6.0), c(4.0), c(1.0)], 7))?;
        let body = extrude(
            "body",
            &Frame::ground(),
            &[vec![body], vec![hole]],
            &up(&c(4.0)),
        )?;
        let turn = |s: Solid, z: f64| s.moved([1.0, 0.0, 0.0], c(PI / 2.0), [c(3.5), c(9.0), c(z)]);
        boolean(
            &body,
            &turn(cylinder("drill", p[0].clone(), c(20.0))?, 2.0),
            Op::Difference,
        )
    };
    rates_match(&make, &[0.7], 1e-6);
    let round = |p: &[Var]| {
        let body = Side::around(&egg(&[c(6.0), c(4.0), c(1.0)], 7))?;
        let body = extrude("body", &Frame::ground(), &[vec![body]], &up(&c(4.0)))?;
        let rim: Vec<usize> = body.sharp_edges()?.into_iter().take(1).collect();
        body.blended("rim", &rim, &Shape::Round(p[0].clone()))
    };
    let volume = |r: f64| {
        let m = round(&Var::parameters(&[r])).unwrap().measure().unwrap();
        (m.volume.value, m.volume.gradient[0].unwrap())
    };
    let [a, b, d] = [0.499, 0.5, 0.501].map(volume);
    let slope = (d.0 - a.0) / 0.002;
    assert!((b.1 / slope - 1.0).abs() < 1e-4, "{} {slope}", b.1);
}

#[test]
fn outlines_that_cross_are_refused() {
    let flat = |rings: &[Vec<Side>]| extrude("bad", &Frame::ground(), rings, &up(&c(1.0)));
    let error = |rings: &[Vec<Side>]| flat(rings).unwrap_err().to_string();
    // A side with a loop in it.
    let knot = Side::bezier(at(0.0, 0.0), vec![at(9.0, 5.0), at(-5.0, 5.0)]);
    let ring = vec![knot, Side::line(at(4.0, 0.0)), Side::line(at(2.0, -3.0))];
    assert!(error(&[ring]).contains("cross or touch"));
    // A side that dips below the line under it, by less and less.
    let dips = |by: f64| {
        let dip = Side::bezier(at(4.0, 1.0), vec![at(2.0, -1.0 - by)]);
        let top = Side::line(at(0.0, 1.0));
        vec![Side::line(at(0.0, 0.0)), Side::line(at(4.0, 0.0)), dip, top]
    };
    for by in [0.8, 1e-3, 0.0] {
        assert!(
            error(&[dips(by)]).contains("cross or touch"),
            "{by}: {}",
            error(&[dips(by)])
        );
    }
    flat(&[dips(-1e-3)]).unwrap();
    // A hole that reaches over a curved rim.
    let hole = |x: f64| polygon(&[at(x, 0.5), at(x + 1.0, 0.5), at(x + 0.5, 1.0)]);
    let body = arch(&[c(4.0), c(2.0), c(4.0)]);
    flat(&[body.clone(), hole(1.5)]).unwrap();
    assert!(error(&[body.clone(), hole(3.2)]).contains("cross or touch"));
    assert!(error(&[body, hole(6.0)]).contains("not inside"));
    // A side that stops and turns back.
    let cusp = Side::bezier(at(0.0, 0.0), vec![at(2.0, 2.0), at(0.0, 2.0)]);
    let ring = vec![cusp, Side::line(at(2.0, 0.0)), Side::line(at(1.0, -1.0))];
    assert!(error(&[ring]).contains("cusp"));
}

#[test]
fn profiles_with_curved_sides_are_put_back_together() {
    // A plate over an arch, drawn a little off, and a corner that is near the chord of
    // the arch but not on it.
    let off = 2e-6;
    let hill = |x: f64, y: f64| Side::bezier(at(x, y), vec![at(2.0, 6.0)]);
    let low = vec![Side::line(at(0.0, 0.0)), hill(4.0, off)];
    let high = polygon(&[at(4.0 + off, 0.0), at(8.0, 0.0), at(8.0, 9.0), at(4.0, 9.0)]);
    let egg = vec![Side::around(&egg(&[c(1.0), c(0.7), c(0.0)], 7)).unwrap()];
    let bump = polygon(&[at(2.0, off), at(3.0, 0.5), at(1.0, 0.5)]);
    let drawn = [vec![low], vec![high], vec![egg], vec![bump]];
    let made = align(&drawn, 1e-6);
    let start = |p: usize, i: usize| [0, 1].map(|k| made[p][0][i].start[k].v);
    assert_eq!(start(0, 1), start(1, 0));
    assert_eq!(made[2][0][0].start[0].v, drawn[2][0][0].start[0].v);
    // The straight side takes the corner on it. The curved one has the same ends.
    let (a, b, p) = (start(0, 0), start(0, 1), start(3, 0));
    let aside = (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0]);
    assert!(aside.abs() < 1e-9, "{aside}");
    assert_eq!(
        made.iter().map(|p| p[0].len()).collect::<Vec<_>>(),
        [2, 4, 1, 3]
    );
}

#[test]
fn a_part_of_a_turned_ellipse_encloses_its_exact_area() {
    // A piece of cake. Its area is half the product of the radii with the angle that
    // belongs to it on the circle from which the ellipse is stretched.
    let (from, to) = (0.4, 2.9_f64);
    let make = |p: &[Var]| {
        let on = |s: f64| {
            let (x, y) = (p[0].clone() * c(s.cos()), p[1].clone() * c(s.sin()));
            let (sin, cos) = p[2].clone().sin_cos();
            [
                x.clone() * cos.clone() - y.clone() * sin.clone(),
                x * sin + y * cos,
            ]
        };
        let ellipse = Ellipse {
            center: at(0.0, 0.0),
            radii: [p[0].clone(), p[1].clone()],
            turn: p[2].clone(),
        };
        let (a, b) = (on(from), on(to));
        let sides = vec![
            Side::line(at(0.0, 0.0)),
            ellipse.between(&a, &b, true)?,
            Side::line(b),
        ];
        extrude("cake", &Frame::ground(), &[sides], &up(&p[3]))
    };
    let m = rates_match(&make, &[5.0, 2.0, 0.6, 3.0], 1e-8);
    let area = 0.5 * 5.0 * 2.0 * (to - from);
    assert!((m.volume.value / (3.0 * area) - 1.0).abs() < 1e-9);
    let rates: Vec<f64> = m.volume.gradient.iter().map(|g| g.unwrap()).collect();
    for (own, exact) in rates
        .iter()
        .zip([3.0 * area / 5.0, 3.0 * area / 2.0, 0.0, area])
    {
        assert!((own - exact).abs() < 1e-8, "{rates:?}");
    }
}

/// Two prisms on the same outline, one shorter, that can slide apart.
fn stacked(outline: &[Side], p: &[Var], op: Op) -> Result<Solid> {
    let long = extrude("long", &Frame::ground(), &[outline.to_vec()], &up(&c(5.0)))?;
    let short = extrude("short", &Frame::ground(), &[outline.to_vec()], &up(&c(2.0)))?;
    let by = [p[0].clone(), p[1].clone(), c(0.0)];
    boolean(&long, &short.moved([0.0, 0.0, 1.0], c(0.0), by), op)
}

#[test]
fn curved_walls_that_coincide_have_a_rate_to_each_side() {
    let outline = arch(&[c(4.0), c(1.5), c(3.0)]);
    // The rim gains the pieces of both outlines beside the two ends.
    let rim = 1.25_f64.sqrt() + 0.5 + (1.0 + 1.0 / 1.44).sqrt() + 1.0 / 1.2;
    for (op, volume, sign) in [(Op::Union, 20.0, 1.0), (Op::Intersection, 8.0, -1.0)] {
        let part = stacked(&outline, &Var::parameters(&[0.0, 0.0]), op).unwrap();
        assert!((part.measure().unwrap().volume.value - volume).abs() < 1e-9);
        part.mesh(24).unwrap();
        for way in [[1.0, 0.0], [-1.0, 0.0], [0.0, 1.0], [0.0, -1.0]] {
            let got = part.slope(&way).unwrap();
            let want = if way[0] == 0.0 {
                [8.0, 8.0 + 2.0 * rim]
            } else {
                [3.0, 7.0]
            };
            for (got, want) in got.into_iter().zip(want) {
                let got = got.unwrap_or_else(|| panic!("{op:?} {way:?}: not {want}"));
                assert!((sign * got - want).abs() < 1e-8, "{op:?} {way:?}: {got}");
            }
        }
    }
}

#[test]
fn curved_walls_can_almost_coincide() {
    let outline = vec![Side::around(&egg(&[c(3.0), c(2.0), c(0.3)], 7)).unwrap()];
    let volume = |p: &[Var]| {
        let part = stacked(&outline, p, Op::Union).unwrap();
        (part.measure().unwrap().volume.value, part)
    };
    let (whole, part) = volume(&Var::parameters(&[0.0, 0.0]));
    for way in [[1.0, 0.0], [0.0, 1.0], [-0.6, 0.8]] {
        let slope = part.slope(&way).unwrap()[0].unwrap();
        for far in [1e-2, 1e-3, 1e-4] {
            let got = volume(&way.map(|w| c(w * far))).0;
            let off = (got - whole) / far - slope;
            assert!(off.abs() < 2.0 * far, "{way:?} by {far}: off by {off}");
        }
    }
}

/// Something drawn at a height.
fn raised(loops: &[Vec<Side>], from: f64, height: f64) -> Result<Solid> {
    let mut frame = Frame::ground();
    frame.origin[2] = c(from);
    extrude("part", &frame, loops, &up(&c(height)))
}

/// An ellipse of area `36 PI`.
fn oval() -> Vec<Side> {
    let radii = [c(9.0), c(4.0)];
    let (center, turn) = (at(0.0, 0.0), c(0.3));
    vec![Ellipse {
        center,
        radii,
        turn,
    }
    .whole()
    .unwrap()]
}

fn rectangle(from: [f64; 2], to: [f64; 2]) -> Vec<Side> {
    let corners = [from, [to[0], from[1]], to, [from[0], to[1]]];
    polygon(&corners.map(|[x, y]| at(x, y)))
}

fn circle(x: f64, y: f64, r: f64) -> Vec<Side> {
    vec![Side::arc(at(x + r, y), at(x, y), true)]
}

fn holds(s: Result<Solid>, want: f64) {
    let got = s.unwrap().measure().unwrap().volume.value;
    assert!((got - want).abs() < 1e-9 * want, "{got}, not {want}");
}

#[test]
fn a_curved_wall_can_go_on_at_another_height() {
    let area = 36.0 * PI;
    for (low, high) in [(2.0, 3.0), (0.3, 7.0)] {
        let first = raised(&[oval()], 0.0, low).unwrap();
        let second = raised(&[oval(), circle(1.0, 0.0, 2.0)], low, high).unwrap();
        let want = area * (low + high) - 4.0 * PI * high;
        holds(boolean(&first, &second, Op::Union), want);
        // One reaches into the other.
        let second = raised(&[oval()], 0.5 * low, high).unwrap();
        let want = area * (0.5 * low + high);
        holds(boolean(&first, &second, Op::Union), want);
        // The same as a hole.
        let first = [rectangle([-12.0, -12.0], [12.0, 12.0]), oval()];
        let second = [rectangle([-10.0, -11.0], [11.0, 13.0]), oval()];
        let (first, second) = (raised(&first, 0.0, low), raised(&second, low, high));
        let want = (576.0 - area) * low + (504.0 - area) * high;
        holds(boolean(&first.unwrap(), &second.unwrap(), Op::Union), want);
    }
}

#[test]
fn a_low_curved_wall_can_be_cut() {
    // The planes go on far past the ends of the wall. A search that followed them there
    // would take minutes.
    for height in [0.2, 40.0] {
        let whole = raised(&[oval()], 0.0, height).unwrap();
        let half = rectangle([0.0, -20.0], [20.0, 20.0]);
        for (from, high) in [(-1.0, height + 2.0), (0.4 * height, height), (0.0, height)] {
            let tool = raised(std::slice::from_ref(&half), from, high).unwrap();
            let deep = height - from.max(0.0);
            let want = 36.0 * PI * (height - 0.5 * deep);
            holds(boolean(&whole, &tool, Op::Difference), want);
        }
    }
}

#[test]
fn a_hole_can_touch_a_curved_outline_within_the_fit() {
    // The arch comes down to -4, and so does the circle but for a little.
    let make = |past: f64| {
        let outline = vec![
            Side::bezier(at(0.0, 0.0), vec![at(5.0, -8.0)]),
            Side::line(at(10.0, 0.0)),
            Side::line(at(10.0, 9.0)),
            Side::line(at(0.0, 9.0)),
        ];
        raised(&[outline, circle(5.0, -2.0 - past, 2.0)], 0.0, 3.0)
    };
    let want = 3.0 * (90.0 + 80.0 / 3.0 - 4.0 * PI);
    for past in [1e-7, 1e-6] {
        assert!(make(past).is_err());
        holds(with_fit(5e-6, || make(past)), want);
    }
    assert!(with_fit(5e-6, || make(1e-2)).is_err());
}

#[test]
fn a_curve_can_leave_a_line_at_a_tiny_angle() {
    // The cubic starts along the last side but for this slope, and then rises.
    for slope in [1e-6, 1e-4, 1e-2] {
        let outline = vec![
            Side::bezier(at(0.0, 0.0), vec![at(5.0, 5.0 * slope), at(8.0, 6.0)]),
            Side::line(at(10.0, 8.0)),
            Side::line(at(12.0, 8.0)),
            Side::line(at(12.0, 0.0)),
        ];
        holds(raised(&[outline], 0.0, 3.0), 132.9 + 40.5 * slope);
    }
}

#[test]
fn a_curve_can_stand_still_at_its_ends() {
    // Its first two poles agree, and so do its last two.
    let make = |p: &[Var]| {
        let high = |x: &Var| [x.clone(), p[1].clone()];
        let outline = vec![
            Side::line(at(0.0, 0.0)),
            Side::line([p[0].clone(), c(0.0)]),
            Side::bezier(high(&p[0]), vec![high(&p[0]), at(4.0, 12.0), high(&c(0.0))]),
            Side::line(high(&c(0.0))),
        ];
        let part = extrude("cap", &Frame::ground(), &[outline], &up(&p[2]))?;
        let tool = raised(&[rectangle([4.0, 3.0], [20.0, 20.0])], 1.0, 9.0)?;
        boolean(&part, &tool, Op::Difference)
    };
    rates_match(&make, &[10.0, 6.0, 3.0], 1e-7);
}
