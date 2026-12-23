//! Freeform sides of sketches and lofts between curved sections, against integrals of
//! their definition and against rebuilds.

use solidgrad_kernel::*;
use std::f64::consts::{PI, TAU};

fn c(v: f64) -> Var {
    v.into()
}
fn at(x: f64, y: f64) -> Point2 {
    [c(x), c(y)]
}

/// Compare a part's rates with those of parts built a little to each side.
fn rates_match(make: &dyn Fn(&[Var]) -> Result<Solid>, at: &[f64], tol: f64) -> Measure {
    let of = |p: &[f64]| make(&Var::parameters(p)).unwrap().measure().unwrap();
    let m = of(at);
    let list = |m: &Measure| {
        let [x, y, z] = m.centroid.clone();
        [m.volume.clone(), m.area.clone(), x, y, z]
    };
    for k in 0..at.len() {
        let step = 1e-4 * at[k].abs().max(1.0);
        let near = |by: f64| {
            let mut p = at.to_vec();
            p[k] += by * step;
            list(&of(&p)).map(|q| q.value)
        };
        let [a, b, d, e] = [-2.0, -1.0, 1.0, 2.0].map(near);
        for (i, q) in list(&m).iter().enumerate() {
            let slope = (a[i] - 8.0 * b[i] + 8.0 * d[i] - e[i]) / (12.0 * step);
            let own = q.gradient[k].expect("the rate exists");
            let size = q.value.abs().max(slope.abs()).max(1.0);
            assert!(
                (own - slope).abs() < tol * size,
                "output {i} by {k}: {own}, rebuilt {slope}"
            );
        }
    }
    m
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
    // The shoulder of a printed letter. The first two poles of the last curve nearly
    // agree, so it turns back soon before its start, where another curve ends.
    let make = |p: &[Var]| {
        let tip = [p[0].clone(), p[1].clone()];
        let near = [p[0].clone() - c(0.01022), p[1].clone() - c(0.00068)];
        let outline = vec![
            Side::line(at(2.08896, 5.0)),
            Side::line(at(3.66592, 5.0)),
            Side::bezier(at(3.66592, 6.84032), vec![at(3.66592, 7.49568)]),
            Side::bezier(at(3.51232, 7.77216), vec![[c(3.35872), p[1].clone()]]),
            Side::bezier(tip, vec![near]),
            Side::line(at(2.08896, 7.9872)),
        ];
        extrude("shoulder", &Frame::ground(), &[outline], &up(&c(2.0)))
    };
    let s = make(&Var::parameters(&[3.01056, 8.04864])).unwrap();
    // A polygon through the ends, and two thirds of the triangle outside it for each curve.
    let corners = [
        [2.08896, 5.0],
        [3.66592, 5.0],
        [3.66592, 6.84032],
        [3.51232, 7.77216],
        [3.01056, 8.04864],
        [2.08896, 7.9872],
    ];
    let poles = [
        [3.66592, 7.49568],
        [3.35872, 8.04864],
        [3.01056 - 0.01022, 8.04864 - 0.00068],
    ];
    let turn = |a: [f64; 2], b: [f64; 2]| 0.5 * (a[0] * b[1] - a[1] * b[0]);
    let mut area: f64 = (0..6).map(|i| turn(corners[i], corners[(i + 1) % 6])).sum();
    for (i, q) in poles.iter().enumerate() {
        let (a, b) = (corners[i + 2], corners[i + 3]);
        area += 2.0 / 3.0 * (turn(a, *q) + turn(*q, b) + turn(b, a));
    }
    let volume = s.measure().unwrap().volume.value;
    assert!((volume - 2.0 * area).abs() < 1e-9, "{volume} {area}");
    for segments in [8, 24, 64] {
        assert!(s.mesh(segments).unwrap().triangles.len() < 2000);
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
