//! Lofts between curved sections, against integrals of their definition and rebuilds.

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

type Section = (Frame, Vec<Side>);

/// A level plane at a height.
fn level(z: &Var) -> Frame {
    let mut f = Frame::ground();
    f.origin = [c(0.0), c(0.0), z.clone()];
    f
}

fn disc(r: &Var, x: &Var, z: &Var) -> Section {
    let start = [x.clone() + r.clone(), c(0.0)];
    (level(z), vec![Side::arc(start, [x.clone(), c(0.0)], true)])
}

fn square(a: &Var, z: &Var) -> Section {
    let (p, m) = (a.clone(), -a.clone());
    let corners = [[&m, &m], [&p, &m], [&p, &p], [&m, &p]];
    let sides = corners.map(|q| Side::line(q.map(Var::clone)));
    (level(z), sides.to_vec())
}

/// A rounded rectangle with half sides `a` and `b` and corner radius `r`.
fn pad(a: &Var, b: &Var, r: &Var, z: &Var) -> Section {
    let mut sides = vec![];
    for [x, y, first] in [
        [1.0, -1.0, 0.0],
        [1.0, 1.0, 1.0],
        [-1.0, 1.0, 0.0],
        [-1.0, -1.0, 1.0],
    ] {
        let (x, y) = (c(x), c(y));
        let inner = [
            x.clone() * (a.clone() - r.clone()),
            y.clone() * (b.clone() - r.clone()),
        ];
        let wide = [inner[0].clone() + x * r.clone(), inner[1].clone()];
        let tall = [inner[0].clone(), inner[1].clone() + y * r.clone()];
        let ends = if first == 0.0 {
            [tall, wide]
        } else {
            [wide, tall]
        };
        let [from, to] = ends;
        sides.push(Side::arc(from, inner, true));
        sides.push(Side::line(to));
    }
    (level(z), sides)
}

/// An egg through seven points.
fn egg(a: &Var, b: &Var, z: &Var) -> Section {
    let point = |i: usize| -> Point2 {
        let (s, k) = (TAU * i as f64 / 7.0).sin_cos();
        [a.clone() * c(k + 0.1 * k * k), b.clone() * c(s)]
    };
    let points: Vec<Point2> = (0..7).map(point).collect();
    (level(z), vec![Side::around(&points).unwrap()])
}

#[test]
fn a_loft_between_circles_is_a_cone() {
    let make = |p: &[Var]| {
        let zero = c(0.0);
        loft(
            "cone",
            &[disc(&p[0], &zero, &zero), disc(&p[1], &p[3], &p[2])],
            false,
        )
    };
    let (r, s, h) = (5.0, 2.0, 9.0);
    let m = rates_match(&make, &[r, s, h, 1.5], 1e-7);
    let exact = PI * h / 3.0 * (r * r + r * s + s * s);
    assert!((m.volume.value / exact - 1.0).abs() < 1e-10);
    assert!((m.volume.gradient[3].unwrap()).abs() < 1e-8);
}

#[test]
fn a_square_runs_into_a_circle() {
    let make = |p: &[Var]| {
        let zero = c(0.0);
        loft(
            "duct",
            &[square(&p[0], &zero), disc(&p[1], &zero, &p[2])],
            false,
        )
    };
    let (a, r, h) = (5.0, 3.0, 8.0);
    let m = rates_match(&make, &[a, r, h], 1e-7);
    // Mixed area of a side and the quarter circle above it.
    let n = 2000;
    let mut mixed = 0.0;
    for i in 0..n {
        let t = (i as f64 + 0.5) / n as f64;
        let turn = PI / 2.0 * (t - 0.5);
        let (y, dy) = (a * (2.0 * t - 1.0), 2.0 * a);
        let (s, k) = turn.sin_cos();
        let w = r * PI / 2.0;
        mixed += (a * k * w - y * -s * w + r * k * dy) / n as f64;
    }
    let mixed = 4.0 * 0.25 * mixed;
    let exact = h / 3.0 * (4.0 * a * a + PI * r * r + mixed);
    assert!(
        (m.volume.value / exact - 1.0).abs() < 1e-6,
        "{} {exact}",
        m.volume.value
    );
    // Either way around, and either section first.
    let zero = c(0.0);
    let v = |s: &[Section]| {
        loft("duct", s, false)
            .unwrap()
            .measure()
            .unwrap()
            .volume
            .value
    };
    let other = v(&[disc(&c(r), &zero, &zero), square(&c(a), &c(h))]);
    assert!((other / m.volume.value - 1.0).abs() < 1e-10);
    let mut back = disc(&c(r), &zero, &c(h));
    back.1 = vec![Side::arc(at(0.0, r), at(0.0, 0.0), false)];
    let other = v(&[square(&c(a), &zero), back]);
    assert!((other / m.volume.value - 1.0).abs() < 1e-10);
}

#[test]
fn rounded_and_freeform_sections_run_into_each_other() {
    let make = |p: &[Var]| {
        let zero = c(0.0);
        loft(
            "pad",
            &[
                pad(&p[0], &c(4.0), &p[1], &zero),
                pad(&c(4.0), &p[2], &c(1.5), &c(6.0)),
            ],
            false,
        )
    };
    rates_match(&make, &[6.0, 1.0, 3.0], 1e-7);
    let make = |p: &[Var]| {
        let zero = c(0.0);
        loft(
            "egg",
            &[egg(&p[0], &c(4.0), &zero), square(&p[1], &p[2])],
            false,
        )
    };
    rates_match(&make, &[5.0, 3.0, 6.0], 1e-7);
    let make = |p: &[Var]| {
        let zero = c(0.0);
        loft(
            "egg",
            &[egg(&p[0], &c(4.0), &zero), disc(&p[1], &p[2], &c(7.0))],
            false,
        )
    };
    rates_match(&make, &[5.0, 3.0, 1.0], 1e-7);
}

/// A bent spout through leaning circles.
fn spout(p: &[Var], closed: bool, smooth: bool, square: bool) -> Result<Solid> {
    let count = if closed { 5 } else { 4 };
    let mut sections = vec![];
    for i in 0..count {
        let turn = if closed { TAU / 5.0 } else { 0.5 } * i as f64;
        let (s, k) = turn.sin_cos();
        let r = p[0].clone() + p[1].clone() * c((i as f64 * 2.0).cos());
        let frame = Frame {
            origin: [p[2].clone() * c(k), c(0.0), p[2].clone() * c(s)],
            x: [c(k), c(0.0), c(s)],
            y: [c(0.0), c(1.0), c(0.0)],
        };
        let (_, sides) = if square {
            self::square(&r, &c(0.0))
        } else {
            disc(&r, &c(0.0), &c(0.0))
        };
        sections.push((frame, sides));
    }
    if smooth {
        smooth_loft("spout", &sections, closed)
    } else {
        loft("spout", &sections, closed)
    }
}

#[test]
fn smooth_walls_run_through_all_sections() {
    let at = [2.0, 0.3, 10.0];
    for square in [false, true] {
        let m = rates_match(&|p| spout(p, false, true, square), &at, 1e-7);
        // Near the volume of a pipe of that length.
        let area = if square { 16.0 } else { PI * 4.0 };
        let share = m.volume.value / (area * 15.0);
        assert!((0.8..1.25).contains(&share), "{share}");
    }
}

#[test]
fn loops_of_sections_close() {
    let at = [2.0, 0.3, 10.0];
    for (smooth, square) in [(true, false), (true, true), (false, false)] {
        let m = rates_match(&|p| spout(p, true, smooth, square), &at, 1e-7);
        println!("{smooth} {square} {}", m.volume.value);
    }
}

#[test]
fn lofts_can_be_cut_and_rounded() {
    let make = |p: &[Var]| {
        let body = spout(&[c(2.0), c(0.3), c(10.0)], false, true, false)?;
        let drill = cylinder("drill", p[0].clone(), c(30.0))?;
        boolean(
            &body,
            &drill.moved([1.0, 0.0, 0.0], c(PI / 2.0), [c(8.0), c(15.0), c(6.0)]),
            Op::Difference,
        )
    };
    rates_match(&make, &[0.7], 1e-6);
}

#[test]
fn sections_that_do_not_fit_are_refused() {
    let zero = c(0.0);
    let error = |s: &[Section]| loft("bad", s, false).unwrap_err().to_string();
    // The middle of a crescent lies outside it.
    let moon = [[5.0, -5.0], [-1.0, 0.0], [5.0, 5.0], [-3.0, 0.0]];
    let moon = moon.map(|p| Side::line(at(p[0], p[1]))).to_vec();
    let three = polygon(3, &c(4.0), 0.1, &c(9.0));
    assert!(error(&[(level(&zero), moon), three]).contains("equally many"));
}

/// A regular polygon, turned.
fn polygon(n: usize, r: &Var, turn: f64, z: &Var) -> Section {
    let corner = |i: usize| {
        let (s, k) = (TAU * i as f64 / n as f64 + turn).sin_cos();
        Side::line([r.clone() * c(k), r.clone() * c(s)])
    };
    (level(z), (0..n).map(corner).collect())
}

#[test]
fn sections_with_other_numbers_of_corners_divide_each_other() {
    let faces = |s: &Solid| s.faces.len();
    // Corners that face each other join. The others divide the side across from them.
    let cube = |p: &[Var]| {
        loft(
            "l",
            &[square(&p[0], &c(0.0)), polygon(8, &p[1], 0.0, &p[2])],
            false,
        )
    };
    let s = cube(&Var::parameters(&[3.0, 2.0, 5.0])).unwrap();
    assert_eq!(faces(&s), 10);
    rates_match(&cube, &[3.0, 2.0, 5.0], 1e-7);
    let three = |p: &[Var]| {
        let sections = [
            polygon(4, &p[0], 0.2, &c(0.0)),
            polygon(4, &p[1], 0.5, &c(3.0)),
            polygon(3, &p[2], 0.1, &c(7.0)),
            disc(&p[2], &c(0.3), &c(9.0)),
        ];
        loft("l", &sections, false)
    };
    let s = three(&Var::parameters(&[3.0, 2.0, 4.0])).unwrap();
    assert_eq!(faces(&s), 3 * 7 + 2);
    rates_match(&three, &[3.0, 2.0, 4.0], 1e-7);
    // The walls between sections with equally many corners stay as they are.
    let low = |p: &[Var]| {
        let sections = [
            polygon(4, &p[0], 0.2, &c(0.0)),
            polygon(4, &p[1], 0.5, &c(3.0)),
        ];
        loft("l", &sections, false)
    };
    let top = |p: &[Var]| {
        let sections = [
            polygon(4, &p[1], 0.5, &c(3.0)),
            polygon(3, &p[2], 0.1, &c(7.0)),
            disc(&p[2], &c(0.3), &c(9.0)),
        ];
        loft("l", &sections, false)
    };
    let at = [3.0, 2.0, 4.0].map(c);
    let volume = |s: Result<Solid>| s.unwrap().measure().unwrap().volume.value;
    let parts = volume(low(&at)) + volume(top(&at));
    assert!((volume(three(&at)) - parts).abs() < 1e-10);
    // Rounded corners, a smooth wall, and a ring of sections.
    let rounded = |p: &[Var]| {
        let sections = [
            pad(&p[0], &c(3.0), &p[1], &c(0.0)),
            polygon(5, &p[2], 0.3, &c(6.0)),
        ];
        loft("l", &sections, false)
    };
    rates_match(&rounded, &[4.0, 1.0, 3.0], 1e-6);
    let smooth = |p: &[Var]| {
        let sections = [
            polygon(4, &p[0], 0.2, &c(0.0)),
            polygon(6, &p[1], 0.3, &c(3.0)),
            polygon(3, &p[2], 0.1, &c(7.0)),
        ];
        smooth_loft("l", &sections, false)
    };
    rates_match(&smooth, &[3.0, 2.0, 3.0], 1e-6);
}

/// A smooth tube of circles or squares along points of the plane `y = 0`, each given
/// with the angle by which its section leans.
fn tube(r: f64, path: &[[f64; 3]], square: bool, smooth: bool) -> Result<Solid> {
    let section = |&[x, z, lean]: &[f64; 3]| {
        let (s, k) = lean.to_radians().sin_cos();
        let frame = Frame {
            origin: [c(x), c(0.0), c(z)],
            x: [c(k), c(0.0), c(-s)],
            y: [c(0.0), c(1.0), c(0.0)],
        };
        let flat = if square {
            self::square(&c(r), &c(0.0))
        } else {
            disc(&c(r), &c(0.0), &c(0.0))
        };
        (frame, flat.1)
    };
    let sections: Vec<Section> = path.iter().map(section).collect();
    if smooth {
        smooth_loft("tube", &sections, false)
    } else {
        loft("tube", &sections, false)
    }
}

#[test]
fn walls_that_run_through_each_other_are_refused() {
    let crosses = |r, path: &[[f64; 3]], what: &str| {
        for (square, smooth) in [(false, false), (true, false), (false, true), (true, true)] {
            match tube(r, path, square, smooth) {
                Err(e) if e.to_string().contains("cross") => {}
                Err(e) => panic!("{what} {square} {smooth}: {e}"),
                Ok(_) => panic!("{what} {square} {smooth} was built"),
            }
        }
    };
    let clear = |r, path: &[[f64; 3]], what: &str| {
        for (square, smooth) in [(false, false), (true, false), (false, true), (true, true)] {
            if let Err(e) = tube(r, path, square, smooth) {
                panic!("{what} {square} {smooth}: {e}");
            }
        }
    };
    // Three quarters of a ring, then on through where it began.
    let ring = |turns: usize, rise: f64| -> Vec<[f64; 3]> {
        let at = |i: usize| {
            let a = i as f64 * PI / 6.0;
            [
                10.0 * a.cos() - 10.0 + rise * i as f64,
                10.0 * a.sin(),
                -a.to_degrees(),
            ]
        };
        (0..=turns).map(at).collect()
    };
    clear(2.0, &ring(10, 0.0), "most of a ring");
    clear(2.0, &ring(14, 0.7), "a widening ring");
    crosses(2.0, &ring(12, 0.2), "a ring that ends inside its start");
    crosses(2.0, &ring(14, 0.3), "a ring that runs along itself");
    // A bend that is tighter than the tube is wide.
    let bend = |x: f64| [[0.0, 0.0, 0.0], [x, x, 90.0], [2.0 * x, 0.1, 180.0]];
    clear(1.0, &bend(3.0), "a wide bend");
    crosses(4.0, &bend(1.0), "a tight bend");
    // It crosses itself and shows no edge there.
    let bow = [
        [0.0, 0.0, 45.0],
        [8.0, 8.0, 0.0],
        [0.0, 13.0, -90.0],
        [-8.0, 8.0, -180.0],
        [0.0, 0.0, -225.0],
        [8.0, -8.0, -225.0],
    ];
    crosses(1.0, &bow, "a bow");
}

#[test]
fn walls_that_lose_their_corner_can_be_cut() {
    // The walls meet at an edge below, and run on smoothly from the circle.
    let make = |p: &[Var]| {
        let zero = c(0.0);
        let sections = [
            square(&p[0], &zero),
            disc(&c(3.0), &zero, &c(6.0)),
            disc(&c(4.0), &c(1.0), &c(11.0)),
        ];
        let body = smooth_loft("body", &sections, false)?;
        let plate = block("plate", [c(14.0), c(14.0), c(3.0)])?;
        let plate = plate.moved([0.0, 0.0, 1.0], c(0.0), [c(-7.0), c(-7.0), c(-2.0)]);
        boolean(&body, &plate, Op::Union)
    };
    rates_match(&make, &[4.0], 1e-6);
}

#[test]
fn round_lofts_become_shells() {
    let make = |p: &[Var]| {
        let zero = c(0.0);
        let sections = [
            disc(&p[0], &zero, &zero),
            disc(&c(3.0), &zero, &c(6.0)),
            disc(&c(4.0), &c(1.0), &c(11.0)),
        ];
        smooth_loft("body", &sections, false)
    };
    let hollow = |p: &[Var]| {
        let body = make(p)?;
        let end = body.faces.iter().position(|f| f.surface == 1).unwrap();
        body.shelled("wall", &p[1], &[end])
    };
    rates_match(&hollow, &[5.0, 0.3], 1e-6);
}

/// The walls between a square and a circle cross at its corners and are tangent at the top.
#[test]
fn walls_that_become_tangent_can_be_offset() {
    let make = |p: &[Var]| {
        let low = square(&c(4.0), &c(0.0));
        loft("body", &[low, disc(&p[0], &c(0.0), &c(6.0))], false)
    };
    let thick = |p: &[Var]| {
        let body = make(p)?;
        body.offset("wall", &vec![p[1].clone(); body.faces.len()])
    };
    let wide = thick(&Var::parameters(&[3.0, 0.2])).unwrap();
    for m in [
        wide.measure().unwrap(),
        rates_match(&thick, &[3.0, -0.3], 1e-6),
    ] {
        // A solid grows by its area.
        let grows = m.volume.gradient[1].unwrap();
        assert!((grows / m.area.value - 1.0).abs() < 1e-9);
    }
    let cup = |p: &[Var]| {
        let body = make(p)?;
        let end = |f: &usize| {
            let s = &body.surfaces[body.faces[*f].surface].shape;
            s.kind == Kind::Plane && s.origin[2] > 1.0
        };
        let end = (0..body.faces.len()).find(end).unwrap();
        body.shelled("wall", &p[1], &[end])
    };
    rates_match(&cup, &[3.0, 0.3], 1e-6);
}

#[test]
fn round_lofts_have_fine_meshes() {
    let zero = c(0.0);
    let body = loft(
        "body",
        &[disc(&c(5.0), &zero, &zero), egg(&c(3.0), &c(2.5), &c(6.0))],
        false,
    )
    .unwrap();
    let exact = body.measure().unwrap().volume.value;
    for (segments, most) in [(48, 2e-3), (96, 5e-4), (192, 1.3e-4)] {
        let mesh = body.mesh(segments).unwrap();
        let of = |i: u32| mesh.positions[i as usize];
        let volume = |t: &[u32; 3]| {
            let [a, b, c] = t.map(of);
            let n = [
                b[1] * c[2] - b[2] * c[1],
                b[2] * c[0] - b[0] * c[2],
                b[0] * c[1] - b[1] * c[0],
            ];
            (a[0] * n[0] + a[1] * n[1] + a[2] * n[2]) / 6.0
        };
        let share = mesh.triangles.iter().map(volume).sum::<f64>() / exact - 1.0;
        assert!(share.abs() < most, "{segments}: {share}");
        assert!(
            mesh.triangles.len() < 5 * segments * segments,
            "{}",
            mesh.triangles.len()
        );
    }
}

#[test]
fn corners_that_only_happen_to_face_each_other() {
    // One corner of the square moves around, away from the one above it.
    let make = |p: &[Var]| {
        let (ground, mut low) = square(&c(3.0), &c(0.0));
        low[2].start = [c(3.0) - p[0].clone(), c(3.0) + p[0].clone()];
        loft(
            "l",
            &[(ground, low), polygon(8, &c(2.0), 0.0, &c(5.0))],
            false,
        )
    };
    let volume = |x: f64| make(&[c(x)]).unwrap().measure().unwrap().volume.value;
    let m = make(&Var::parameters(&[0.0])).unwrap().measure().unwrap();
    let slope = (volume(1e-3) - volume(-1e-3)) / 2e-3;
    assert!(
        (m.volume.gradient[0].unwrap() - slope).abs() < 1e-5,
        "{m:?} {slope}"
    );
    assert_eq!(m.area.gradient[0], None);
}

#[test]
fn a_ring_of_sections_with_other_numbers_of_corners_closes() {
    let make = |p: &[Var]| {
        let section = |k: usize| {
            let (s, t) = (TAU * k as f64 / 6.0).sin_cos();
            let mut frame = Frame::ground();
            frame.origin = [c(9.0 * t), c(9.0 * s), c(0.0)];
            frame.x = [c(t), c(s), c(0.0)];
            frame.y = [c(0.0), c(0.0), c(1.0)];
            (frame, polygon(3 + k % 2, &p[k % 2], 0.3, &c(0.0)).1)
        };
        loft("ring", &(0..6).map(section).collect::<Vec<_>>(), true)
    };
    let s = make(&Var::parameters(&[2.0, 1.5])).unwrap();
    assert_eq!((s.euler(), s.faces.len()), (0, 36));
    rates_match(&make, &[2.0, 1.5], 1e-7);
}

/// Outlines whose points are spaced differently in every section. Their pieces divide the
/// walls into strips, some of which are ten thousand times narrower than others.
#[test]
fn walls_can_have_very_narrow_strips() {
    let ring = |z: f64, a: f64, b: f64, power: f64| -> Section {
        let share = |x: f64| {
            if x.abs() < 1e-9 {
                0.0
            } else {
                x.signum() * x.abs().powf(2.0 / power)
            }
        };
        let point = |i: usize| {
            let (s, k) = (TAU * i as f64 / 16.0).sin_cos();
            at(a * share(k), b * share(s))
        };
        let points: Vec<Point2> = (0..16).map(point).collect();
        (level(&c(z)), vec![Side::around(&points).unwrap()])
    };
    // Height, half length, half depth and power of each section.
    let rings = [
        (0.0, 40.0, 26.0, 3.5),
        (4.0, 44.0, 31.0, 3.5),
        (18.0, 46.0, 32.0, 3.5),
        (50.0, 45.0, 30.0, 3.5),
        (90.0, 44.0, 28.0, 3.5),
        (115.0, 43.0, 26.0, 3.3),
        (140.0, 40.0, 25.0, 3.1),
        (165.0, 38.0, 26.0, 2.8),
        (185.0, 34.0, 26.0, 2.5),
        (205.0, 34.0, 24.0, 2.2),
        (220.0, 27.0, 21.0, 2.1),
        (230.0, 16.0, 15.0, 2.0),
        (245.0, 13.0, 13.0, 2.0),
    ]
    .map(|(z, a, b, power)| ring(z, a, b, power));
    let volume = |s: &[Section]| {
        let made = loft("jar", s, false).unwrap();
        made.measure().unwrap().volume.value
    };
    let bands: f64 = rings.windows(2).map(volume).sum();
    let whole = volume(&rings);
    assert!(
        (whole / bands - 1.0).abs() < 1e-12,
        "{whole} against {bands}"
    );
}
