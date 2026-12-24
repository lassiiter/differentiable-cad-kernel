//! Outlines carried along paths, against closed forms and rebuilt parts.

use solidgrad_kernel::*;
use std::collections::HashMap;
use std::f64::consts::{PI, TAU};

fn c(x: f64) -> Var {
    x.into()
}

fn point(p: [f64; 3]) -> [Var; 3] {
    p.map(Var::from)
}

fn disc(r: &Var) -> Vec<Side> {
    vec![Side::arc([r.clone(), c(0.0)], [c(0.0), c(0.0)], true)]
}

fn bar(w: &Var, h: &Var) -> Vec<Side> {
    let corner = |a: f64, b: f64| [w.clone() * c(0.5 * a), h.clone() * c(0.5 * b)];
    let corners = [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)];
    polygon(&corners.map(|(a, b)| corner(a, b)))
}

fn line(to: [f64; 3]) -> Step {
    Step::Line {
        to: point(to),
        round: None,
    }
}

fn open(steps: Vec<Step>) -> SweepPath {
    SweepPath {
        start: point([0.0; 3]),
        steps,
        closed: false,
    }
}

/// Up, around a corner of radius `r`, and sideways.
fn bend(r: Var) -> SweepPath {
    let first = Step::Line {
        to: point([0.0, 0.0, 10.0]),
        round: Some(r),
    };
    open(vec![first, line([20.0, 0.0, 10.0])])
}

/// A curve that leaves every plane.
fn smooth(x: Var) -> SweepPath {
    open(vec![Step::Curve {
        points: vec![
            [c(2.0), x, c(8.0)],
            point([8.0, -3.0, 14.0]),
            point([15.0, 2.0, 15.0]),
        ],
        start: Some(point([0.0, 0.0, 1.0])),
        end: None,
    }])
}

/// The size changes evenly from 1 to `end`, and the outline turns by `twist`.
fn changing(end: Var, twist: Var) -> Along {
    let sizes = vec![[c(0.0), c(1.0)], [c(1.0), end]];
    Along { twist, sizes }
}

fn carried(outline: Vec<Side>, path: &SweepPath, along: &Along) -> Result<Solid> {
    sweep("sweep", &Frame::ground(), &[outline], path, along)
}

/// A frame whose third direction is `x`.
fn upright() -> Frame {
    Frame {
        origin: point([0.0; 3]),
        x: point([0.0, 1.0, 0.0]),
        y: point([0.0, 0.0, 1.0]),
    }
}

fn close(got: f64, want: f64, tol: f64, what: &str) {
    let gap = (got - want).abs() / (1.0 + want.abs());
    assert!(gap <= tol, "{what}: {got} instead of {want}");
}

/// Check a quantity and its rates.
fn matches(q: &Quantity, value: f64, rates: &[f64], what: &str) {
    close(q.value, value, 1e-12, what);
    for (k, rate) in rates.iter().enumerate() {
        close(q.gradient[k].unwrap(), *rate, 1e-11, &format!("{what} {k}"));
    }
}

/// Compare all rates with fourth-order differences of rebuilt parts.
fn rates_hold(values: &[f64], tol: f64, build: impl Fn(&[Var]) -> Result<Solid> + Sync) {
    let all = |m: Measure| {
        let [x, y, z] = m.centroid;
        [m.volume, m.area, x, y, z]
    };
    let m = all(build(&Var::parameters(values)).unwrap().measure().unwrap());
    let h = 1e-3;
    let at = |k: usize, by: f64| {
        let moved = |(i, v): (usize, &f64)| c(v + if i == k { by } else { 0.0 });
        let p: Vec<Var> = values.iter().enumerate().map(moved).collect();
        all(build(&p).unwrap().measure().unwrap()).map(|q| q.value)
    };
    let at = &at;
    for k in 0..values.len() {
        let [a, b, d, e] = std::thread::scope(|s| {
            [-2.0, -1.0, 1.0, 2.0]
                .map(|n| s.spawn(move || at(k, n * h)))
                .map(|t| t.join().unwrap())
        });
        for i in 0..5 {
            let slope = (a[i] - 8.0 * b[i] + 8.0 * d[i] - e[i]) / (12.0 * h);
            let what = format!("rate of {i} with {k}");
            close(m[i].gradient[k].unwrap(), slope, tol, &what);
        }
    }
}

#[test]
fn a_bent_pipe_matches_its_closed_form() {
    let p = Var::parameters(&[1.0, 4.0]);
    let s = carried(disc(&p[0]), &bend(p[1].clone()), &Along::default()).unwrap();
    // Two rods and a quarter of a torus.
    assert_eq!(s.faces.len(), 5);
    let m = s.measure().unwrap();
    let length = 30.0 + 4.0 * (PI / 2.0 - 2.0);
    let slower = PI / 2.0 - 2.0;
    let rates = [2.0 * PI * length, PI * slower];
    matches(&m.volume, PI * length, &rates, "volume");
    let area = 2.0 * PI * length + 2.0 * PI;
    let rates = [2.0 * PI * length + 4.0 * PI, 2.0 * PI * slower];
    matches(&m.area, area, &rates, "area");
}

#[test]
fn flat_walls_run_on_through_a_bend() {
    let p = Var::parameters(&[2.0, 1.5]);
    let s = carried(bar(&p[0], &p[1]), &bend(c(4.0)), &Along::default()).unwrap();
    // The two sides in the plane of the bend are one face each.
    assert_eq!(s.faces.len(), 10);
    let length = 30.0 + 4.0 * (PI / 2.0 - 2.0);
    let m = s.measure().unwrap();
    let rates = [1.5 * length, 2.0 * length];
    matches(&m.volume, 3.0 * length, &rates, "volume");
}

#[test]
fn a_mitred_frame_matches_its_closed_form() {
    let p = Var::parameters(&[1.0, 2.0]);
    let corners = [
        [10.0, 0.0, 0.0],
        [10.0, 8.0, 0.0],
        [0.0, 8.0, 0.0],
        [0.0; 3],
    ];
    let path = SweepPath {
        start: point([0.0; 3]),
        steps: corners.map(line).to_vec(),
        closed: true,
    };
    let outline = [bar(&p[0], &p[1])];
    let s = sweep("frame", &upright(), &outline, &path, &Along::default()).unwrap();
    // Four walls inside, four outside, a top and a bottom.
    assert_eq!(s.faces.len(), 10);
    let m = s.measure().unwrap();
    matches(&m.volume, 72.0, &[72.0, 36.0], "volume");
    matches(&m.area, 2.0 * 36.0 * 3.0, &[72.0, 72.0], "area");
}

#[test]
fn sizes_and_twists_match_their_closed_forms() {
    let up = open(vec![line([0.0, 0.0, 10.0])]);
    let p = Var::parameters(&[2.0, 1.0, 0.5]);
    let along = changing(p[2].clone(), c(1.2));
    let m = carried(bar(&p[0], &p[1]), &up, &along).unwrap().measure();
    // The square of the size, along the path.
    let share = (1.0 + 0.5 + 0.25) / 3.0;
    let rates = [10.0 * share, 20.0 * share, 20.0 * 2.0 / 3.0];
    let v = m.unwrap().volume;
    close(v.value, 20.0 * share, 1e-11, "volume");
    for (k, rate) in rates.iter().enumerate() {
        close(v.gradient[k].unwrap(), *rate, 1e-10, "rate of the volume");
    }
    let s = carried(disc(&p[0]), &up, &changing(p[2].clone(), c(0.0))).unwrap();
    let m = s.measure().unwrap();
    matches(&m.volume, 40.0 * PI * share, &[40.0 * PI * share], "a cone");
}

/// A tube around a curve holds its section times the length, whatever the curve does,
/// as long as the centre of the section rides on the curve. Its side is the rate of
/// that with the radius.
#[test]
fn tubes_obey_pappus_along_a_curve() {
    let p = Var::parameters(&[1.0]);
    let along = Along::default();
    let m = carried(disc(&p[0]), &smooth(c(3.0)), &along).unwrap();
    let m = m.measure().unwrap();
    let length = m.volume.value / PI;
    close(m.area.value, 2.0 * PI * (length + 1.0), 1e-11, "area");
    close(
        m.volume.gradient[0].unwrap(),
        2.0 * PI * length,
        1e-10,
        "rate of the volume",
    );
    for twist in [0.0, 1.0] {
        let square = bar(&c(1.0), &c(1.0));
        let s = carried(square, &smooth(c(3.0)), &changing(c(1.0), c(twist)));
        let volume = s.unwrap().measure().unwrap().volume.value;
        // Its walls are fitted to 1e-11 of its size.
        close(volume, length, 1e-10, "a square bar");
    }
}

#[test]
fn rates_match_rebuilt_sweeps() {
    let still = Along::default();
    rates_hold(&[1.0, 3.0], 1e-9, |p| {
        carried(disc(&p[0]), &smooth(p[1].clone()), &still)
    });
    rates_hold(&[1.5, 3.0, 0.5, 1.0], 1e-9, |p| {
        let along = changing(p[2].clone(), p[3].clone());
        carried(bar(&p[0], &c(1.0)), &smooth(p[1].clone()), &along)
    });
    // Around a closed curve, starting and ending in one frame.
    rates_hold(&[1.0, 2.0], 1e-8, |p| {
        let points = vec![
            [c(12.0), c(9.0), p[1].clone()],
            point([0.0, 12.0, 0.0]),
            point([-9.0, 0.0, 3.0]),
            point([0.0, -10.0, 0.0]),
            point([10.0, 0.0, 0.0]),
        ];
        let (start, end) = (None, None);
        let path = SweepPath {
            start: point([10.0, 0.0, 0.0]),
            steps: vec![Step::Curve { points, start, end }],
            closed: true,
        };
        sweep("loop", &upright(), &[disc(&p[0])], &path, &still)
    });
}

/// A wall with many knots along the path has to reach past its corners across it.
#[test]
fn curved_bars_can_be_joined_and_cut() {
    let path = open(vec![Step::Curve {
        points: vec![[4.0, 0.0, 6.0], [2.0, 0.0, 14.0], [-3.0, 0.0, 18.0]]
            .into_iter()
            .map(point)
            .collect(),
        start: Some(point([0.3, 0.0, 1.0])),
        end: Some(point([-1.0, 0.0, 0.2])),
    }]);
    let volume = |s: &Solid| s.measure().unwrap().volume.value;
    for outline in [bar(&c(1.0), &c(0.7)), disc(&c(0.5))] {
        let rod = carried(outline, &path, &Along::default()).unwrap();
        let ball = sphere("ball", c(5.0)).unwrap();
        let both = boolean(&ball, &rod, Op::Union).unwrap();
        let cut = boolean(&ball, &rod, Op::Difference).unwrap();
        close(volume(&both) - volume(&cut), volume(&rod), 1e-10, "the rod");
        assert_eq!(both.faces.len(), rod.faces.len());
        let mesh = both.mesh(48).unwrap();
        check_mesh(&mesh, volume(&both));
    }
}

fn check_mesh(mesh: &Mesh, volume: f64) {
    let mut sides: HashMap<(u32, u32), i32> = HashMap::new();
    let mut held = 0.0;
    for t in &mesh.triangles {
        for k in 0..3 {
            let (a, b) = (t[k], t[(k + 1) % 3]);
            let way = if a < b { 1 } else { -1 };
            *sides.entry((a.min(b), a.max(b))).or_default() += way;
        }
        let [a, b, c] = t.map(|i| mesh.positions[i as usize]);
        held += a[0] * (b[1] * c[2] - b[2] * c[1])
            + a[1] * (b[2] * c[0] - b[0] * c[2])
            + a[2] * (b[0] * c[1] - b[1] * c[0]);
    }
    assert!(sides.values().all(|n| *n == 0), "the mesh is open");
    close(held / 6.0, volume, 1e-2, "volume of the mesh");
}

#[test]
fn impossible_sweeps_are_refused() {
    let still = Along::default();
    let refused = |outline: Vec<Side>, path: SweepPath, along: &Along, word: &str| {
        let Err(e) = carried(outline, &path, along) else {
            panic!("built although it should say '{word}'")
        };
        assert!(e.to_string().contains(word), "{e} instead of {word}");
    };
    let rod = || disc(&c(1.0));
    refused(rod(), bend(c(0.9)), &still, "bends more sharply");
    refused(rod(), bend(c(30.0)), &still, "too short");
    let curve = |points: &[[f64; 3]]| {
        open(vec![Step::Curve {
            points: points.iter().copied().map(point).collect(),
            start: None,
            end: None,
        }])
    };
    let loop_ = [
        [0.0, 0.0, 10.0],
        [8.0, 0.0, 14.0],
        [8.0, 0.0, 6.0],
        [-8.0, 0.0, 6.0],
    ];
    refused(rod(), curve(&loop_), &still, "runs into itself");
    let back = open(vec![line([0.0, 0.0, 10.0]), line([0.0, 0.0, 2.0])]);
    refused(rod(), back, &still, "turns back");
    let up = open(vec![line([0.0, 0.0, 10.0])]);
    refused(rod(), up, &changing(c(0.0), c(0.0)), "positive size");
    let ring = SweepPath {
        closed: true,
        ..curve(&[[9.0, 0.0, 9.0], [18.0, 0.0, 0.0], [0.0; 3]])
    };
    refused(rod(), ring, &changing(c(0.5), c(0.0)), "last size");
}

fn corners(corners: &[[f64; 2]]) -> Vec<Side> {
    let side = |p: &[f64; 2]| Side::line([c(p[0]), c(p[1])]);
    corners.iter().map(side).collect()
}

/// Up by `h`, a corner by an angle and then an arc of radius `r` over `0.8`.
fn hook(degrees: f64, h: &Var, r: &Var) -> SweepPath {
    let (s, k) = degrees.to_radians().sin_cos();
    let on = |t: f64| {
        let (along, across) = (t.sin(), 1.0 - t.cos());
        let x = r.clone() * c(k * across + s * along);
        [x, c(0.0), h.clone() + r.clone() * c(k * along - s * across)]
    };
    let up = Step::Line {
        to: on(0.0),
        round: None,
    };
    let arc = Step::Arc {
        through: Some(on(0.4)),
        to: on(0.8),
    };
    open(vec![up, arc])
}

/// Volume and area by Open CASCADE, with its sections extended at the corner. It cannot
/// build the round ones.
#[test]
fn a_corner_can_lie_beside_an_arc() {
    let still = Along::default();
    let square = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]];
    let right = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    let left = [[-1.0, 0.0], [0.0, 0.0], [0.0, 1.0], [-1.0, 1.0]];
    for (outline, degrees, volume, area) in [
        (square, 30.0, 71.99931361, 151.99720575),
        (square, -90.0, 72.03034071, 152.11867330),
        (square, 110.0, 71.88667474, 151.52708807),
        (right, 30.0, 17.33170762, 71.32646291),
        (right, 110.0, 16.11518937, 66.39428938),
        (left, 70.0, 19.10020754, 78.40083015),
    ] {
        let path = hook(degrees, &c(10.0), &c(10.0));
        let s = carried(corners(&outline), &path, &still).unwrap();
        let m = s.measure().unwrap();
        close(m.volume.value, volume, 1e-8, "volume");
        close(m.area.value, area, 1e-8, "area");
        s.mesh(24).unwrap();
    }
    rates_hold(&[1.0, 10.0, 9.0], 1e-7, |p| {
        carried(bar(&p[0], &c(1.5)), &hook(50.0, &p[1], &p[2]), &still)
    });
    rates_hold(&[1.0, 10.0], 1e-6, |p| {
        carried(disc(&p[0]), &hook(-60.0, &p[1], &c(9.0)), &still)
    });
    // A curve between two corners, and a closed path with two.
    let bow = |x: Var| {
        let curve = Step::Curve {
            points: vec![[x, c(1.0), c(12.0)], point([14.0, 0.0, 10.0])],
            start: Some(point([1.0, 0.0, 1.0])),
            end: Some(point([1.0, 0.0, -1.0])),
        };
        open(vec![line([0.0, 0.0, 8.0]), curve, line([14.0, 0.0, 0.0])])
    };
    let s = carried(bar(&c(1.0), &c(1.0)), &bow(c(7.0)), &still).unwrap();
    assert_eq!(s.euler(), 2);
    rates_hold(&[7.0], 1e-6, |p| {
        carried(bar(&c(1.0), &c(1.0)), &bow(p[0].clone()), &still)
    });
    let moon = SweepPath {
        closed: true,
        ..open(vec![
            line([0.0, 0.0, 20.0]),
            Step::Arc {
                through: Some(point([10.0, 0.0, 10.0])),
                to: point([0.0; 3]),
            },
        ])
    };
    for (outline, faces) in [(corners(&square), 8), (disc(&c(1.0)), 4)] {
        let s = carried(outline, &moon, &still).unwrap();
        assert_eq!((s.faces.len(), s.euler()), (faces, 0));
        s.mesh(24).unwrap();
    }
    let tapered = carried(corners(&square), &moon, &changing(c(1.0), c(0.0)));
    assert!(tapered.is_ok());
    // The size at the corner makes two bars of it, which end on the plane between them.
    let tapered = hook(30.0, &c(10.0), &c(10.0));
    let tapered = carried(corners(&square), &tapered, &changing(c(0.5), c(0.0))).unwrap();
    assert_eq!(tapered.euler(), 2);
    let share = (1.0 + 0.5 + 0.25) / 3.0;
    let volume = tapered.measure().unwrap().volume.value;
    close(volume, 72.0 * share, 1e-3, "a tapered hook");
}

/// Two half circles of radius `r` about the origin.
fn hoop(r: &Var) -> SweepPath {
    let on = |x: f64, y: f64| [r.clone() * c(x), r.clone() * c(y), c(0.0)];
    let half = |s: f64| Step::Arc {
        through: Some(on(0.0, s)),
        to: on(-s, 0.0),
    };
    SweepPath {
        start: on(1.0, 0.0),
        steps: vec![half(1.0), half(-1.0)],
        closed: true,
    }
}

/// The outline comes back turned onto itself, so its sides run into other ones.
#[test]
fn closed_paths_can_twist_and_change_the_size() {
    let frame = Frame {
        origin: [c(10.0), c(0.0), c(0.0)],
        x: point([1.0, 0.0, 0.0]),
        y: point([0.0, 0.0, 1.0]),
    };
    let around = |outline: Vec<Side>, r: &Var, along: &Along| {
        sweep("ring", &frame, &[outline], &hoop(r), along)
    };
    let twisted = |turns: f64| Along {
        twist: c(TAU * turns),
        sizes: vec![],
    };
    for (outline, turns) in [
        (bar(&c(2.0), &c(2.0)), 0.25),
        (bar(&c(3.0), &c(1.0)), -0.5),
        (bar(&c(3.0), &c(1.0)), 1.0),
    ] {
        let area = if turns == 0.25 { 4.0 } else { 3.0 };
        let p = Var::parameters(&[10.0]);
        let s = around(outline, &p[0], &twisted(turns)).unwrap();
        assert_eq!((s.faces.len(), s.euler()), (8, 0));
        let v = s.measure().unwrap().volume;
        close(v.value, area * TAU * 10.0, 1e-10, "a twisted ring");
        close(v.gradient[0].unwrap(), area * TAU, 1e-9, "its rate");
        s.mesh(24).unwrap();
    }
    let breathing = |p: &[Var]| {
        let sizes = vec![[c(0.0), c(1.0)], [c(0.3), p[0].clone()], [c(1.0), c(1.0)]];
        let along = Along {
            twist: c(TAU / 4.0),
            sizes,
        };
        around(bar(&c(2.0), &c(2.0)), &p[1], &along)
    };
    rates_hold(&[1.3, 10.0], 1e-7, breathing);
    let word = |s: Result<Solid>| s.unwrap_err().to_string();
    let bent = around(bar(&c(3.0), &c(1.0)), &c(10.0), &twisted(0.25));
    assert!(word(bent).contains("back onto itself"));
}

/// A smooth loop through six points, which depends on two sizes.
fn egg(a: &Var, b: &Var) -> Vec<Side> {
    let at = |i: usize| -> Point2 {
        let (s, k) = (2.0 * PI * i as f64 / 6.0).sin_cos();
        [a.clone() * c(k + 0.1 * k * k), b.clone() * c(s)]
    };
    vec![Side::around(&(0..6).map(at).collect::<Vec<_>>()).unwrap()]
}

#[test]
fn a_curved_outline_follows_its_path() {
    // Along a line it is an extrusion.
    let sketch = Frame::ground();
    let p = Var::parameters(&[1.5, 1.0]);
    let up = [c(0.0), c(0.0), c(10.0)];
    let want = extrude("post", &sketch, &[egg(&p[0], &p[1])], &up).unwrap();
    let got = carried(
        egg(&p[0], &p[1]),
        &open(vec![line([0.0, 0.0, 10.0])]),
        &Along::default(),
    );
    let [got, want] = [got.unwrap(), want].map(|s| s.measure().unwrap());
    for (a, b) in [(&got.volume, &want.volume), (&got.area, &want.area)] {
        close(a.value, b.value, 1e-10, "a post");
        for k in 0..2 {
            close(
                a.gradient[k].unwrap(),
                b.gradient[k].unwrap(),
                1e-9,
                "its rate",
            );
        }
    }
    let bent = |p: &[Var]| carried(egg(&p[0], &p[1]), &bend(p[2].clone()), &Along::default());
    rates_hold(&[1.5, 1.0, 5.0], 1e-7, bent);
    let bent = |p: &[Var]| {
        let along = changing(p[1].clone(), p[2].clone());
        carried(egg(&p[0], &c(1.0)), &smooth(c(4.0)), &along)
    };
    rates_hold(&[1.5, 0.6, 0.8], 1e-6, bent);
}

/// Past its ends, a curved bar goes on straight.
#[test]
fn curved_bars_grow_past_their_ends() {
    let long = |by: f64| {
        let rod = sweep(
            "rod",
            &Frame::ground(),
            &[disc(&c(1.0))],
            &smooth(c(3.0)),
            &Along::default(),
        );
        rod.unwrap().measure().unwrap().volume.value / PI + by
    };
    // For each outline, its area once it is grown.
    let round = |r: f64, d: f64| PI * (r + d).powi(2);
    let flat = |r: f64, d: f64| 4.0 * (r + d).powi(2);
    type Case<'a> = (
        &'a dyn Fn(&Var) -> Vec<Side>,
        &'a dyn Fn(f64, f64) -> f64,
        f64,
    );
    let cases: [Case; 2] = [
        (&disc, &round, 0.3),
        (
            &|r| bar(&(r.clone() * c(2.0)), &(r.clone() * c(2.0))),
            &flat,
            0.2,
        ),
    ];
    for (outline, area, by) in cases {
        let rod = |r: &Var| {
            let path = smooth(c(3.0));
            sweep(
                "rod",
                &Frame::ground(),
                &[outline(r)],
                &path,
                &Along::default(),
            )
            .unwrap()
        };
        let m = |values: [f64; 2], moved: bool| {
            let p = Var::parameters(&values);
            let s = rod(&p[0]);
            let s = if moved {
                let level = |f: &usize| s.surfaces[s.faces[*f].surface].shape.kind == Kind::Plane;
                let end = (0..s.faces.len()).rfind(level).unwrap();
                s.offset_faces("longer", &[end], &p[1])
            } else {
                s.offset("wider", &vec![p[1].clone(); s.faces.len()])
            };
            s.unwrap().measure().unwrap()
        };
        let wide = m([1.0, by], false);
        let exact = area(1.0, by) * long(2.0 * by);
        assert!((wide.volume.value / exact - 1.0).abs() < 1e-7);
        // Growing by a little adds the area of all faces, or of the ends too for a wider rod.
        let rates: Vec<f64> = wide.volume.gradient.iter().map(|g| g.unwrap()).collect();
        assert!((rates[1] / wide.area.value - 1.0).abs() < 1e-8);
        let ends = 2.0 * area(1.0, by);
        assert!((rates[0] / (wide.area.value - ends) - 1.0).abs() < 1e-7);
        let pulled = m([1.0, 3.0], true);
        assert!((pulled.volume.value / (area(1.0, 0.0) * long(3.0)) - 1.0).abs() < 1e-7);
        assert!((pulled.volume.gradient[1].unwrap() / area(1.0, 0.0) - 1.0).abs() < 1e-8);
    }
}
