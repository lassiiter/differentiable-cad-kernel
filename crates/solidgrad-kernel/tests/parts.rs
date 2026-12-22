//! Whole-part checks against closed forms, the core's own rebuilds and known
//! refusals. Open CASCADE comparisons live in `validation/occt/gate.py`.

mod common;

use common::build;
use solidgrad_kernel::*;
use std::f64::consts::PI;

fn measured(name: &str, values: &[f64]) -> Result<(Solid, Measure)> {
    let solid = build(name, &Var::parameters(values))?;
    let m = solid.measure()?;
    Ok((solid, m))
}

fn outputs(m: &Measure) -> [Quantity; 5] {
    let [x, y, z] = m.centroid.clone();
    [m.volume.clone(), m.area.clone(), x, y, z]
}

fn close(a: f64, b: f64, tol: f64, what: &str) {
    assert!(
        (a - b).abs() <= tol * b.abs().max(1.0),
        "{what}: {a} against {b}"
    );
}

/// Repeatable numbers in `[lo, hi)`.
struct Draw(u64);
impl Draw {
    fn next(&mut self, lo: f64, hi: f64) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        lo + (hi - lo) * (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// Area of overlap swept by a branch of radius `r` inside a pipe of radius `big`.
fn saddle(big: f64, r: f64) -> f64 {
    let n = 4000;
    // Smooth and periodic, so the trapezoid rule converges geometrically.
    let f = |i: usize| {
        let (s, c) = (2.0 * PI * i as f64 / n as f64).sin_cos();
        r * r * c * c * (big * big - r * r * s * s).sqrt()
    };
    (0..n).map(f).sum::<f64>() * 2.0 * PI / n as f64
}

#[test]
fn slanted_hole_matches_its_closed_form() {
    let (w, d, t, r, tilt) = (40.0, 30.0, 8.0, 3.0, 25.0_f64);
    let (solid, m) = measured("slanted_hole", &[w, d, t, r, tilt, 20.0, 15.0]).unwrap();
    assert_eq!(
        (solid.faces.len(), solid.edges.len(), solid.euler()),
        (7, 14, 0)
    );
    let (sin, cos) = tilt.to_radians().sin_cos();
    let hole = PI * r * r / cos;
    close(m.volume.value, w * d * t - hole * t, 1e-13, "volume");
    let exact = [
        d * t,
        w * t,
        w * d - hole,
        -2.0 * hole * t / r,
        -hole * t * sin / cos * PI / 180.0,
        0.0,
        0.0,
    ];
    for (g, e) in m.volume.gradient.iter().zip(exact) {
        close(g.unwrap(), e, 1e-11, "volume rate");
    }
}

#[test]
fn tee_matches_an_independent_integral() {
    let (big, len, r, reach) = (8.0, 40.0, 5.0, 25.0);
    let (solid, m) = measured("tee", &[big, len, r, reach, 20.0, 0.0]).unwrap();
    assert_eq!(
        (solid.faces.len(), solid.edges.len(), solid.euler()),
        (5, 4, 2)
    );
    let volume = |a: f64, b: f64| PI * (a * a * len + b * b * reach) - saddle(a, b);
    close(m.volume.value, volume(big, r), 1e-13, "volume");
    let h = 1e-3;
    let slope =
        |f: &dyn Fn(f64) -> f64| (f(-2.0 * h) - 8.0 * f(-h) + 8.0 * f(h) - f(2.0 * h)) / (12.0 * h);
    close(
        m.volume.gradient[0].unwrap(),
        slope(&|e| volume(big + e, r)),
        1e-10,
        "main radius",
    );
    close(
        m.volume.gradient[2].unwrap(),
        slope(&|e| volume(big, r + e)),
        1e-10,
        "branch radius",
    );
    close(
        m.volume.gradient[3].unwrap(),
        PI * r * r,
        1e-12,
        "branch length",
    );
}

#[test]
fn names_say_which_feature_made_each_edge() {
    let (solid, _) = measured("tee", &[8.0, 40.0, 5.0, 25.0, 20.0, 0.0]).unwrap();
    let names = |s: &Solid| {
        (0..s.edges.len())
            .map(|i| s.edge_name(i))
            .collect::<Vec<_>>()
    };
    assert!(names(&solid).contains(&"branch/side & main/side".to_string()));
    let (other, _) = measured("tee", &[9.0, 55.0, 4.0, 30.0, 25.0, 30.0]).unwrap();
    assert_eq!(names(&solid), names(&other), "names survive a rebuild");
}

/// Agreement with a difference of rebuilds, allowing for their rounding noise.
fn matches_slope(got: f64, fd: f64, value: f64, h: f64, what: &str) {
    let allowed = 1e-8 * fd.abs().max(1.0) + 2e-14 * value.abs() / h;
    assert!((got - fd).abs() <= allowed, "{what}: {got} against {fd}");
}

/// Every output and parameter of every supported part, against fourth-order
/// differences of fresh rebuilds.
#[test]
fn gradients_match_rebuilds() {
    let cases: [(&str, &[f64]); 13] = [
        ("slanted_hole", &[40.0, 30.0, 8.0, 3.0, 25.0, 20.0, 15.0]),
        ("tee", &[8.0, 40.0, 5.0, 25.0, 20.0, 0.0]),
        ("tee", &[8.0, 60.0, 5.0, 35.0, 25.0, 45.0]),
        ("hollow_tee", &[8.0, 5.0, 1.5]),
        ("tilted_hole_through_side", &[5.0, 20.0, 38.0]),
        ("two_crossing_holes", &[3.0, 35.0]),
        ("cross_drilled_shaft", &[8.0, 2.0]),
        ("sphere_off_centre_hole", &[12.0, 3.0, 4.0]),
        ("off_axis_ball_end", &[5.0, 6.0, 2.0]),
        ("cone_cross_hole", &[12.0, 6.0, 2.0]),
        ("two_spheres", &[10.0, 8.0, 9.0]),
        ("tilted_boxes", &[8.0, 30.0]),
        ("two_crossing_holes", &[3.5, 20.0]),
    ];
    std::thread::scope(|scope| {
        for (name, values) in cases {
            scope.spawn(move || check_gradients(name, values));
        }
    });
}

fn check_gradients(name: &str, values: &[f64]) {
    let (solid, m) = measured(name, values).unwrap();
    for i in 0..values.len() {
        let h = 1e-3;
        let at = |k: f64| {
            let mut v = values.to_vec();
            v[i] += k * h;
            measured(name, &v).unwrap()
        };
        let near = [at(-2.0), at(-1.0), at(1.0), at(2.0)];
        let slope = |f: &dyn Fn(&(Solid, Measure)) -> f64| {
            let [a, b, c, d] = [0, 1, 2, 3].map(|k| f(&near[k]));
            (a - 8.0 * b + 8.0 * c - d) / (12.0 * h)
        };
        for (o, q) in outputs(&m).iter().enumerate() {
            let fd = slope(&|s| outputs(&s.1)[o].value);
            matches_slope(
                q.gradient[i].unwrap(),
                fd,
                q.value,
                h,
                &format!("{name} output {o} parameter {i}"),
            );
        }
        for v in 0..solid.vertices.len() {
            let rate = solid.vertex_rate(v).unwrap();
            for k in 0..3 {
                let fd = slope(&|s| s.0.vertices[v].p[k]);
                let got = rate[i].unwrap()[k];
                matches_slope(
                    got,
                    fd,
                    solid.vertices[v].p[k],
                    h,
                    &format!("{name} vertex {v} parameter {i}"),
                );
            }
        }
    }
}

#[test]
fn random_slanted_holes_are_right() {
    let mut draw = Draw(1);
    for k in 0..300 {
        let (t, r, tilt) = (
            draw.next(1.0, 20.0),
            draw.next(0.2, 5.0),
            draw.next(-50.0, 50.0),
        );
        // Keep the hole clear of the sides and the drill through both faces.
        let reach = (r + 0.5 * t * tilt.to_radians().tan().abs() * tilt.to_radians().cos())
            / tilt.to_radians().cos();
        let (w, d) = (
            2.0 * reach + draw.next(0.01, 40.0),
            2.0 * r + draw.next(0.01, 40.0),
        );
        let (solid, m) = measured("slanted_hole", &[w, d, t, r, tilt, 0.5 * w, 0.5 * d])
            .unwrap_or_else(|e| panic!("case {k}: {e}"));
        assert_eq!((solid.faces.len(), solid.edges.len()), (7, 14), "case {k}");
        let gone = PI * r * r * t / tilt.to_radians().cos();
        close(
            m.volume.value,
            w * d * t - gone,
            1e-11,
            &format!("case {k}"),
        );
        close(
            m.volume.gradient[3].unwrap(),
            -2.0 * gone / r,
            1e-9,
            &format!("case {k} rate"),
        );
    }
}

#[test]
fn random_tees_are_right() {
    let mut draw = Draw(2);
    for k in 0..300 {
        let big = draw.next(2.0, 20.0);
        let r = big * draw.next(0.05, 0.97);
        let tilt = draw.next(-50.0, 50.0_f64);
        let cos = tilt.to_radians().cos();
        let reach = (big + r) / cos + draw.next(1.0, 20.0);
        let len = 2.0 * reach + 4.0 * big;
        let values = [big, len, r, reach, 0.5 * len, tilt];
        let (solid, m) =
            measured("tee", &values).unwrap_or_else(|e| panic!("case {k} {values:?}: {e}"));
        assert_eq!((solid.faces.len(), solid.edges.len()), (5, 4), "case {k}");
        let exact = PI * (big * big * len + r * r * reach) - saddle(big, r) / cos;
        close(
            m.volume.value,
            exact,
            1e-10,
            &format!("case {k} {values:?}"),
        );
    }
}

/// Approaching tangency the core may refuse, but must not return a wrong shape.
#[test]
fn near_tangent_input_is_right_or_refused() {
    let mut built = 0;
    for k in 1..=12 {
        let gap = 10f64.powi(-k);
        for r in [8.0 - gap, 8.0 + gap] {
            // Pipes of nearly equal radius.
            match measured("tee", &[8.0, 60.0, r, 25.0, 30.0, 0.0]) {
                Ok((_, m)) if r < 8.0 => {
                    let exact = PI * (64.0 * 60.0 + r * r * 25.0) - saddle(8.0, r);
                    close(m.volume.value, exact, 1e-7, &format!("gap {gap}"));
                    built += 1;
                }
                Ok(_) => {}
                Err(Error::Tangent { .. } | Error::Touching { .. }) => {}
                Err(e) => panic!("gap {gap}: {e}"),
            }
        }
        // A hole whose edge almost reaches the side of the plate.
        match measured(
            "slanted_hole",
            &[40.0, 30.0, 8.0, 3.0, 0.0, 20.0, 3.0 + gap],
        ) {
            Ok((_, m)) => {
                close(
                    m.volume.value,
                    9600.0 - 72.0 * PI,
                    1e-10,
                    &format!("wall {gap}"),
                );
                built += 1;
            }
            Err(Error::Tangent { .. } | Error::Touching { .. }) => {}
            Err(e) => panic!("wall {gap}: {e}"),
        }
    }
    assert!(built >= 6, "only {built} built");
}

#[test]
fn tangent_and_invalid_input_is_refused() {
    // A ball resting on a block touches it at one point.
    let slab = block("slab", [10.0.into(), 10.0.into(), 4.0.into()]).unwrap();
    let ball = sphere("ball", 3.0.into()).unwrap();
    let ball = ball.moved(
        [1.0, 0.0, 0.0],
        0.0.into(),
        [5.0.into(), 5.0.into(), 7.0.into()],
    );
    let resting = boolean(&slab, &ball, Op::Union).err();
    assert!(
        matches!(resting, Some(Error::Touching { .. })),
        "{resting:?}"
    );
    // A hole that touches the side of a plate along a line leaves no wall.
    let thin = measured("slanted_hole", &[40.0, 30.0, 8.0, 3.0, 0.0, 20.0, 3.0]).err();
    assert!(matches!(thin, Some(Error::Tangent { .. })), "{thin:?}");
    assert!(measured("tee", &[8.0, 40.0, -5.0, 25.0, 20.0, 0.0]).is_err());
}

#[test]
fn flush_faces_merge() {
    let (solid, m) = measured("l_bracket", &[5.0]).unwrap();
    assert_eq!(
        (solid.faces.len(), solid.edges.len(), solid.vertices.len()),
        (8, 18, 12)
    );
    close(m.volume.value, 6500.0, 1e-13, "bracket");
    close(m.volume.gradient[0].unwrap(), 1200.0, 1e-12, "bracket rate");
    let (solid, m) = measured("boss_on_plate", &[8.0]).unwrap();
    assert_eq!(
        (solid.faces.len(), solid.edges.len(), solid.euler()),
        (8, 14, 2)
    );
    close(m.volume.value, 9600.0 + 14.0 * 64.0 * PI, 1e-13, "boss");
    close(
        m.volume.gradient[0].unwrap(),
        28.0 * 8.0 * PI,
        1e-12,
        "boss rate",
    );
}

/// Raising either of two flush tops changes volume at a different rate than
/// lowering it, so there is no gradient to return.
#[test]
fn rates_that_do_not_exist_are_not_returned() {
    let p = Var::parameters(&[8.0, 8.0, 40.0]);
    let zero = || Var::from(0.0);
    let wide = block("wide", [p[2].clone(), 30.0.into(), p[0].clone()]).unwrap();
    let small = block("small", [20.0.into(), 15.0.into(), p[1].clone()]).unwrap();
    let small = small.moved([1.0, 0.0, 0.0], zero(), [5.0, 5.0, 0.0].map(Var::from));
    let part = boolean(&wide, &small, Op::Union).unwrap();
    let m = part.measure().unwrap();
    close(m.volume.value, 9600.0, 1e-13, "volume");
    assert_eq!(m.volume.gradient[..2], [None, None]);
    close(
        m.volume.gradient[2].unwrap(),
        240.0,
        1e-12,
        "width still has a rate",
    );
    assert!(part
        .kinks
        .iter()
        .any(|k| k.between == ["wide/z-high", "small/z-high"]));
}

/// Order of operations must not matter.
#[test]
fn construction_order_does_not_matter() {
    let p = Var::parameters(&[10.0, 6.0]);
    let step = |k: f64| {
        let k = Var::from(k);
        block(
            "step",
            [
                p[0].clone() * k.clone(),
                20.0.into(),
                p[1].clone() * (Var::from(4.0) - k),
            ],
        )
        .unwrap()
    };
    let join = |a: &Solid, b: &Solid| boolean(a, b, Op::Union).unwrap();
    let one = join(&join(&step(3.0), &step(2.0)), &step(1.0));
    let two = join(&step(1.0), &join(&step(3.0), &step(2.0)));
    let (a, b) = (one.measure().unwrap(), two.measure().unwrap());
    assert_eq!(
        (one.faces.len(), one.edges.len()),
        (two.faces.len(), two.edges.len())
    );
    close(a.volume.value, 7200.0, 1e-13, "stairs");
    for (x, y) in outputs(&a).iter().zip(&outputs(&b)) {
        close(x.value, y.value, 1e-12, "value");
        for (g, h) in x.gradient.iter().zip(&y.gradient) {
            close(g.unwrap(), h.unwrap(), 1e-11, "rate");
        }
    }
}

#[test]
fn results_scale_and_move_with_the_part() {
    let base = [8.0, 60.0, 5.0, 35.0, 25.0, 40.0];
    let (_, one) = measured("tee", &base).unwrap();
    for k in [1e-3, 1e3] {
        let mut v = base.map(|x| x * k);
        v[5] = base[5];
        let (_, m) = measured("tee", &v).unwrap();
        close(
            m.volume.value / k.powi(3) / one.volume.value,
            1.0,
            1e-10,
            "scaled volume",
        );
        close(
            m.area.gradient[2].unwrap() / k / one.area.gradient[2].unwrap(),
            1.0,
            1e-9,
            "scaled area rate",
        );
    }
    let solid = build("tee", &Var::parameters(&base)).unwrap();
    let axis = [0.36, 0.48, 0.8];
    let far = solid.moved(axis, 0.7.into(), [1e3, -2e3, 5e2].map(Var::from));
    far.check().unwrap();
    let m = far.measure().unwrap();
    close(m.volume.value / one.volume.value, 1.0, 1e-9, "moved volume");
    for (a, b) in m.area.gradient.iter().zip(&one.area.gradient) {
        close(a.unwrap(), b.unwrap(), 1e-7, "moved area rate");
    }
}

/// An edge passing close to a sphere's coordinate pole once gave a volume that
/// was wrong by up to 5%, with no error.
#[test]
fn edges_near_a_sphere_pole_are_measured_correctly() {
    for gap in [3e-1, 3e-2, 1e-3, 1e-5, 0.0] {
        let (big, r) = (12.0_f64, 3.0);
        // The drill's wall passes `gap` from the pole of the ball.
        let (solid, m) = measured("sphere_off_centre_hole", &[big, r, r - gap]).unwrap();
        assert_eq!((solid.faces.len(), solid.edges.len()), (2, 2));
        // Height of the ball over each point of the drill's circle.
        let (rings, turns) = (400, 400);
        let mut gone = 0.0;
        for i in 0..rings {
            let rho = r * (i as f64 + 0.5) / rings as f64;
            for k in 0..turns {
                let x = r - gap + rho * (2.0 * PI * k as f64 / turns as f64).cos();
                let y = rho * (2.0 * PI * k as f64 / turns as f64).sin();
                gone += 2.0 * (big * big - x * x - y * y).sqrt() * rho;
            }
        }
        gone *= r / rings as f64 * 2.0 * PI / turns as f64;
        let exact = 4.0 / 3.0 * PI * big.powi(3) - gone;
        close(m.volume.value, exact, 1e-6, &format!("gap {gap}"));
    }
}

#[test]
fn every_branch_is_found() {
    let s = |name: &str, r: f64| cylinder(name, r.into(), 40.0.into()).unwrap();
    let across = s("b", 3.0).moved(
        [0.0, 1.0, 0.0],
        std::f64::consts::FRAC_PI_2.into(),
        [-20.0, 0.0, 20.0].map(Var::from),
    );
    let bounds = Bounds {
        lo: [-25.0, -10.0, 0.0],
        hi: [25.0, 10.0, 40.0],
    };
    let a = &s("a", 8.0).surfaces[0].shape;
    let found = intersect(a, &across.surfaces[0].shape, &bounds, 50.0, 1e-7).unwrap();
    assert_eq!(found.len(), 2);
    assert!(found.iter().all(|c| c.closed));
}

/// A tangent side is an edge between two faces that cannot define a curve.
#[test]
fn tangent_faces_join_at_an_existing_edge() {
    let p = Var::parameters(&[4.0, 14.0]);
    let (r, l) = (p[0].clone(), p[1].clone());
    let place = |s: Solid, by: [Var; 3]| s.moved([1.0, 0.0, 0.0], 0.0.into(), by);
    let two = Var::from(2.0);
    let bar = block("bar", [l.clone(), two * r.clone(), 8.0.into()]).unwrap();
    let bar = place(bar, [0.0.into(), -r.clone(), 0.0.into()]);
    let left = cylinder("left", r.clone(), 8.0.into()).unwrap();
    let right = cylinder("right", r, 8.0.into()).unwrap();
    let right = place(right, [l, 0.0.into(), 0.0.into()]);
    let slot = boolean(&boolean(&bar, &left, Op::Union).unwrap(), &right, Op::Union).unwrap();
    assert_eq!(
        (slot.faces.len(), slot.edges.len(), slot.euler()),
        (6, 12, 2)
    );
    let m = slot.measure().unwrap();
    let (r, l) = (4.0, 14.0);
    close(
        m.volume.value,
        8.0 * (2.0 * r * l + PI * r * r),
        1e-13,
        "volume",
    );
    close(
        m.volume.gradient[0].unwrap(),
        8.0 * (2.0 * l + 2.0 * PI * r),
        1e-12,
        "radius",
    );
    let area = |r: f64, l: f64| 2.0 * (2.0 * r * l + PI * r * r) + 8.0 * (2.0 * l + 2.0 * PI * r);
    close(m.area.value, area(r, l), 1e-13, "area");
    let rate = (area(r + 1.0, l) - area(r - 1.0, l)) / 2.0;
    close(m.area.gradient[0].unwrap(), rate, 1e-11, "area rate");
}

/// Two pipes of equal size, crossing at right angles.
fn crossed(radii: [Var; 2], op: Op) -> Result<Solid> {
    let axis = [0.0, 1.0, 0.0];
    let by = || [0.0.into(), 0.0.into(), (-20.0).into()];
    let [a, b] = radii.map(|r| cylinder("pipe", r, 40.0.into()).unwrap());
    let still = [0.0; 3].map(Var::from);
    let a = a.moved(axis, 0.0.into(), by());
    let b = b
        .moved(axis, 0.0.into(), by())
        .moved(axis, (PI / 2.0).into(), still);
    boolean(&a, &b, op)
}

/// The curves of two equal pipes cross where the pipes are tangent.
#[test]
fn equal_pipes_meet_at_junctions() {
    let r: f64 = 8.0;
    let (tee, m) = measured("equal_tee", &[r]).unwrap();
    assert_eq!((tee.faces.len(), tee.edges.len()), (5, 5));
    let exact = 65.0 * PI * r * r - 8.0 / 3.0 * r.powi(3);
    close(m.volume.value, exact, 1e-13, "tee");
    let p = Var::parameters(&[r]);
    let solid = crossed([p[0].clone(), p[0].clone()], Op::Intersection).unwrap();
    let shape = (solid.faces.len(), solid.edges.len(), solid.vertices.len());
    assert_eq!((shape, solid.euler()), ((4, 4, 2), 2));
    let m = solid.measure().unwrap();
    close(m.volume.value, 16.0 / 3.0 * r.powi(3), 1e-13, "volume");
    close(
        m.volume.gradient[0].unwrap(),
        16.0 * r * r,
        1e-12,
        "volume rate",
    );
    close(m.area.value, 16.0 * r * r, 1e-13, "area");
    close(m.area.gradient[0].unwrap(), 32.0 * r, 1e-11, "area rate");
    for i in 0..2 {
        let rate = solid.vertex_rate(i).unwrap()[0].unwrap();
        close(rate[1], solid.vertices[i].p[1] / r, 1e-9, "junction rate");
    }

    let p = [p[0].clone(), p[0].clone()];
    let union = crossed(p.clone(), Op::Union).unwrap();
    assert_eq!((union.faces.len(), union.edges.len()), (8, 8));
    let both = 80.0 * PI * r * r - 16.0 / 3.0 * r.powi(3);
    close(union.measure().unwrap().volume.value, both, 1e-13, "union");
    // What is left of one pipe is two parts that touch at two points.
    let left = crossed(p, Op::Difference).err();
    assert!(matches!(left, Some(Error::Touching { .. })), "{left:?}");
}

/// Growing one of two equal pipes reconnects the edges. Volume still has a rate.
#[test]
fn parting_a_junction_leaves_area_without_a_rate() {
    let p = Var::parameters(&[8.0, 8.0]);
    let solid = crossed([p[0].clone(), p[1].clone()], Op::Intersection).unwrap();
    let m = solid.measure().unwrap();
    for i in 0..2 {
        close(m.volume.gradient[i].unwrap(), 512.0, 1e-12, "volume rate");
        assert_eq!(m.area.gradient[i], None);
        assert_eq!(solid.vertex_rate(0).unwrap()[i], None);
    }
}

/// A 40 by 30 block with a wavy bicubic top, `a` high.
fn wavy(h: &Var, a: &Var) -> Solid {
    let heights: Vec<Var> = (0..30)
        .map(|k| {
            let (i, j) = ((k % 6) as f64, (k / 6) as f64);
            let wave = (1.3 * i + 0.4).sin() * (0.9 * j - 0.3).cos();
            h.clone() + a.clone() * Var::from(wave)
        })
        .collect();
    terrain("top", [40.0.into(), 30.0.into()], [3, 3], [6, 5], &heights).unwrap()
}

/// Freeform faces, alone, cut by a cylinder and cut by each other.
#[test]
fn freeform_blocks_are_right() {
    let p = Var::parameters(&[12.0, 3.0, 4.0]);
    let rod = |by: [f64; 3]| {
        let rod = cylinder("rod", p[2].clone(), 30.0.into()).unwrap();
        rod.moved([1.0, 0.0, 0.0], 0.0.into(), by.map(Var::from))
    };
    let block = wavy(&p[0], &p[1]);
    let m = block.measure().unwrap();
    // From integrating the polynomial top exactly.
    close(m.volume.value, 14393.19245459741, 1e-14, "volume");
    close(m.centroid[2].value, 6.0316178203964474, 1e-13, "centroid");
    close(m.volume.gradient[0].unwrap(), 1200.0, 1e-13, "volume rate");

    let hole = boolean(&block, &rod([20.0, 14.0, -5.0]), Op::Difference).unwrap();
    let shape = (hole.faces.len(), hole.edges.len(), hole.euler());
    assert_eq!(shape, (7, 14, 0));
    let m = hole.measure().unwrap();
    let left = 1200.0 - 16.0 * PI;
    close(m.volume.gradient[0].unwrap(), left, 1e-12, "hole rate");
    let boss = boolean(&block, &rod([20.0, 14.0, 5.0]), Op::Union).unwrap();
    assert_eq!((boss.faces.len(), boss.edges.len()), (8, 14));
    // The boss fills the hole and reaches a height of 35.
    let both = m.volume.value + 35.0 * 16.0 * PI;
    close(boss.measure().unwrap().volume.value, both, 1e-12, "boss");

    let still = [0.0; 3].map(Var::from);
    let z = [0.0, 0.0, 1.0];
    let lid = wavy(&p[0], &p[1])
        .moved(z, 0.0.into(), [(-20.0).into(), (-15.0).into(), 0.0.into()])
        .moved(z, (PI / 2.0).into(), still)
        .moved(z, 0.0.into(), [20.0.into(), 15.0.into(), 0.7.into()]);
    let volume = |op| {
        let solid = boolean(&block, &lid, op).unwrap();
        solid.measure().unwrap().volume.value
    };
    let sum = 2.0 * block.measure().unwrap().volume.value;
    let parts = volume(Op::Union) + volume(Op::Intersection);
    close(parts, sum, 1e-12, "union and intersection");
}
