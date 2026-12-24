//! Whole-part checks against closed forms, the core's own rebuilds and known
//! refusals. Open CASCADE comparisons live in `validation/occt/gate.py`.

mod common;

use common::{build, leaning, rim_of_leaning, slot, wavy};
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

/// Agreement with a difference of rebuilds. `noise` is the share by which values of rebuilds may be off.
fn matches_within(noise: f64, got: f64, fd: f64, value: f64, h: f64, what: &str) {
    let allowed = 1e-8 * fd.abs().max(1.0) + noise * value.abs() / h;
    assert!((got - fd).abs() <= allowed, "{what}: {got} against {fd}");
}

/// Every output and parameter of every supported part, against fourth-order
/// differences of fresh rebuilds.
#[test]
fn gradients_match_rebuilds() {
    let cases: [(&str, &[f64]); 25] = [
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
        ("drilled_rounded_brick", &[30.0, 4.0, 1.5]),
        ("rounded_wedge", &[20.0, 5.0, 1.0]),
        ("leaning_rounded_top", &[4.0, 6.0, 2.0]),
        ("drilled_before_round", &[7.0, 4.0, 4.5]),
        ("drilled_before_bevel", &[7.0, 4.0, 4.5]),
        ("leaning_rounded_top", &[-5.0, 3.0, 1.5]),
        ("leaning_beveled_top", &[4.0, -6.0, 2.0]),
        ("mitred_brick", &[30.0, 2.0]),
        ("rounded_slanted_rim", &[30.0, 4.0, 1.0]),
        ("rounded_tee", &[8.0, 1.0]),
        ("rounded_wavy_rim", &[12.0, 3.0, 4.0, 1.0]),
        ("rounded_tray", &[30.0, 4.0, 1.0]),
    ];
    std::thread::scope(|scope| {
        for (name, values) in cases {
            scope.spawn(move || check_gradients(name, values));
        }
    });
}

fn check_gradients(name: &str, values: &[f64]) {
    check_gradients_within(name, values, 1e-3, 2e-14);
}

/// `step` is shorter for parameters below one.
fn check_gradients_within(name: &str, values: &[f64], step: f64, noise: f64) {
    let (solid, m) = measured(name, values).unwrap();
    for i in 0..values.len() {
        let h = match values[i].abs() {
            0.0 => step,
            v => step * v.min(1.0),
        };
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
            let got = q.gradient[i].unwrap_or_else(|| {
                panic!(
                    "{name} {values:?} output {o} has no rate: {:?}",
                    solid.kinks
                )
            });
            matches_within(
                noise,
                got,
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
                let got = rate[i].unwrap_or_else(|| {
                    panic!("{name} vertex {v} has no rate {i}: {:?}", solid.kinks)
                })[k];
                matches_within(
                    noise,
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
fn invalid_input_is_refused() {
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

/// A bore whose rim passes the wall of its block by a little. The rim then
/// leaves the region of interest between two of its traced points, or not,
/// depending on where they fall.
#[test]
fn rims_that_just_leave_the_part_are_whole() {
    let mut draw = Draw(11);
    for _ in 0..80 {
        let (r, deep) = (draw.next(1.0, 3.0), draw.next(0.025, 0.055));
        let y = draw.next(4.0, 11.0);
        let stock = block("a", [18.0, 15.0, 15.0].map(Var::from)).unwrap();
        let tool = cylinder("b", r.into(), 20.0.into()).unwrap();
        let axis = [0.0, 0.0, 1.0];
        let by = [18.0 + deep - r, y, -2.0].map(Var::from);
        let tool = tool.moved(axis, draw.next(0.0, 6.0).into(), by);
        let out = boolean(&stock, &tool, Op::Difference).unwrap();
        out.check().unwrap();
        // The circle without the segment outside the wall.
        let half = (1.0 - deep / r).acos();
        let area = r * r * (PI - half + half.sin() * half.cos());
        let volume = out.measure().unwrap().volume.value;
        close(volume, 15.0 * (18.0 * 15.0 - area), 1e-10, "volume");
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
    let left = crossed(p, Op::Difference).unwrap();
    let one = 40.0 * PI * r * r - 16.0 / 3.0 * r.powi(3);
    close(left.measure().unwrap().volume.value, one, 1e-13, "rest");
}

/// Growing one of two equal pipes reconnects the edges. Volume and area still have
/// a rate, as one face takes over from the other, and only the corner has none.
#[test]
fn parting_a_junction_leaves_the_corner_without_a_rate() {
    let p = Var::parameters(&[8.0, 8.0]);
    let solid = crossed([p[0].clone(), p[1].clone()], Op::Intersection).unwrap();
    let m = solid.measure().unwrap();
    for i in 0..2 {
        close(m.volume.gradient[i].unwrap(), 512.0, 1e-12, "volume rate");
        close(m.area.gradient[i].unwrap(), 128.0, 1e-12, "area rate");
        assert_eq!(solid.vertex_rate(0).unwrap()[i], None);
    }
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

fn line(x: &Var, y: &Var) -> Side {
    Side {
        start: [x.clone(), y.clone()],
        arc: None,
        spline: None,
    }
}
fn arc(x: &Var, y: &Var, cx: &Var, cy: &Var) -> Side {
    Side {
        arc: Some(([cx.clone(), cy.clone()], true)),
        ..line(x, y)
    }
}

/// Straight sides run smoothly into arcs, and a slot is cut through a prism.
#[test]
fn smooth_profiles_extrude_and_cut() {
    let values = [12.0, 4.0, 9.0];
    let p = Var::parameters(&values);
    let bar = extrude(
        "bar",
        &Frame::ground(),
        &[slot(&p[0], &p[1])],
        &[0.0.into(), 0.0.into(), p[2].clone()],
    )
    .unwrap();
    assert_eq!((bar.faces.len(), bar.edges.len(), bar.euler()), (6, 12, 2));
    let m = bar.measure().unwrap();
    let (l, r, h) = (12.0, 4.0, 9.0);
    let area = 4.0 * l * r + PI * r * r;
    close(m.volume.value, area * h, 1e-13, "volume");
    let exact = [4.0 * r * h, (4.0 * l + 2.0 * PI * r) * h, area];
    for (g, e) in m.volume.gradient.iter().zip(exact) {
        close(g.unwrap(), e, 1e-12, "volume rate");
    }
    let skin = 2.0 * area + (4.0 * l + 2.0 * PI * r) * h;
    close(m.area.value, skin, 1e-13, "area");
    let exact = [8.0 * r + 4.0 * h, 8.0 * l + 4.0 * PI * r + 2.0 * PI * h];
    for (g, e) in m.area.gradient.iter().zip(exact) {
        close(g.unwrap(), e, 1e-12, "area rate");
    }

    let plate = block("plate", [40.0.into(), 30.0.into(), 5.0.into()]).unwrap();
    let tool = bar.moved(
        [0.0, 0.0, 1.0],
        0.4.into(),
        [20.0.into(), 15.0.into(), (-1.0).into()],
    );
    let cut = boolean(&plate, &tool, Op::Difference).unwrap();
    assert_eq!((cut.faces.len(), cut.euler()), (10, 0));
    let m = cut.measure().unwrap();
    close(m.volume.value, 6000.0 - 5.0 * area, 1e-13, "cut volume");
    close(m.volume.gradient[2].unwrap(), 0.0, 1e-12, "depth rate");
    for i in 0..cut.vertices.len() {
        cut.vertex_rate(i).unwrap();
    }
    // One side of the plate runs along the slot's straight side.
    let half = bar.moved(
        [0.0, 0.0, 1.0],
        0.0.into(),
        [20.0.into(), 26.0.into(), (-1.0).into()],
    );
    let flush = boolean(&plate, &half, Op::Difference).unwrap();
    let flush = flush.measure().unwrap().volume.value;
    close(flush, 6000.0 - 5.0 * area, 1e-13, "flush slot");
}

/// Holes, a leaning extrusion, and profiles that must be refused.
#[test]
fn profiles_with_holes_and_refusals() {
    let p = Var::parameters(&[20.0, 2.0, 6.0, 3.0]);
    let c = |v: f64| Var::from(v);
    let corners = |a: &Var| {
        [
            [c(0.0), c(0.0)],
            [a.clone(), c(0.0)],
            [a.clone(), c(10.0)],
            [c(0.0), c(10.0)],
        ]
    };
    let round = vec![arc(&(c(6.0) + p[1].clone()), &c(5.0), &c(6.0), &c(5.0))];
    let square = polygon(&[
        [c(12.0), c(4.0)],
        [c(15.0), c(4.0)],
        [c(15.0), c(7.0)],
        [c(12.0), c(7.0)],
    ]);
    let up = [c(0.0), c(0.0), p[2].clone()];
    let rings = [polygon(&corners(&p[0])), round.clone(), square.clone()];
    let part = extrude("plate", &Frame::ground(), &rings, &up).unwrap();
    assert_eq!((part.faces.len(), part.euler()), (11, -2));
    let m = part.measure().unwrap();
    close(m.volume.value, 6.0 * (191.0 - 4.0 * PI), 1e-13, "volume");
    close(
        m.volume.gradient[1].unwrap(),
        -24.0 * PI,
        1e-12,
        "hole rate",
    );

    let lean = [p[3].clone(), c(0.0), -p[2].clone()];
    let part = extrude("lean", &Frame::ground(), &rings[..1], &lean).unwrap();
    let m = part.measure().unwrap();
    close(m.volume.value, 1200.0, 1e-13, "leaning volume");
    close(m.centroid[0].value, 11.5, 1e-13, "leaning centroid");
    close(m.centroid[0].gradient[3].unwrap(), 0.5, 1e-12, "lean rate");
    close(m.centroid[2].value, -3.0, 1e-13, "leaning height");

    let bad = |rings: &[Vec<Side>]| extrude("bad", &Frame::ground(), rings, &up).is_err();
    let mut crossed = corners(&p[0]);
    crossed.swap(0, 1);
    assert!(bad(&[polygon(&crossed)]));
    assert!(bad(&[polygon(&corners(&p[0])[..2])]));
    assert!(bad(&[square.clone(), round.clone()]));
    assert!(bad(&[rings[0].clone(), round.clone(), round]));
}

/// The second moments of a turned box and their rates.
#[test]
fn second_moments_are_right() {
    let p = Var::parameters(&[6.0, 4.0, 3.0, 0.3]);
    let far = [500.0.into(), (-300.0).into(), 20.0.into()];
    let part = block("box", [p[0].clone(), p[1].clone(), p[2].clone()]).unwrap();
    let m = part
        .moved([0.0, 0.0, 1.0], p[3].clone(), far)
        .measure()
        .unwrap();
    let (xx, yy) = (72.0 * 36.0 / 12.0, 72.0 * 16.0 / 12.0);
    let (s, c) = 0.3_f64.sin_cos();
    close(m.spread[0].value, xx * c * c + yy * s * s, 1e-12, "xx");
    close(m.spread[2].value, 72.0 * 9.0 / 12.0, 1e-12, "zz");
    close(m.spread[3].value, (xx - yy) * s * c, 1e-12, "xy");
    close(m.spread[4].value, 0.0, 1e-10, "xz");
    let turn = m.spread[3].gradient[3].unwrap();
    close(turn, (xx - yy) * (c * c - s * s), 1e-11, "xy as it turns");
    close(
        m.spread[2].gradient[2].unwrap(),
        54.0,
        1e-11,
        "zz as it grows",
    );
}

/// Mirroring and scaling keep a part whole and change it as they should.
#[test]
fn placements_keep_parts_whole() {
    let p = Var::parameters(&[1.3, 0.2]);
    let flip = Placement::mirror(
        &[p[1].clone(), 0.0.into(), 0.0.into()],
        &[1.0.into(), 0.0.into(), 0.0.into()],
    );
    let grow = Placement {
        scale: p[0].clone(),
        ..Placement::rotation(
            &[0.0, 0.0, 1.0].map(Var::from),
            &0.7.into(),
            [0.0; 3].map(Var::from),
        )
    };
    let parts: [(&str, &[f64]); 3] = [
        ("tee", &[8.0, 40.0, 5.0, 25.0, 20.0, 10.0]),
        ("wavy_block_with_hole", &[12.0, 3.0, 4.0]),
        ("off_axis_ball_end", &[6.0, 9.0, 2.0]),
    ];
    for (name, values) in parts {
        let fixed: Vec<Var> = values.iter().map(|v| (*v).into()).collect();
        let part = build(name, &fixed).unwrap();
        let before = part.measure().unwrap();
        let mirrored = part.placed(&flip);
        mirrored.check().unwrap();
        let m = mirrored.measure().unwrap();
        close(
            m.volume.value,
            before.volume.value,
            1e-12,
            "mirrored volume",
        );
        let x = 0.4 - before.centroid[0].value;
        close(m.centroid[0].value, x, 1e-12, "mirrored centroid");
        close(
            m.centroid[0].gradient[1].unwrap(),
            2.0,
            1e-11,
            "mirror rate",
        );
        let again = mirrored.placed(&grow);
        again.check().unwrap();
        let m = again.measure().unwrap();
        close(
            m.volume.value,
            before.volume.value * 1.3f64.powi(3),
            1e-12,
            "scaled volume",
        );
        let rate = before.volume.value * 3.0 * 1.3 * 1.3;
        close(m.volume.gradient[0].unwrap(), rate, 1e-11, "scale rate");
        again.mesh(24).unwrap();
        // A mirrored part can be cut like any other.
        let ball = sphere("cut", 3.0.into()).unwrap();
        let by = again.vertices.first().map_or([0.0; 3], |v| v.p);
        if by != [0.0; 3] {
            let ball = ball.moved([1.0, 0.0, 0.0], 0.0.into(), by.map(Var::from));
            let cut = boolean(&again, &ball, Op::Difference).unwrap();
            let common = boolean(&again, &ball, Op::Intersection).unwrap();
            let sum = cut.measure().unwrap().volume.value + common.measure().unwrap().volume.value;
            close(sum, m.volume.value, 1e-12, "cut and common");
        }
    }
}

#[test]
fn finished_boxes_match_their_closed_forms() {
    let (w, d, h) = (30.0, 20.0, 12.0);
    let check = |name: &str, r: f64, volume: f64, rate: f64, area: f64| {
        let m = measured(name, &[w, r]).unwrap().1;
        close(m.volume.value, volume, 1e-13, name);
        close(m.volume.gradient[1].unwrap(), rate, 1e-12, name);
        close(m.area.value, area, 1e-13, name);
    };
    for r in [0.01, 1.0, 5.9] {
        // A smaller box, and everything within r of it.
        let [a, b, c] = [w, d, h].map(|x| x - 2.0 * r);
        let (sides, edges) = (2.0 * (a * b + b * c + c * a), a + b + c);
        let volume = a * b * c + sides * r + PI * r * r * edges + 4.0 / 3.0 * PI * r.powi(3);
        // What is missing is four edges each way and eight corners.
        let rate = -(4.0 - PI) * (2.0 * r * (w + d + h) - 18.0 * r * r) - (24.0 - 4.0 * PI) * r * r;
        let area = sides + 2.0 * PI * r * edges + 4.0 * PI * r * r;
        check("rounded_brick", r, volume, rate, area);
    }
    let wall = 1.5;
    let inner = |t: f64| (w - 2.0 * t) * (d - 2.0 * t) * (h - t);
    let rate = 2.0 * (d - 2.0 * wall) * (h - wall)
        + 2.0 * (w - 2.0 * wall) * (h - wall)
        + (w - 2.0 * wall) * (d - 2.0 * wall);
    let sides = 2.0 * (w * d + d * h + h * w) + 2.0 * (w + d - 4.0 * wall) * (h - wall);
    check("open_box", wall, w * d * h - inner(wall), rate, sides);
}

#[test]
fn blends_that_do_not_fit_are_refused() {
    let brick = |r: f64| measured("rounded_brick", &[30.0, r]).map(|_| ());
    brick(5.99).unwrap();
    for r in [6.0, 6.01, 40.0, 0.0, -1.0, f64::NAN] {
        assert!(brick(r).is_err(), "radius {r}");
    }
    let tray = |t: f64| measured("rounded_tray", &[30.0, 4.0, t]).map(|_| ());
    tray(1.0).unwrap();
    assert!(tray(0.0).is_err());
    // The hollow loses its rounded edges below, and keeps those at its sides. Walls that
    // meet leave none.
    let volume = |t: f64| {
        let part = measured("rounded_tray", &[30.0, 4.0, t]).unwrap().1;
        part.volume.value
    };
    let hollow = |t: f64| {
        let [w, d, r] = [30.0 - 2.0 * t, 20.0 - 2.0 * t, 4.0 - t];
        (w * d - (4.0 - PI) * r * r) * (12.0 - t)
    };
    let whole = volume(11.0);
    for t in [1.6, 1.61, 2.0, 3.0] {
        close(whole - volume(t), hollow(t), 1e-10, &format!("wall {t}"));
    }
}

/// Volume that a fillet of radius `r` takes off a flat end of a torus.
///
/// The ball's centre is `r` from the flat and from the tube, so it is known for
/// every place around the tube, and with it the three surfaces that enclose the
/// lost piece: flat, tube and fillet.
fn lost_at_torus_end(ring: f64, tube: f64, r: f64) -> f64 {
    let point = |face: usize, f: f64, w: f64| -> [f64; 3] {
        let far = ring + (tube - r) * f.cos();
        let (x, z) = ((far * far - r * r).sqrt(), (tube - r) * f.sin());
        let turn = (r / far).asin();
        match face {
            0 => {
                let rim = [ring + tube * f.cos(), tube * f.sin()];
                [x + w * (rim[0] - x), 0.0, z + w * (rim[1] - z)]
            }
            1 => {
                let far = ring + tube * f.cos();
                let (s, c) = (w * turn).sin_cos();
                [far * c, far * s, tube * f.sin()]
            }
            _ => {
                let n = [f.cos() * turn.cos(), f.cos() * turn.sin(), f.sin()];
                // The other end of the arc points along -y.
                let whole = (-n[1]).acos();
                let a = ((1.0 - w) * whole).sin() / whole.sin();
                let b = (w * whole).sin() / whole.sin();
                [x + r * b * n[0], r + r * (b * n[1] - a), z + r * b * n[2]]
            }
        }
    };
    let slope = |g: &dyn Fn(f64) -> [f64; 3]| -> [f64; 3] {
        let h = 1e-3;
        let [a, b, c, d] = [-2.0, -1.0, 1.0, 2.0].map(|k| g(k * h));
        std::array::from_fn(|i| (a[i] - 8.0 * b[i] + 8.0 * c[i] - d[i]) / (12.0 * h))
    };
    let (around, across) = (200, 60);
    let mut sum = 0.0;
    for (face, sign) in [1.0, 1.0, -1.0].into_iter().enumerate() {
        for i in 0..around {
            let f = 2.0 * PI * i as f64 / around as f64;
            for j in 0..=across {
                let w = j as f64 / across as f64;
                let share = match j {
                    _ if j == 0 || j == across => 1.0,
                    _ if j % 2 == 1 => 4.0,
                    _ => 2.0,
                };
                let mut p = point(face, f, w);
                p[0] -= ring;
                let a = slope(&|t| point(face, f + t, w));
                let b = slope(&|t| point(face, f, w + t));
                let flux = p[0] * (a[1] * b[2] - a[2] * b[1])
                    + p[1] * (a[2] * b[0] - a[0] * b[2])
                    + p[2] * (a[0] * b[1] - a[1] * b[0]);
                sum += sign * share * flux;
            }
        }
    }
    (sum * 2.0 * PI / (9 * around * across) as f64).abs()
}

/// Rounding or hollowing a part moves its edges, and the coordinates of rings
/// and balls then turn away from them. Faces must be understood in the new ones.
#[test]
fn rounded_torus_ends_match_an_independent_integral() {
    // The part of Open CASCADE's own test `blend/simple/J3`.
    close(lost_at_torus_end(200.0, 50.0, 10.0), 6397.2728, 1e-7, "J3");
    let mut draw = Draw(11);
    let mut parts = vec![[200.0, 50.0, 270.0, 10.0], [200.0, 50.0, 90.0, 10.0]];
    for _ in 0..8 {
        let ring = draw.next(20.0, 40.0);
        let tube = ring * draw.next(0.1, 0.7);
        parts.push([
            ring,
            tube,
            draw.next(60.0, 330.0),
            tube * draw.next(0.03, 0.4),
        ]);
    }
    for v in parts {
        let whole = |v: &[f64; 4]| PI * v[1] * v[1] * v[0] * v[2].to_radians();
        for (name, ends) in [("rounded_torus_end", 1.0), ("rounded_torus_ends", 2.0)] {
            let what = format!("{name} {v:?}");
            let volume = |v: &[f64; 4]| whole(v) - ends * lost_at_torus_end(v[0], v[1], v[3]);
            let m = measured(name, &v).expect(&what).1;
            close(m.volume.value, volume(&v), 1e-8, &what);
            for i in 0..4 {
                let h = 1e-3 * v[i];
                let at = |k: f64| {
                    let mut w = v;
                    w[i] += k * h;
                    volume(&w)
                };
                let slope = (at(-2.0) - 8.0 * at(-1.0) + 8.0 * at(1.0) - at(2.0)) / (12.0 * h);
                let got = m.volume.gradient[i].unwrap();
                let scale = m.volume.value / v[i];
                let off = (got - slope).abs() / scale;
                assert!(off < 1e-7, "{what} rate {i}: {got} against {slope}");
            }
        }
    }
}

#[test]
fn hollow_torus_parts_match_their_closed_forms() {
    let mut draw = Draw(12);
    // Close to half a turn is where some of these once came out wrong.
    let mut parts = vec![[25.08, 6.37, 179.4, 3.34], [28.23, 9.3, 181.5, 4.23]];
    for _ in 0..24 {
        let ring = draw.next(20.0, 40.0);
        let tube = ring * draw.next(0.1, 0.6);
        parts.push([
            ring,
            tube,
            draw.next(60.0, 330.0),
            tube * draw.next(0.05, 0.4),
        ]);
    }
    for v in parts {
        let [ring, tube, angle, wall] = v;
        let (turn, inner) = (angle.to_radians(), tube - wall);
        let pipe = PI * (tube * tube - inner * inner) * ring * turn;
        let m = measured("torus_pipe", &v).unwrap().1;
        close(m.volume.value, pipe, 1e-10, &format!("pipe {v:?}"));
        // The hollow ends at the wall's thickness from each flat.
        let (around, out) = (100, 100);
        let mut hollow = 0.0;
        for i in 0..=out {
            let share = [2.0, 4.0][i % 2] - (i == 0 || i == out) as u8 as f64;
            let q = inner * i as f64 / out as f64;
            for j in 0..around {
                let far = ring + q * (2.0 * PI * j as f64 / around as f64).cos();
                hollow += share * q * far * (turn - 2.0 * (wall / far).asin());
            }
        }
        hollow *= inner * 2.0 * PI / (3 * out * around) as f64;
        let volume = PI * tube * tube * ring * turn - hollow;
        let m = measured("hollow_torus_part", &v).unwrap().1;
        close(m.volume.value, volume, 1e-8, &format!("hollow {v:?}"));
    }
}

#[test]
fn finished_cut_balls_do_not_depend_on_their_tilt() {
    let mut draw = Draw(13);
    // Two of these once lost or gained most of the ball.
    let mut parts = vec![
        [10.62, -6.42, 0.9, 0.28, 1.0],
        [14.16, -9.85, 0.4, 0.31, 2.0],
    ];
    for _ in 0..80 {
        let ball = draw.next(10.0, 15.0);
        parts.push([
            ball,
            ball * draw.next(-0.75, 0.8),
            ball * draw.next(0.02, 0.1),
            draw.next(0.0, PI),
            draw.next(0.0, 2.0 * PI),
        ]);
    }
    for v in parts {
        let [ball, h, r, ..] = v;
        // A ball below a height.
        let below = |a: f64, z: f64| PI * (a * a * z - z.powi(3) / 3.0 + 2.0 / 3.0 * a.powi(3));
        let what = format!("{v:?}");
        let hollow = below(ball, h) - below(ball - r, h - r);
        let m = measured("hollow_cut_ball", &v).unwrap().1;
        close(m.volume.value, hollow, 1e-10, &what);
        // The fillet is part of a ring, from its contact with the ball upwards.
        let far = ((ball - r).powi(2) - (h - r).powi(2)).sqrt();
        let (start, end) = (((h - r) / (ball - r)).asin(), PI / 2.0);
        let steps = 400;
        let mut fillet = 0.0;
        for i in 0..=steps {
            let share = [2.0, 4.0][i % 2] - (i == 0 || i == steps) as u8 as f64;
            let c = (start + (end - start) * i as f64 / steps as f64).cos();
            fillet += share * PI * (far + r * c).powi(2) * r * c;
        }
        fillet *= (end - start) / (3 * steps) as f64;
        let volume = below(ball, (h - r) * ball / (ball - r)) + fillet;
        let m = measured("rounded_cut_ball", &v).unwrap().1;
        close(m.volume.value, volume, 1e-9, &what);
    }
}

/// Simpson's rule.
fn integral(from: f64, to: f64, f: impl Fn(f64) -> f64) -> f64 {
    let n = 2000;
    let at = |i: usize| f(from + (to - from) * i as f64 / n as f64);
    let share = |i: usize| [2.0, 4.0][i % 2] - (i == 0 || i == n) as u8 as f64;
    (0..=n).map(|i| share(i) * at(i)).sum::<f64>() * (to - from) / (3 * n) as f64
}

/// Volume and area by closed forms, and rates against building again.
#[test]
fn solids_that_touch_themselves_are_right() {
    let r: f64 = 1.3;
    let ball = 4.0 / 3.0 * PI * r.powi(3);
    let parts = [
        (
            "post_in_bar",
            20.0 * r + 2.0 * PI * r * r,
            44.0 * r + 20.0 + 4.0 * PI * r,
        ),
        ("resting_ball", 400.0 + ball, 360.0 + 4.0 * PI * r * r),
        ("corner_boxes", 2.0 * r.powi(3), 12.0 * r * r),
    ];
    for (name, volume, area) in parts {
        let m = measured(name, &[r]).unwrap().1;
        close(m.volume.value, volume, 1e-13, name);
        close(m.area.value, area, 1e-13, name);
        check_gradients(name, &[r]);
    }
    check_gradients("cut_equal_pipes", &[8.0]);
    // Alone, one radius opens or closes the two points where the halves touch.
    // The area then changes like h log h, so it has no rate.
    let pipes = Var::parameters(&[8.0, 8.0]);
    let halves = crossed([pipes[0].clone(), pipes[1].clone()], Op::Difference).unwrap();
    let m = halves.measure().unwrap();
    assert!(m.volume.gradient.iter().all(Option::is_some));
    assert!(m.area.gradient.iter().all(Option::is_none));
    // So it is where an edge of a bar touches the inside of a ring.
    let m = measured("bar_in_ring", &[1.0]).unwrap().1;
    assert!(m.volume.gradient[0].is_some());
    assert_eq!(m.area.gradient[0], None);
}

/// A hole that touches the side of a plate along a line.
#[test]
fn a_hole_can_touch_the_side() {
    let (r, t) = (3.0, 8.0);
    let (_, m) = measured("slanted_hole", &[40.0, 30.0, t, r, 0.0, 20.0, r]).unwrap();
    close(m.volume.value, 1200.0 * t - PI * r * r * t, 1e-13, "volume");
    let area = 2400.0 + 140.0 * t + 2.0 * PI * r * (t - r);
    close(m.area.value, area, 1e-13, "area");
    // Moved in by dy it takes off all of itself. Moved out it cuts the side.
    // The missing part grows like dy^1.5, so volume has a rate and area none.
    let y = 6;
    close(m.volume.gradient[y].unwrap(), 0.0, 1e-9, "volume rate");
    assert_eq!(m.area.gradient[y], None);
}

/// The rim of the hole touches the wall twice. Both points count.
#[test]
fn a_blind_hole_can_end_at_the_wall() {
    let (r, q): (f64, f64) = (5.0, 1.5);
    let hole = PI * q * q * (r * r - q * q).sqrt()
        + integral(0.0, PI, |a| {
            let y = q * a.cos();
            2.0 * (r * r - y * y).sqrt() * (q * a.sin()).powi(2)
        });
    let (_, m) = measured("hole_to_the_wall", &[r, q]).unwrap();
    close(m.volume.value, 16.0 * PI * r * r - hole, 1e-12, "volume");
    check_gradients("hole_to_the_wall", &[r, q]);
}

#[test]
fn an_axis_need_not_have_unit_length() {
    let turned = |axis: [f64; 3]| {
        let s = block("bar", [3.0.into(), 2.0.into(), 1.0.into()]).unwrap();
        s.moved(axis, 0.7.into(), [0.0; 3].map(Var::from))
    };
    let [a, b] = [[0.0, 0.6, 0.8], [0.0, 3.0, 4.0]].map(|x| turned(x).measure().unwrap());
    close(b.volume.value, 6.0, 1e-13, "volume");
    for (a, b) in outputs(&a).iter().zip(&outputs(&b)) {
        close(b.value, a.value, 1e-13, "turned");
    }
}

#[test]
fn sectors_and_their_rounded_edges_are_right() {
    let (r, h, q): (f64, f64, f64) = (10.0, 8.0, 1.5);
    for angle in [80.0, 180.0, 270.0, 330.0] {
        let m = measured("cone_sector", &[r, h, angle]).unwrap().1;
        let whole = PI * r * r * h / 3.0;
        close(m.volume.value, whole * angle / 360.0, 1e-12, "cone sector");
        if angle != 180.0 {
            check_gradients("cone_sector", &[r, h, angle]);
        }
    }
    // The fillet runs past the corner on the axis, up to the other flat.
    let lost = integral(0.0, 1.0, |t| {
        // Finer near the edge, where the section is steep.
        let x = q * t * t;
        let deep = q - (q * q - (q - x) * (q - x)).sqrt();
        deep * (r * r - x * x).sqrt() * 2.0 * q * t
    });
    let v = [r, h, 270.0, q];
    let m = measured("rounded_cylinder_sector", &v).unwrap().1;
    close(m.volume.value, 0.75 * PI * r * r * h - lost, 1e-8, "fillet");
    check_gradients("rounded_cylinder_sector", &v);
    // At the tip of a cone. The loss was found by sampling points and testing
    // whether a ball inside the cone reaches them.
    let v = [200.0, 200.0, 270.0, 10.0];
    let m = measured("rounded_cone_sector", &v).unwrap().1;
    let lost = 2e6 * PI - m.volume.value;
    assert!((lost - 7963.0).abs() < 5.0, "lost {lost}");
    check_gradients("rounded_cone_sector", &[10.0, 20.0, 270.0, 1.0]);
}

#[test]
fn corners_of_mixed_fillets_are_right() {
    // What a fillet takes off per length, and how far its middle is from the edge.
    let off = (1.0 - PI / 4.0, (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI)));
    // The ball of the second fillet turns on the spot around the first.
    let r: f64 = 2.0;
    let corner = r.powi(3) * (1.0 - PI / 6.0);
    let volume = 125.0 - 3.0 * (5.0 - r) * off.0 * r * r - corner;
    let m = measured("twice_rounded_corner", &[r]).unwrap().1;
    close(m.volume.value, volume, 1e-12, "same radius twice");
    check_gradients("twice_rounded_corner", &[r]);

    let (a, b): (f64, f64) = (10.0, 4.0);
    let bend = 0.5 * PI * (a - off.1 * b);
    let volume = 1e5 - off.0 * (a * a * 10.0 + b * b * (2.0 * (100.0 - a) + bend));
    let m = measured("corner_of_two_sizes", &[a, b]).unwrap().1;
    close(m.volume.value, volume, 1e-11, "three edges");
    check_gradients("corner_of_two_sizes", &[a, b]);

    let (a, b): (f64, f64) = (1.0, 0.5);
    // Height below the top as r (1 - cos t), which smooths the ends.
    let left = |r: f64, d: f64| {
        if d < r {
            5.0 - r + (r * r - (r - d).powi(2)).sqrt()
        } else {
            5.0
        }
    };
    let part = |lo: f64, hi: f64| {
        integral(0.0, 1.0, |t| {
            let d = lo + (hi - lo) * t * t;
            left(a, d) * left(b, d) * 2.0 * (hi - lo) * t
        })
    };
    let volume = 100.0 + part(0.0, b) + part(b, a);
    let m = measured("mitre_of_two_sizes", &[a, b]).unwrap().1;
    close(m.volume.value, volume, 1e-7, "two edges");
    check_gradients("mitre_of_two_sizes", &[a, b]);
}

/// A plate drilled one hole at a time is the same as one made with its holes. A
/// cut leaves the edges that it does not come near as they were.
#[test]
fn holes_can_be_cut_one_by_one() {
    let p = Var::parameters(&[60.0, 50.0, 4.0, 1.5]);
    let c = |v: f64| Var::from(v);
    let zero = || c(0.0);
    let outline = polygon(&[
        [zero(), zero()],
        [p[0].clone(), zero()],
        [p[0].clone(), p[1].clone()],
        [zero(), p[1].clone()],
    ]);
    let hole = |x: f64, y: f64| vec![arc(&(c(x) + p[3].clone()), &c(y), &c(x), &c(y))];
    let at: Vec<[f64; 2]> = (0..30)
        .map(|k| [5.0 + 10.0 * (k % 6) as f64, 5.0 + 10.0 * (k / 6) as f64])
        .collect();
    let up = [zero(), zero(), p[2].clone()];
    let mut part = extrude(
        "plate",
        &Frame::ground(),
        std::slice::from_ref(&outline),
        &up,
    )
    .unwrap();
    let mut whole = vec![outline];
    for (k, [x, y]) in at.into_iter().enumerate() {
        whole.push(hole(x, y));
        let below = Frame {
            origin: [zero(), zero(), c(-1.0)],
            ..Frame::ground()
        };
        let through = [zero(), zero(), p[2].clone() + c(2.0)];
        let tool = extrude(&format!("hole{k}"), &below, &[hole(x, y)], &through).unwrap();
        let next = boolean(&part, &tool, Op::Difference).unwrap();
        assert_eq!(next.edges.len(), part.edges.len() + 2);
        for e in &part.edges {
            let kept = |new: &&Edge| std::sync::Arc::ptr_eq(&new.curve, &e.curve);
            assert!(next.edges.iter().any(|new| kept(&new)));
        }
        part = next;
    }
    let whole = extrude("plate", &Frame::ground(), &whole, &up).unwrap();
    // A groove through a row of holes, and a step that takes a corner off.
    let cuts = [
        [[-1.0, 14.0, 2.0], [62.0, 2.0, 3.0]],
        [[42.0, 32.0, 1.0], [20.0, 20.0, 9.0]],
    ];
    let [part, whole] = [part, whole].map(|mut s| {
        for (k, [from, size]) in cuts.into_iter().enumerate() {
            let tool = block(&format!("cut{k}"), size.map(c)).unwrap();
            let tool = tool.moved([0.0, 0.0, 1.0], zero(), from.map(c));
            s = boolean(&s, &tool, Op::Difference).unwrap();
        }
        s
    });
    assert_eq!(part.faces.len(), whole.faces.len());
    assert_eq!(part.euler(), whole.euler());
    let [part, whole] = [part, whole].map(|s| outputs(&s.measure().unwrap()));
    for (a, b) in part.iter().zip(&whole) {
        close(a.value, b.value, 1e-12, "value");
        for (x, y) in a.gradient.iter().zip(&b.gradient) {
            close(x.unwrap(), y.unwrap(), 1e-11, "rate");
        }
    }
}

/// Two blocks almost touch where an edge of one passes the face of the other.
#[test]
fn blocks_that_just_miss_stay_apart() {
    let c = |v: f64| Var::from(v);
    let prism = |name: &str, from: f64, to: f64, corners: [[f64; 2]; 4]| {
        let frame = Frame {
            origin: [c(0.0), c(from), c(0.0)],
            x: [c(1.0), c(0.0), c(0.0)],
            y: [c(0.0), c(0.0), c(1.0)],
        };
        let up = [c(0.0), c(to - from), c(0.0)];
        extrude(name, &frame, &[polygon(&corners.map(|p| p.map(c)))], &up).unwrap()
    };
    let low = prism(
        "low",
        0.0,
        12.0,
        [[-9.0, 35.0], [6.0, 35.0], [4.0, 40.0], [-7.0, 40.0]],
    );
    let high = prism(
        "high",
        -2.0,
        9.0,
        [[-4.0, 44.0], [2.0, 44.0], [4.3, 40.0], [-6.4, 40.26]],
    );
    let [a, b] = [&low, &high].map(|s| s.measure().unwrap().volume.value);
    let both = boolean(&low, &high, Op::Union).unwrap();
    assert_eq!(both.faces.len(), 12);
    close(both.measure().unwrap().volume.value, a + b, 1e-13, "volume");
}

/// Faces, edges and vertices keep their numbers while a cut comes close, so that
/// nothing looks like a change of shape before there is one.
#[test]
fn numbers_do_not_depend_on_how_close_a_cut_is() {
    let c = |v: f64| Var::from(v);
    let zero = || c(0.0);
    let at = |s: Solid, by: [f64; 3]| s.moved([0.0, 0.0, 1.0], zero(), by.map(c));
    let made = |x: f64, y: f64| {
        let mut part = block("plate", [40.0, 30.0, 5.0].map(c)).unwrap();
        // Two rows of posts of one height. Their tops lie on one plane.
        for k in 0..6 {
            let post = block(&format!("post{k}"), [4.0, 4.0, 6.0].map(c)).unwrap();
            let by = [
                4.0 + 14.0 * (k % 3) as f64,
                4.0 + 18.0 * (k / 3) as f64,
                2.0,
            ];
            part = boolean(&part, &at(post, by), Op::Union).unwrap();
        }
        // Two of them touch along an upright edge.
        let twin = block("twin", [4.0, 4.0, 6.0].map(c)).unwrap();
        part = boolean(&part, &at(twin, [8.0, 8.0, 2.0]), Op::Union).unwrap();
        // A slot at an angle, whose box reaches posts that it does not touch.
        let tool = block("tool", [6.0, 0.5, 20.0].map(c)).unwrap();
        let tool = at(tool, [-3.0, -0.25, -5.0]);
        let turn = c(-std::f64::consts::FRAC_PI_4);
        let tool = tool.moved([0.0, 0.0, 1.0], turn, [x, y, 0.0].map(c));
        boolean(&part, &tool, Op::Difference).unwrap()
    };
    let far = made(27.0, 17.0);
    // Beside a corner of one post after another.
    let near = [
        (8.5, 26.5),
        (22.5, 8.5),
        (3.5, 21.5),
        (12.5, 12.5),
        (31.5, 21.5),
    ];
    for (x, y) in near {
        assert_eq!(made(x, y).signature(), far.signature(), "at {x}, {y}");
    }
}

/// Rods that only touch, in an order where a new one meets the corner of another's
/// box. The volume is the sum.
#[test]
fn touching_rods_are_all_kept() {
    let at = [(1, 0), (3, 2), (3, -2), (-3, 2), (3, 0), (1, 2)];
    let [r, h] = [Var::from(1.3), Var::from(4.0)];
    let mut all: Option<Solid> = None;
    for (n, (x, y)) in at.iter().enumerate() {
        let [x, y] = [x, y].map(|v| Var::from(1.3 * *v as f64));
        let rod = cylinder(&format!("rod{n}"), r.clone(), h.clone()).unwrap();
        let rod = rod.moved([0.0, 0.0, 1.0], 0.0.into(), [x, y, 0.0.into()]);
        all = Some(match all {
            None => rod,
            Some(a) => boolean(&a, &rod, Op::Union).unwrap(),
        });
        let volume = all.as_ref().unwrap().measure().unwrap().volume.value;
        let one = PI * 1.3 * 1.3 * 4.0;
        close(volume, (n + 1) as f64 * one, 1e-12, "touching rods");
    }
}

/// Two rods of one radius whose axes are a little apart. Their walls cross at a
/// very small angle, or count as one wall where a loose fit is allowed. Otherwise
/// they are refused or right.
#[test]
fn nearly_equal_rods_unite() {
    for apart in [1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-10] {
        let rod = |name: &str| cylinder(name, 5.0.into(), 8.0.into()).unwrap();
        let shift = [apart.into(), 0.0.into(), 0.0.into()];
        let moved = rod("b").moved([0.0, 0.0, 1.0], 0.0.into(), shift);
        // The crescent that one adds to the other.
        let half = 0.5 * apart;
        let crescent = 2.0 * (25.0 * (half / 5.0_f64).asin() + half * (25.0 - half * half).sqrt());
        for (op, area) in [
            (Op::Union, 25.0 * PI + crescent),
            (Op::Intersection, 25.0 * PI - crescent),
        ] {
            if let Ok(made) = boolean(&rod("a"), &moved, op) {
                assert_eq!(made.fit, 1e-9);
                let v = made.measure().unwrap().volume.value;
                close(v, 8.0 * area, 1e-8, "nearly equal rods, finest fit");
            } else {
                assert!(apart < 1e-4, "{apart}");
            }
            let made = with_fit(5e-6, || boolean(&rod("a"), &moved, op)).unwrap();
            let m = made.measure().unwrap();
            // A fit of f can move a wall by f times the size.
            let slack = (4.0 * made.fit).max(1e-12);
            close(m.volume.value, 8.0 * area, slack, "nearly equal rods");
            assert!(made.fit <= (0.2 * apart).max(1e-9), "{apart}: {}", made.fit);
        }
    }
}

fn turning_back(from: &[Var; 2], center: &[Var; 2]) -> Side {
    Side {
        arc: Some((center.clone(), false)),
        ..line(&from[0], &from[1])
    }
}

/// Drawings are often rounded to six digits, so that a line that runs into an arc
/// crosses it again next to the corner. Such a part is built if that is allowed.
#[test]
fn rounded_drawings_are_built() {
    let slot = |round: f64| {
        let at = |v: f64| Var::from((v / round).round() * round);
        let (x, y) = (at(10.0 / 3.0 * 0.6), at(10.0 / 3.0 * 0.8));
        let [cx, cy] = [at(1.0 / 3.0), at(1.0 / 7.0)];
        let add = |a: &Var, b: &Var| a.clone() + b.clone();
        let far = [at(20.0 * 0.8), at(-20.0 * 0.6)];
        let one = [add(&cx, &x), add(&cy, &y)];
        let two = [add(&one[0], &far[0]), add(&one[1], &far[1])];
        let end = [add(&cx, &far[0]), add(&cy, &far[1])];
        let three = [add(&end[0], &-x.clone()), add(&end[1], &-y.clone())];
        let four = [add(&cx, &-x), add(&cy, &-y)];
        let sides = vec![
            line(&one[0], &one[1]),
            turning_back(&two, &end),
            line(&three[0], &three[1]),
            turning_back(&four, &[cx, cy]),
        ];
        let up = [0.0.into(), 0.0.into(), 2.0.into()];
        extrude("slot", &Frame::ground(), &[sides], &up)
    };
    let r = 10.0_f64 / 3.0;
    let exact = 2.0 * (PI * r * r + 2.0 * r * 20.0);
    for round in [1e-12, 1e-8, 1e-6, 1e-5] {
        let slot = with_fit(5e-6, || slot(round)).unwrap();
        // Used by itself and together with a part that shares its arc.
        let v = slot.measure().unwrap().volume.value;
        close(v, exact, 1e-9 + round, "rounded slot");
        let disc = cylinder("disc", r.into(), 3.0.into()).unwrap();
        let shift = [(1.0 / 3.0).into(), (1.0 / 7.0).into(), 0.0.into()];
        let disc = disc.moved([0.0, 0.0, 1.0], 0.0.into(), shift);
        let both = with_fit(5e-6, || boolean(&slot, &disc, Op::Union)).unwrap();
        let v = both.measure().unwrap().volume.value;
        close(v, exact + PI * r * r, 1e-9 + 2.0 * round, "slot and disc");
        assert!(both.fit <= 5e-6);
    }
}

/// A loose fit has to be allowed, and does not carry over to the next part.
#[test]
fn a_loose_fit_stays_with_its_part() {
    let rod = |x: f64| {
        let shift = [x.into(), 0.0.into(), 0.0.into()];
        let rod = cylinder("rod", 5.0.into(), 8.0.into()).unwrap();
        rod.moved([0.0, 0.0, 1.0], 0.0.into(), shift)
    };
    let two = |x: f64| boolean(&rod(0.0), &rod(x), Op::Union);
    assert!(two(1e-6).is_err());
    let loose = with_fit(1e-6, || two(1e-6)).unwrap();
    assert!(loose.fit > 1e-9 && loose.fit <= 1e-6);
    assert!(two(1e-6).is_err());
    let exact = with_fit(1e-6, || two(3.0)).unwrap();
    assert_eq!(exact.fit, 1e-9);
    let on = boolean(&loose, &rod(3.0), Op::Union).unwrap();
    assert_eq!(on.fit, loose.fit);
    assert_eq!(rod(0.0).fit, 1e-9);
}

/// A round hole that touches the outline exactly at a corner of the outline, at its
/// own start or at its middle.
#[test]
fn a_hole_can_touch_a_corner() {
    let c = |x: f64, y: f64| [Var::from(x), Var::from(y)];
    for turned in [1.0, -1.0] {
        let outline = polygon(&[
            c(turned * 5.0, -5.0),
            c(turned * 5.0, 0.0),
            c(turned * 5.0, 5.0),
            c(turned * -5.0, 5.0),
            c(turned * -5.0, -5.0),
        ]);
        let at = |x: f64| -> Vec<Side> {
            vec![arc(&(x + 2.0).into(), &0.0.into(), &x.into(), &0.0.into())]
        };
        let up = [0.0.into(), 0.0.into(), 2.0.into()];
        let part = extrude("p", &Frame::ground(), &[outline, at(3.0 * turned)], &up).unwrap();
        let v = part.measure().unwrap().volume.value;
        close(v, 2.0 * (100.0 - 4.0 * PI), 1e-12, "hole at a corner");
    }
}

/// A disc and a web that ends in its rim, as two profiles of one sketch. Rounding
/// each number by itself opens slivers between them, and `align` closes those.
#[test]
fn rounded_profiles_of_one_sketch_unite() {
    let (r, far, w) = (10.0_f64 / 3.0, 20.0, 10.0_f64 / 7.0);
    let x = (r * r - w * w).sqrt();
    let web = (far - x) * 2.0 * w - r * r * (w / r).asin() + x * w;
    let exact = 2.0 * (PI * r * r + web);
    for round in [1e-7, 1e-6, 1e-5] {
        let at = |v: f64, by: f64| Var::from(((v + by) / round).round() * round);
        let [cx, cy] = [1.0 / 3.0, 1.0 / 7.0];
        let c = |by: f64| [at(cx, by), at(cy, -by)];
        // The disc is cut in two by a line, so that its corners are rounded too.
        let half = |by: f64, up: f64| {
            let start = [at(cx + up * r, by), at(cy, by)];
            let end = [at(cx - up * r, -by), at(cy, by)];
            vec![
                Side {
                    start,
                    arc: Some((c(by), true)),
                    spline: None,
                },
                line(&end[0], &end[1]),
            ]
        };
        let web = vec![
            line(&at(cx + far, 0.0), &at(cy - w, 0.0)),
            line(&at(cx + far, 0.0), &at(cy + w, 0.0)),
            Side {
                start: [at(cx + x, round), at(cy + w, 0.0)],
                arc: Some((c(round), false)),
                spline: None,
            },
            line(&at(cx + x, 0.0), &at(cy - w, round)),
        ];
        let drawn = [vec![half(0.0, 1.0)], vec![half(round, -1.0)], vec![web]];
        let up = [0.0.into(), 0.0.into(), 2.0.into()];
        let mut whole: Option<Solid> = None;
        for (k, p) in align(&drawn, 5e-6).iter().enumerate() {
            let next = extrude(&format!("p{k}"), &Frame::ground(), p, &up).unwrap();
            whole = Some(match whole {
                None => next,
                Some(all) => boolean(&all, &next, Op::Union).unwrap(),
            });
        }
        let whole = whole.unwrap();
        assert_eq!(whole.fit, 1e-9);
        let v = whole.measure().unwrap().volume.value;
        close(v, exact, 2.0 * round, "disc and web");
    }
    // Exact profiles stay as they are.
    let square = |x: f64| -> Vec<Side> {
        [[x, 0.0], [x + 1.0, 0.0], [x + 1.0, 1.0], [x, 1.0]]
            .map(|p| line(&p[0].into(), &p[1].into()))
            .to_vec()
    };
    let drawn = [vec![square(0.0)], vec![square(1.0)]];
    for (a, b) in align(&drawn, 1e-6).iter().zip(&drawn) {
        for (a, b) in a[0].iter().zip(&b[0]) {
            assert_eq!([a.start[0].v, a.start[1].v], [b.start[0].v, b.start[1].v]);
        }
    }
}

/// Two half plates whose edges are in line but for a very small angle. They share
/// the corner line, and the finest fit takes them as they are.
#[test]
fn walls_almost_in_line_can_share_an_edge() {
    let c = |x: f64, y: f64| [Var::from(x), Var::from(y)];
    let up = [0.0.into(), 0.0.into(), 2.0.into()];
    for tilt in [1e-4, 1e-5, 1e-6, 1e-7] {
        let left = polygon(&[c(-9.0, 0.0), c(0.0, 0.0), c(0.0, 3.0), c(-9.0, 3.0)]);
        let right = polygon(&[c(0.0, 0.0), c(9.0, 9.0 * tilt), c(9.0, 3.0), c(0.0, 3.0)]);
        let [a, b] = [left, right].map(|p| extrude("half", &Frame::ground(), &[p], &up).unwrap());
        let both = boolean(&a, &b, Op::Union).unwrap();
        let v = both.measure().unwrap().volume.value;
        close(v, 2.0 * (54.0 - 40.5 * tilt), 1e-12, "tilted halves");
        assert_eq!((both.fit, both.faces.len()), (1e-9, 7));
    }
}

/// Two circles through a point of each other's rim leave a hole that touches the
/// wall within a hair. The two crossings count as one contact.
#[test]
fn a_hairline_overlap_is_a_contact() {
    let hole = |over: f64| {
        let ring = |r: f64, x: f64| vec![arc(&(x + r).into(), &0.0.into(), &x.into(), &0.0.into())];
        let up = [0.0.into(), 0.0.into(), 2.0.into()];
        let disc = extrude("disc", &Frame::ground(), &[ring(12.0, 0.0)], &up).unwrap();
        let hole = extrude("hole", &Frame::ground(), &[ring(5.0, 7.0 + over)], &up).unwrap();
        with_fit(1e-6, || boolean(&disc, &hole, Op::Difference)).unwrap()
    };
    for over in [0.0, 1e-9, 1e-7, 1e-6, -1e-6] {
        let v = hole(over).measure().unwrap().volume.value;
        close(v, 2.0 * PI * (144.0 - 25.0), 1e-5, "touching hole");
    }
}

/// A profile in the xy plane, turned about the y axis.
fn turned(sides: &[Side], angle: f64) -> Solid {
    let v = |p: [f64; 3]| p.map(Var::from);
    let frame = Frame {
        origin: v([0.0; 3]),
        x: v([1.0, 0.0, 0.0]),
        y: v([0.0, 1.0, 0.0]),
    };
    revolve(
        "part",
        &frame,
        sides,
        &v([0.0; 3]),
        &v([0.0, 1.0, 0.0]),
        &angle.into(),
    )
    .unwrap()
}

/// A ring whose tube reaches past its own axis, with an arc on either side of it. The
/// volume of the turned profile is 2 pi times its first moment.
#[test]
fn arcs_that_pass_their_axis_turn_right() {
    for c in [-4.0, -3.0, -1.0, 0.0, 0.5, 1.0, 3.0, 4.9, 6.0_f64] {
        for h in [2.0_f64, 2.7] {
            let r = 5.0_f64;
            let x = c + (r * r - h * h).sqrt();
            let v = |x: f64| Var::from(x);
            let line = |x, z| Side {
                start: [v(x), v(z)],
                arc: None,
                spline: None,
            };
            let arc = Side {
                start: [v(x), v(-h)],
                arc: Some(([v(c), v(0.0)], true)),
                spline: None,
            };
            if x <= 0.0 {
                continue;
            }
            let sides = [line(0.0, -h), arc, line(x, h), line(0.0, h)];
            let part = turned(&sides, 2.0 * PI);
            let m = part.measure().unwrap();
            // The moment and the length of the arc about the axis, in closed form.
            let t = (h / r).asin();
            let square = |z: f64| {
                c * c * z
                    + 2.0 * c * 0.5 * (z * (r * r - z * z).sqrt() + r * r * (z / r).asin())
                    + r * r * z
                    - z.powi(3) / 3.0
            };
            let volume = PI * (square(h) - square(-h));
            let area = 2.0 * PI * x * x + 2.0 * PI * r * (2.0 * c * t + 2.0 * r * t.sin());
            close(m.volume.value, volume, 1e-12, &format!("volume at {c} {h}"));
            close(m.area.value, area, 1e-12, &format!("area at {c} {h}"));
        }
    }
}

/// A block that stands on a turned part with a ring that bulges out by more than half
/// a turn, and does not touch the ring.
#[test]
fn a_block_joins_a_part_with_a_bulging_ring() {
    let v = |x: f64| Var::from(x);
    let line = |x, y| Side {
        start: [v(x), v(y)],
        arc: None,
        spline: None,
    };
    // The last is part of a ball, and has the ball's lowest or highest point.
    for (x, ccw) in [(4.3, true), (4.3, false), (0.0, true)] {
        let arc = Side {
            start: [v(4.0), v(2.0)],
            arc: Some(([v(x), v(3.0)], ccw)),
            spline: None,
        };
        let sides = [
            line(0.0, 0.0),
            line(4.0, 0.0),
            arc,
            line(4.0, 4.0),
            line(4.0, 6.0),
            line(0.0, 6.0),
        ];
        let part = turned(&sides, 2.0 * PI);
        let alone = part.measure().unwrap().volume.value;
        let block = block("block", [v(2.0), v(2.0), v(2.0)]).unwrap();
        let block = block.moved([0.0, 0.0, 1.0], 0.0.into(), [v(-1.0), v(6.0), v(-1.0)]);
        let both = boolean(&part, &block, Op::Union)
            .unwrap()
            .measure()
            .unwrap();
        close(both.volume.value, alone + 8.0, 1e-12, "both");
    }
}

/// Volume inside a mesh.
fn mesh_volume(m: &Mesh) -> f64 {
    let six = |t: &[u32; 3]| {
        let [a, b, c] = t.map(|i| m.positions[i as usize]);
        a[0] * (b[1] * c[2] - b[2] * c[1])
            + a[1] * (b[2] * c[0] - b[0] * c[2])
            + a[2] * (b[0] * c[1] - b[1] * c[0])
    };
    m.triangles.iter().map(six).sum::<f64>() / 6.0
}

/// Arcs that end on their axis, as a cap or from pole to pole, alone and cut by a block
/// beside the poles and at one.
#[test]
fn arcs_that_end_on_their_axis_turn_right() {
    let v = |x: f64| Var::from(x);
    let r = 5.0_f64;
    for c in [-3.0, -1.0, 0.0, 1.0, 3.0_f64] {
        let h = (r * r - c * c).sqrt();
        // Half the volume, as an integral over the angle of the arc.
        let t = (-c / r).acos();
        let (sin, sin2) = (t.sin(), (2.0 * t).sin());
        let half =
            PI * r * (c * c * sin + c * r * (t + 0.5 * sin2) + r * r * (sin - sin.powi(3) / 3.0));
        let center = [v(c), v(0.0)];
        let start = |x, y| [v(x), v(y)];
        let side = |start, arc| Side {
            start,
            arc,
            spline: None,
        };
        let whole = [
            side(start(0.0, -h), Some((center.clone(), true))),
            side(start(0.0, h), None),
        ];
        let cap = [
            side(start(0.0, 0.0), None),
            side(start(c + r, 0.0), Some((center, true))),
            side(start(0.0, h), None),
        ];
        let name = |what: &str| format!("{what} at {c}");
        for (sides, volume) in [(&whole[..], 2.0 * half), (&cap[..], half)] {
            let part = turned(sides, 2.0 * PI);
            let alone = part.measure().unwrap().volume.value;
            close(alone, volume, 1e-11, &name("alone"));
            let mesh = part.mesh(96).unwrap();
            close(mesh_volume(&mesh), volume, 5e-3, &name("mesh"));
            for at in [[c + r - 1.3, 0.1, -0.4], [-1.0, h - 0.5, -0.9]] {
                let block = block("block", [v(2.0), v(2.0), v(2.0)]).unwrap();
                let block = block.moved([0.0, 0.0, 1.0], 0.0.into(), at.map(Var::from));
                let volume = |op| {
                    let made = boolean(&part, &block, op).unwrap();
                    made.measure().unwrap().volume.value
                };
                let [join, cut, common] = [Op::Union, Op::Difference, Op::Intersection].map(volume);
                close(join + common, alone + 8.0, 1e-9, &name("join"));
                close(cut + common, alone, 1e-9, &name("cut"));
                assert!(common > 0.0 && common < 8.0, "{}", name("common"));
            }
        }
    }
}

/// Towers beside the edge of a plate, at gaps so different that every fit is about as
/// large as one of them. They are all taken as drawn.
#[test]
fn small_gaps_can_be_taken_as_drawn() {
    let make = || {
        let shift = |x: f64, y: f64, z: f64| [x, y, z].map(Var::from);
        let up = [0.0, 0.0, 1.0];
        let size = |x: f64, y: f64, z: f64| [x, y, z].map(Var::from);
        let mut all = block("plate", size(20.0, 20.0, 2.0))?;
        for (i, gap) in [2e-9, 2e-8, 2e-7, 2e-6, 8e-6].iter().enumerate() {
            let tower = block(&format!("tower{i}"), size(4.0, 2.0, 6.0))?;
            let to = shift(30.0 * gap, 1.0 + 4.0 * i as f64, 2.0);
            all = boolean(&all, &tower.moved(up, 0.0.into(), to), Op::Union)?;
        }
        Ok(all)
    };
    let strict: Result<Solid> = make();
    for made in [strict, with_fit(5e-6, make)] {
        let volume = made.unwrap().measure().unwrap().volume.value;
        close(volume, 800.0 + 5.0 * 48.0, 1e-9, "towers");
    }
}

/// The rounded end of a bar starts just before its top, so it rises above the plate it
/// lies in by less than can be told from rounding.
#[test]
fn an_arc_can_barely_rise_above_a_face() {
    let mut taken = 0;
    for i in 1..60 {
        let (r, off) = (8.0, 2e-4 * f64::from(i));
        let rise = r - (r * r - off * off).sqrt();
        let make = || {
            let plate = drawn_within(
                0.0,
                "plate",
                &[
                    (-40.0, 0.0, None),
                    (-40.0, -30.0, None),
                    (40.0, -30.0, None),
                    (40.0, 0.0, None),
                ],
                0.0,
                10.0,
            )?;
            // Its centre is `off` beyond where the straight side ends.
            let end = (20.0 + off, rise - r);
            let bar = drawn_within(
                0.0,
                "bar",
                &[
                    (20.0, 0.0, Some((end.0, end.1, false))),
                    (end.0 + r, end.1, None),
                    (0.0, end.1, None),
                    (0.0, 0.0, None),
                ],
                5.0,
                10.0,
            )?;
            boolean(&plate, &bar, Op::Union)
        };
        let close_to = |part: &Solid| {
            let volume = part.measure().unwrap().volume.value;
            let low = 20.0 * (r - rise) + r * off + PI * r * r / 4.0;
            close(volume, 80.0 * 30.0 * 10.0 + 5.0 * low, 1e-6, "volume");
        };
        // Without a looser fit it is refused or says that something was left as drawn.
        if let Ok(part) = make() {
            assert!(part.near_misses || !(1.2e-7..8e-6).contains(&rise));
            close_to(&part);
            taken += 1;
        }
        close_to(&with_fit(5e-6, make).unwrap());
    }
    assert!(taken > 0);
}

/// A ring that hangs over a plate, or dips into it by so little that the two circles in
/// which they meet almost touch.
#[test]
fn a_ring_can_almost_touch_a_plate() {
    let (wide, r) = (2.0_f64, 1.0_f64);
    for dip in [-1e-5, -4e-7, -2e-8, 2e-8, 4e-7, 1e-5_f64] {
        let plate = block("plate", [8.0, 8.0, 1.0].map(Var::from)).unwrap();
        let ring = torus("ring", wide.into(), r.into()).unwrap();
        let ring = ring.moved(
            [0.0, 0.0, 1.0],
            0.0.into(),
            [4.0, 4.0, 2.0 - dip].map(Var::from),
        );
        let m = boolean(&plate, &ring, Op::Union).unwrap();
        let m = m.measure().unwrap();
        // The cross-section of the ring loses a slice, which turns around the middle.
        let half = (1.0 - dip.max(0.0) / r).acos();
        let slice = r * r * (half - half.sin() * half.cos());
        let around = 2.0 * PI * wide;
        let volume = 64.0 + around * (PI * r * r - slice);
        let area = 160.0 + around * (2.0 * PI * r - 2.0 * half * r - 2.0 * r * half.sin());
        close(m.volume.value, volume, 1e-11, &format!("volume, dip {dip}"));
        close(m.area.value, area, 1e-10, &format!("area, dip {dip}"));
    }
}

/// A drawing with a region that encloses nothing.
#[test]
fn regions_without_area_are_dropped() {
    let point = |x: f64, y: f64| Side {
        start: [x.into(), y.into()],
        arc: None,
        spline: None,
    };
    let flat = vec![point(0.0, 0.0), point(4.0, 0.0)];
    let square = vec![
        point(0.0, 0.0),
        point(4.0, 0.0),
        point(4.0, 4.0),
        point(0.0, 4.0),
    ];
    let left = align(&[vec![square], vec![flat]], 1e-6);
    assert_eq!(left.iter().map(Vec::len).collect::<Vec<_>>(), [1, 0]);
}

/// Two plates with a wedge between them that closes at a line on either side, so that
/// edges run back beside the ones that arrive there.
#[test]
fn a_wedge_between_plates_stays_open() {
    let plate = |name: &str, at: &[[f64; 2]], height: f64| {
        let side = |p: &[f64; 2]| Side {
            start: p.map(Var::from),
            arc: None,
            spline: None,
        };
        let up = [0.0.into(), 0.0.into(), height.into()];
        let sides = at.iter().map(side).collect();
        extrude(name, &Frame::ground(), &[sides], &up).unwrap()
    };
    let low = [
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 5.0],
        [6.0, 5.0],
        [6.0, 5.05],
        [0.0, 5.05],
    ];
    let high = [[10.0, 5.0], [10.0, 9.0], [6.0, 9.0], [6.0, 5.05]];
    let both = boolean(
        &plate("low", &low, 8.0),
        &plate("high", &high, 2.0),
        Op::Union,
    );
    let volume = both.unwrap().measure().unwrap().volume.value;
    let exact = 8.0 * (50.0 + 6.0 * 0.05) + 2.0 * (4.0 * 4.0 - 0.5 * 4.0 * 0.05);
    close(volume, exact, 1e-12, "plates with a wedge");
}

/// A profile whose corners all lie on the axis, drawn on either side of it.
#[test]
fn a_ball_can_be_drawn_on_either_side_of_its_axis() {
    let v = |x: f64| Var::from(x);
    for (ccw, up) in [(true, 1.0), (true, -1.0), (false, 1.0), (false, -1.0)] {
        let arc = Side {
            start: [v(0.0), v(0.0)],
            arc: Some(([v(0.0), v(up * 3.0)], ccw)),
            spline: None,
        };
        let line = Side {
            start: [v(0.0), v(up * 6.0)],
            arc: None,
            spline: None,
        };
        let ball = turned(&[arc, line], 2.0 * PI);
        let volume = ball.measure().unwrap().volume.value;
        close(volume, 36.0 * PI, 1e-12, "ball");
    }
}

/// A rod that touches the wall of a slightly larger one from inside. They part by much
/// less than either of them bends.
#[test]
fn a_rod_can_touch_a_slightly_larger_one_inside() {
    for (more, turn) in [(1e-1, 0.0), (1e-2, 0.7), (2e-3, 2.0), (3e-4, 4.0)] {
        let (small, large) = (8.0, 8.0 + more);
        let rod = |name: &str, r: f64, h: f64| cylinder(name, r.into(), h.into()).unwrap();
        let shift = [more * f64::cos(turn), more * f64::sin(turn), 0.0].map(Var::from);
        let outer = rod("outer", large, 5.0);
        let inner = rod("inner", small, 9.0);
        let inner = inner.moved([0.0, 0.0, 1.0], 0.0.into(), shift);
        let volume = |op| {
            let made = boolean(&outer, &inner, op).unwrap();
            made.measure().unwrap().volume.value
        };
        let [a, b] = [large, small].map(|r: f64| PI * r * r);
        close(volume(Op::Union), 5.0 * a + 4.0 * b, 1e-9, "union");
        close(volume(Op::Difference), 5.0 * (a - b), 1e-6, "difference");
        close(volume(Op::Intersection), 5.0 * b, 1e-9, "intersection");
    }
}

/// Two rods whose walls cross at a very small angle, with their ends in one plane. The
/// ends differ by crescents that are hundreds of times longer than wide.
#[test]
fn thin_crescents_are_faces() {
    for (r, q, off) in [(4.0, 4.001, 1.5e-3), (4.0, 4.0, 1e-3), (4.0, 4.02, 0.05)] {
        let rod = |name: &str, r: f64, h: f64| cylinder(name, r.into(), h.into()).unwrap();
        let shift = [0.6 * off, 0.8 * off, 0.0].map(Var::from);
        let other = rod("b", q, 7.0).moved([0.0, 0.0, 1.0], 0.3.into(), shift);
        let a = rod("a", r, 5.0);
        // What the two circles share.
        let at = |r: f64, q: f64| {
            let x: f64 = (off * off + r * r - q * q) / (2.0 * off);
            r * r * (x / r).acos() - x * (r * r - x * x).sqrt()
        };
        let share = at(r, q) + at(q, r);
        let both = boolean(&a, &other, Op::Union).unwrap();
        let exact = 5.0 * PI * r * r + 7.0 * PI * q * q - 5.0 * share;
        close(both.measure().unwrap().volume.value, exact, 1e-9, "both");
        let common = boolean(&a, &other, Op::Intersection).unwrap();
        let volume = common.measure().unwrap().volume.value;
        close(volume, 5.0 * share, 1e-9, "common");
    }
}

/// A block whose top is cut at a very small angle to it.
#[test]
fn a_very_slight_slope_can_be_cut() {
    for slope in [1e-3, 1e-4, 2e-5] {
        let part = block("part", [v3(10.0), v3(6.0), v3(4.0)]).unwrap();
        let tool = block("tool", [v3(40.0), v3(40.0), v3(5.0)]).unwrap();
        // Turned around a line through the middle of the top.
        let tool = tool.moved(
            [0.0, 0.0, 1.0],
            0.0.into(),
            [-20.0, -20.0, 0.0].map(Var::from),
        );
        let tool = tool.moved(
            [0.0, 1.0, 0.0],
            slope.into(),
            [5.0, 3.0, 4.0].map(Var::from),
        );
        let cut = boolean(&part, &tool, Op::Difference).unwrap();
        let volume = cut.measure().unwrap().volume.value;
        close(
            volume,
            240.0 - 0.5 * 25.0 * slope.tan() * 6.0,
            1e-9,
            "slope",
        );
        assert_eq!(cut.faces.len(), 7);
    }
}

fn v3(x: f64) -> Var {
    x.into()
}

/// A cone that stands on its tip, and a pointed ball, on a block. They share a point.
#[test]
fn a_tip_can_stand_on_a_face() {
    let line = |x: f64, y: f64| line(&x.into(), &y.into());
    let cone = turned(&[line(0.0, 0.0), line(3.0, 4.0), line(0.0, 4.0)], 2.0 * PI);
    let arc = Side {
        start: [0.0.into(), 0.0.into()],
        arc: Some(([(-3.0).into(), 4.0.into()], true)),
        spline: None,
    };
    let ball = turned(&[arc, line(0.0, 8.0)], 2.0 * PI);
    for part in [cone, ball] {
        let alone = part.measure().unwrap().volume.value;
        let size = [v3(7.0), v3(2.0), v3(5.0)];
        // Beside the middle, so that the tip is not on a line of symmetry.
        let shift = [-3.1, -2.0, -2.3].map(Var::from);
        let floor = block("floor", size).unwrap();
        let floor = floor.moved([0.0, 0.0, 1.0], 0.0.into(), shift);
        let volume = |op| {
            let made = boolean(&part, &floor, op).unwrap();
            made.measure().unwrap().volume.value
        };
        close(volume(Op::Union), alone + 70.0, 1e-12, "tip on a block");
        close(volume(Op::Difference), alone, 1e-12, "tip beside a block");
    }
}

/// A disc on a rod whose rim is rounded off. It touches the start of the rounding from
/// inside, with nearly the same radius.
#[test]
fn a_disc_can_touch_the_start_of_a_rounded_rim() {
    for r in [2.0, 7.5, 7.95] {
        let rod = cylinder("rod", v3(10.0), v3(6.0)).unwrap();
        let rim = rod.edge_near(&[10.0, 0.0, 6.0]).unwrap();
        let rod = rod.blended("rim", &[rim], &Shape::Round(v3(2.0))).unwrap();
        let alone = rod.measure().unwrap().volume.value;
        let disc = cylinder("disc", v3(r), v3(3.0)).unwrap();
        let shift = [r - 8.0, 0.0, 6.0].map(Var::from);
        let disc = disc.moved([0.0, 0.0, 1.0], 0.0.into(), shift);
        let both = boolean(&rod, &disc, Op::Union).unwrap();
        let volume = both.measure().unwrap().volume.value;
        close(volume, alone + 3.0 * PI * r * r, 1e-9, "disc");
    }
}

/// A face that touches a ring along a circle much smaller than the part.
#[test]
fn a_face_can_touch_along_a_small_circle() {
    let line = |x: f64, y: f64| line(&x.into(), &y.into());
    let arc = Side {
        start: [5.0.into(), 0.0.into()],
        arc: Some(([0.3.into(), 0.0.into()], true)),
        spline: None,
    };
    let sides = [line(0.0, 0.0), arc, line(0.3, 4.7), line(0.0, 4.7)];
    let part = turned(&sides, 2.0 * PI);
    let alone = part.measure().unwrap().volume.value;
    let lid = block("lid", [v3(80.0), v3(3.0), v3(80.0)]).unwrap();
    let shift = [-39.0, 4.7, -41.0].map(Var::from);
    let lid = lid.moved([0.0, 0.0, 1.0], 0.0.into(), shift);
    let both = boolean(&part, &lid, Op::Union).unwrap();
    let volume = both.measure().unwrap().volume.value;
    close(volume, alone + 19200.0, 1e-12, "lid");
}

/// A tilted pocket that touches the floor of its block with one corner, and then a rounded
/// edge far from it. A pocket that breaks through the floor can be rounded as well.
#[test]
fn an_edge_rounds_beside_a_pocket_that_touches_the_floor() {
    let whole = block("block", [v3(20.0), v3(16.0), v3(12.0)]).unwrap();
    let pocket = |deeper: f64| {
        let tool = block("pocket", [v3(6.0), v3(5.0), v3(4.0)]).unwrap();
        // Turned about a slanted axis so that only one corner is lowest.
        let still = [0.0, 0.0, 0.0].map(Var::from);
        let tool = tool.moved([0.6, -0.8, 0.0], 0.1.into(), still);
        let low = tool.vertices.iter().map(|v| v.p[2]);
        let low = low.fold(f64::INFINITY, f64::min);
        tool.moved(
            [0.0, 0.0, 1.0],
            0.0.into(),
            [v3(7.0), v3(6.0), v3(-low - deeper)],
        )
    };
    let rounded = |part: &Solid| {
        let edge = part.edge_near(&[20.0, 16.0, 6.0]).unwrap();
        let part = part.blended("rim", &[edge], &Shape::Round(v3(2.0)));
        part.unwrap().measure().unwrap().volume.value
    };
    let removed = 12.0 * 4.0 * (1.0 - PI / 4.0);
    for deeper in [0.0, 0.3] {
        let part = boolean(&whole, &pocket(deeper), Op::Difference).unwrap();
        let before = part.measure().unwrap().volume.value;
        if deeper == 0.0 {
            close(
                before,
                3840.0 - 120.0,
                1e-12,
                "a pocket that touches the floor",
            );
        }
        close(rounded(&part), before - removed, 1e-12, "rounded");
    }
}

/// Two blends that reach the edge they leave at different heights. The part is where the
/// solids with only one of them each overlap, and as a hollow it leaves the rest of a block.
#[test]
fn blends_of_different_width_meet_at_a_corner() {
    for lean in [
        [4.0, 6.0],
        [-5.0, 3.0],
        [-7.0, -8.0],
        [0.5, 0.0],
        [9.0, -0.2],
    ] {
        for shape in [Shape::Round(v3(1.7)), Shape::Flat(v3(1.7))] {
            let what = format!("lean {lean:?} {}", matches!(shape, Shape::Round(_)));
            let bar = leaning(&v3(lean[0]), &v3(lean[1])).unwrap();
            let some = |s: &Solid, which: &[usize]| {
                let edges = rim_of_leaning(s, lean, which).unwrap();
                s.blended("top", &edges, &shape).unwrap()
            };
            let volume = |s: &Solid| s.measure().unwrap().volume.value;
            let sides = some(&bar, &[0, 1]);
            let ends = some(&bar, &[2, 3]);
            let both = volume(&boolean(&sides, &ends, Op::Intersection).unwrap());
            close(volume(&some(&bar, &[0, 1, 2, 3])), both, 1e-11, &what);
            let whole = block("block", [v3(60.0), v3(40.0), v3(30.0)]).unwrap();
            let shift = [v3(-20.0), v3(-10.0), v3(-10.0)];
            let whole = whole.moved([0.0, 0.0, 1.0], 0.0.into(), shift);
            let hollow = boolean(&whole, &bar, Op::Difference).unwrap();
            let left = volume(&some(&hollow, &[0, 1, 2, 3]));
            close(left, 72000.0 - both, 1e-11, &what);
        }
    }
}

/// A hole that breaks into a blend gives the same part when it is drilled first.
#[test]
fn a_blend_can_run_over_a_hole() {
    for shape in ["round", "bevel"] {
        let inside = [[2.5, 1.0, 5.0], [2.0, 1.5, 5.0]];
        let across = [
            [7.0, 4.0, 4.5],
            [5.0, 3.0, 2.5],
            [6.0, 1.0, 5.5],
            [6.0, 5.5, 6.0],
        ];
        for values in inside.into_iter().chain(across) {
            let made = |when: &str| {
                let (_, m) = measured(&format!("drilled_{when}_{shape}"), &values).unwrap();
                outputs(&m)
            };
            for (a, b) in made("before").iter().zip(made("after")) {
                close(a.value, b.value, 1e-11, &format!("{shape} {values:?}"));
            }
        }
    }
}

/// A plate whose corner is rounded off, so that its flat end is shorter than the chamfer.
/// The chamfer goes on over the round corner.
#[test]
fn a_chamfer_can_end_on_two_faces() {
    let (corner, flat, size) = (6.0, 3.0, 5.0);
    let l = |x: f64, y: f64| line(&v3(x), &v3(y));
    // The round corner goes from (0, 6) to (6, 0).
    let bend = arc(&v3(0.0), &v3(corner), &v3(corner), &v3(corner));
    let ring = vec![
        bend,
        l(corner, 0.0),
        l(30.0, 0.0),
        l(30.0, corner + flat),
        l(0.0, corner + flat),
    ];
    let up = [0.0, 0.0, 10.0].map(Var::from);
    let plate = extrude("plate", &Frame::ground(), &[ring], &up).unwrap();
    let before = plate.measure().unwrap().volume.value;
    let edge = plate.edge_near(&[15.0, corner + flat, 10.0]).unwrap();
    let part = plate
        .blended("top", &[edge], &Shape::Flat(v3(size)))
        .unwrap();
    // At a depth t below the edge the plate starts at x = 6 - sqrt(36 - (t - 3)^2) if t > 3.
    let deep = size - flat;
    let whole = 30.0 * 0.5 * size * size;
    // Integral of (deep - y) (6 - sqrt(36 - y^2)) for y from 0 to deep.
    let steps = 2000;
    let f = |y: f64| (deep - y) * (corner - (corner * corner - y * y).sqrt());
    let h = deep / steps as f64;
    let simpson = |k: usize| {
        if k == 0 || k == steps {
            1.0
        } else {
            2.0 + 2.0 * (k % 2) as f64
        }
    };
    let missing = (0..=steps)
        .map(|k| simpson(k) * f(k as f64 * h))
        .sum::<f64>()
        * h
        / 3.0;
    let after = part.measure().unwrap().volume.value;
    close(
        after,
        before - whole + missing,
        1e-11,
        "chamfer over two faces",
    );
}

/// Two rounds of exactly half the thickness meet in one half cylinder.
#[test]
fn two_rounds_can_use_up_a_face() {
    let plate = block("plate", [v3(30.0), v3(20.0), v3(8.0)]).unwrap();
    let edges = [0.0, 8.0].map(|z| plate.edge_near(&[0.0, 10.0, z]).unwrap());
    let part = plate
        .blended("end", &edges, &Shape::Round(v3(4.0)))
        .unwrap();
    let volume = part.measure().unwrap().volume.value;
    close(
        volume,
        4800.0 - 20.0 * 32.0 + 20.0 * 8.0 * PI,
        1e-12,
        "full round",
    );
}

/// Where the ball cannot touch both walls, a blend is refused and not replaced by a cut.
#[test]
fn blends_that_miss_their_walls_are_refused() {
    let edge = |s: &Solid, p: [f64; 3]| s.edge_near(&p).unwrap();
    let plate = block("plate", [v3(30.0), v3(20.0), v3(4.0)]).unwrap();
    let top = edge(&plate, [0.0, 10.0, 4.0]);
    for shape in [Shape::Round(v3(5.0)), Shape::Flat(v3(5.0))] {
        assert!(plate.blended("end", &[top], &shape).is_err());
    }
}

/// A hole or a peg that lies wholly inside what a blend takes off or fills in, with no
/// edge that runs into the blend. It was once left there without an error.
#[test]
fn blends_do_not_cover_other_parts() {
    let up = |s: Solid, x: f64, y: f64, z: f64| {
        s.moved([0.0, 0.0, 1.0], 0.0.into(), [v3(x), v3(y), v3(z)])
    };
    // Under the round rim of a rod.
    let rod = cylinder("rod", v3(10.0), v3(12.0)).unwrap();
    let drill = up(
        cylinder("drill", v3(0.5), v3(30.0)).unwrap(),
        8.6,
        0.3,
        -9.0,
    );
    let drilled = boolean(&rod, &drill, Op::Difference).unwrap();
    let rim = drilled.edge_near(&[-10.0, 0.0, 12.0]).unwrap();
    let flat = Shape::Flat(v3(4.0));
    assert!(drilled.blended("rim", &[rim], &flat).is_err());
    // A fillet there is the same as one before the hole.
    let round = Shape::Round(v3(4.0));
    let part = drilled.blended("rim", &[rim], &round).unwrap();
    let edge = rod.edge_near(&[-10.0, 0.0, 12.0]).unwrap();
    let before = rod.blended("rim", &[edge], &round).unwrap();
    let before = boolean(&before, &drill, Op::Difference).unwrap();
    let size = |s: &Solid| s.measure().unwrap().volume.value;
    close(size(&part), size(&before), 1e-10, "rim");
    assert!(drilled
        .blended("rim", &[rim], &Shape::Round(v3(0.6)))
        .is_ok());
    // A cup with a thin wall, rounded so far that the round cuts into the hollow.
    let hollow = up(
        cylinder("hollow", v3(9.4), v3(30.0)).unwrap(),
        0.0,
        0.0,
        0.6,
    );
    let cup = boolean(&rod, &hollow, Op::Difference).unwrap();
    let base = cup.edge_near(&[-10.0, 0.0, 0.0]).unwrap();
    assert!(cup
        .blended("base", &[base], &Shape::Round(v3(3.7)))
        .is_err());
    assert!(cup.blended("base", &[base], &Shape::Round(v3(1.5))).is_ok());
    // A low peg in an inner corner that is filled.
    let wall = block("wall", [v3(10.0), v3(20.0), v3(20.0)]).unwrap();
    let floor = block("floor", [v3(30.0), v3(20.0), v3(8.0)]).unwrap();
    let step = boolean(&wall, &floor, Op::Union).unwrap();
    let volume = |s: &Solid| s.measure().unwrap().volume.value;
    let filled = 20.0 * 36.0 * (1.0 - PI / 4.0);
    let peg = up(cylinder("peg", v3(0.4), v3(1.5)).unwrap(), 11.0, 9.0, 7.0);
    let pegged = boolean(&step, &peg, Op::Union).unwrap();
    let inner = pegged.edge_near(&[10.0, 10.0, 8.0]).unwrap();
    if let Ok(part) = pegged.blended("inner", &[inner], &Shape::Round(v3(6.0))) {
        close(
            volume(&part),
            volume(&step) + filled,
            1e-11,
            "a covered peg",
        );
    }
}

/// Parts with chamfers of two lengths and fillets of changing radius.
const UNEVEN: [(&str, &[f64]); 14] = [
    ("uneven_bevel", &[30.0, 3.0, 5.0]),
    ("uneven_bevel_around", &[30.0, 3.0, 1.5]),
    ("uneven_bevel_rounded", &[30.0, 2.0, 4.5]),
    ("uneven_bevel_hole", &[30.0, 1.0, 2.0, 0.0]),
    ("uneven_bevel_hole", &[30.0, 1.0, 2.0, 20.0]),
    ("uneven_round", &[30.0, 2.0, 5.0]),
    ("uneven_round_bow", &[30.0, 2.0, 4.0, 3.0, 0.4]),
    ("uneven_round_leaning", &[4.0, 6.0, 1.0, 3.0]),
    ("uneven_round_leaning", &[-5.0, 3.0, 3.0, 1.5]),
    ("uneven_round_mitre", &[30.0, 3.0, 1.0]),
    ("uneven_round_around", &[30.0, 6.0, 1.0, 3.0, 2.0]),
    ("uneven_round_chain", &[30.0, 7.0, 1.0, 4.0]),
    ("uneven_round_inside", &[6.0, 4.0, 1.5]),
    ("uneven_round_curved", &[30.0, 25.0, 1.0, 2.0]),
];

#[test]
fn uneven_blends_have_the_right_rates() {
    std::thread::scope(|scope| {
        for (name, values) in UNEVEN {
            // Freeform blends are fitted, to about twelve digits.
            scope.spawn(move || check_gradients_within(name, values, 5e-3, 1e-12));
        }
    });
}

#[test]
fn uneven_blends_match_their_closed_forms() {
    let (w, whole) = (30.0, 30.0 * 20.0 * 12.0);
    let volume = |name: &str, values: &[f64]| measured(name, values).unwrap().1.volume;
    // A bevel takes off a triangle. Around the top they share four pyramids.
    let v = volume("uneven_bevel", &[w, 3.0, 5.0]);
    close(v.value, whole - 7.5 * w, 1e-13, "bevel");
    let (a, b) = (3.0, 1.5);
    let v = volume("uneven_bevel_around", &[w, a, b]);
    let lost = a * b / 2.0 * 2.0 * (w + 20.0) - 4.0 * a * a * b / 3.0;
    close(v.value, whole - lost, 1e-13, "bevel around");
    // Around a hole it takes off a triangle turned about the hole's axis.
    let (a, b, r) = (1.0, 2.0, 3.0);
    let v = volume("uneven_bevel_hole", &[w, a, b, 0.0]);
    let lost = PI * r * r * 12.0 + a * b / 2.0 * 2.0 * PI * (r + a / 3.0);
    close(v.value, whole - lost, 1e-13, "bevel hole");
    // Between flat walls the section at each place is that of a plain fillet.
    let share = 1.0 - PI / 4.0;
    for (a, b) in [(2.0, 5.0), (5.0, 2.0), (3.0, 3.0), (0.5, 9.0)] {
        let v = volume("uneven_round", &[w, a, b]);
        let lost = share * w * (a * a + a * b + b * b) / 3.0;
        close(v.value, whole - lost, 1e-11, "round");
        let rate = -share * w * (2.0 * a + b) / 3.0;
        close(v.gradient[1].unwrap(), rate, 1e-9, "round");
    }
    // Along three values the radius is a cubic spline, here a single bow.
    let (a, m) = (2.0, 4.0);
    let v = volume("uneven_round_bow", &[w, a, m, a, 0.5]);
    let radius = |t: f64| a + (m - a) * (3.0 * t - 4.0 * t * t * t);
    let n = 2000;
    let simpson = |i: usize| match i {
        0 => 1.0,
        i if i == n => 1.0,
        i => 2.0 + 2.0 * (i % 2) as f64,
    };
    let sum: f64 = (0..=n)
        .map(|i| simpson(i) * radius(0.5 * i as f64 / n as f64).powi(2))
        .sum();
    let lost = share * w * sum / (3 * n) as f64;
    close(v.value, whole - lost, 1e-11, "bow");
    // One radius all along gives the plain fillet, on curved walls too.
    let curved = [30.0, 25.0, 1.5, 1.5];
    for (a, b) in [
        (
            ("uneven_round_mitre", &[w, 2.0, 2.0][..]),
            ("mitred_brick", &[w, 2.0][..]),
        ),
        (
            ("uneven_round_curved", &curved),
            ("uneven_even_curved", &curved),
        ),
    ] {
        let name = a.0;
        let [a, b] = [a, b].map(|(name, values)| measured(name, values).unwrap().1);
        close(a.volume.value, b.volume.value, 1e-11, name);
        close(a.area.value, b.area.value, 1e-10, name);
    }
}

#[test]
fn uneven_blends_that_make_no_sense_are_refused() {
    let brick = block("brick", [v3(30.0), v3(20.0), v3(12.0)]).unwrap();
    let edge = brick.edge_near(&[9.0, 0.0, 12.0]).unwrap();
    let top = common::top_name(&brick);
    let vary = |s: &Solid, edges: &[usize], radii: &[(f64, f64)], start: [f64; 3]| {
        let radii = radii.iter().map(|(t, r)| (v3(*t), v3(*r))).collect();
        s.blended("x", edges, &Shape::Varying(radii, start))
    };
    let line = [(0.0, 1.0), (1.0, 2.0)];
    assert!(vary(&brick, &[edge], &line, [0.0; 3]).is_ok());
    // As near to one end as to the other.
    assert!(vary(&brick, &[edge], &line, [15.0, 0.0, 0.0]).is_err());
    for bad in [
        &[(0.0, 1.0)][..],
        &[(0.0, 1.0), (1.0, 0.0)],
        &[(0.0, 1.0), (1.0, f64::NAN)],
        &[(0.0, 1.0), (1.0, 13.0)],
        &[(0.0, 1.0), (0.1, 6.0), (0.2, 1.0), (1.0, 1.0)],
        &[],
    ] {
        assert!(vary(&brick, &[edge], bad, [0.0; 3]).is_err(), "{bad:?}");
    }
    // Three that end with different radii at a corner, and a loop that does not end as it
    // starts.
    let all = brick.sharp_edges().unwrap();
    assert!(vary(&brick, &all, &line, [0.0; 3]).is_err());
    let rod = cylinder("rod", v3(5.0), v3(9.0)).unwrap();
    let rim = rod.edge_near(&[5.0, 0.0, 9.0]).unwrap();
    assert!(vary(&rod, &[rim], &line, [0.0; 3]).is_err());
    // The named face must be beside every edge, and only on one side.
    let bevel = |edges: &[usize], by: [f64; 2], name: &str| {
        brick.blended("x", edges, &Shape::Uneven(by.map(v3), name.into()))
    };
    assert!(bevel(&[edge], [1.0, 2.0], &top).is_ok());
    assert!(bevel(&[edge], [1.0, 2.0], "nothing").is_err());
    assert!(bevel(&all, [1.0, 2.0], &top).is_err());
    assert!(bevel(&[edge], [1.0, 0.0], &top).is_err());
    assert!(bevel(&[edge], [1.0, 12.5], &top).is_err());
}

/// A solid of height `h` from `z` up, over sides given as a start and, for an arc,
/// its centre and whether it turns left.
type Drawn = (f64, f64, Option<(f64, f64, bool)>);
fn drawn(name: &str, sides: &[Drawn], z: f64, h: f64) -> Result<Solid> {
    drawn_within(5e-6, name, sides, z, h)
}

/// The same with corners and centres moved by no more than `within`.
fn drawn_within(within: f64, name: &str, sides: &[Drawn], z: f64, h: f64) -> Result<Solid> {
    let side = |&(x, y, arc): &Drawn| Side {
        start: [x, y].map(Var::from),
        arc: arc.map(|(cx, cy, left)| ([cx, cy].map(Var::from), left)),
        spline: None,
    };
    let frame = Frame {
        origin: [0.0, 0.0, z].map(Var::from),
        ..Frame::ground()
    };
    let ring = sides.iter().map(side).collect();
    let profile = align(&[vec![ring]], within).remove(0);
    extrude(name, &frame, &profile, &[0.0, 0.0, h].map(Var::from))
}

/// Union, difference and intersection of two solids share out the same volume.
fn shares_out(a: &Solid, b: &Solid, common: f64, tol: f64) {
    let volume = |op| boolean(a, b, op).unwrap().measure().unwrap().volume.value;
    let [va, vb] = [a, b].map(|s| s.measure().unwrap().volume.value);
    close(volume(Op::Intersection), common, tol, "common");
    close(volume(Op::Union), va + vb - common, tol, "union");
    close(volume(Op::Difference), va - common, tol, "difference");
}

/// Two sides that should be tangent to an arc's ends can cross it again right
/// beside the corner. What lies between the crossings is rounding.
#[test]
fn a_sketch_corner_can_cross_twice() {
    let r = 15.0;
    let bar = drawn(
        "bar",
        &[
            (20.0, 0.0, None),
            (20.0, r, None),
            (0.0, r, Some((0.0, 0.0, true))),
            (-r, 0.0, None),
        ],
        0.0,
        10.0,
    );
    let bar = bar.unwrap();
    let whole = 10.0 * (20.0 * r + 0.25 * PI * r * r);
    for d in [0.05, 0.005, 0.0014, 1e-5] {
        for (z, h) in [(-1.0, 12.0), (0.0, 10.0), (3.0, 12.0)] {
            // The arc bulges out of the bar, and out of the square around it.
            let corner = [
                (-r, 0.0, Some((-d, d, false))),
                (0.0, r, None),
                (-r, r, None),
            ];
            let cut = with_fit(5e-6, || {
                boolean(&bar, &drawn("tool", &corner, z, h)?, Op::Difference)
            });
            let volume = cut.unwrap().measure().unwrap().volume.value;
            close(volume, whole, 1e-9, "bar");
        }
    }
}

/// A slab hugs a rod with an arc of almost the same size. At the edge where both
/// start, the slab's flat side touches the rod while its arc leaves at an angle.
#[test]
fn a_slab_can_hug_a_rod() {
    let r = 20.0;
    for (cx, cy) in [(7e-4, 4e-4), (3e-3, 1.6e-3), (1.5e-2, 8e-3)] {
        let q = f64::hypot(r + cx, cy);
        let (y, x) = (-0.25, cx + (q * q - (0.25 + cy) * (0.25 + cy)).sqrt());
        let sides = [
            (-r, -26.0, None),
            (x, -26.0, None),
            (x, y, Some((cx, cy, false))),
            (-r, 0.0, None),
        ];
        let rod = cylinder("rod", r.into(), 33.0.into()).unwrap();
        // Between the two crossings the slab's arc runs inside the rod.
        let apart = f64::hypot(cx, cy);
        let height = |r: f64, q: f64| (apart * apart + r * r - q * q) / (2.0 * apart);
        let chord = (r * r - height(r, q).powi(2)).sqrt();
        // The area between two arcs over that chord, summed across it.
        let n = 2000;
        let gap = |i: usize| {
            let (sin, cos) = (PI * (i as f64 + 0.5) / n as f64).sin_cos();
            let s = chord * cos;
            let bulge = |r: f64| (r * r - s * s).sqrt();
            // Both measured from the rod's centre.
            (bulge(r) - (apart + bulge(q)))
                .abs()
                .min((bulge(r) - (bulge(q) - apart)).abs())
                * chord
                * sin
        };
        let area = (0..n).map(gap).sum::<f64>() * PI / n as f64;
        for (z, h) in [(0.0, 33.0), (5.0, 20.0)] {
            let slab = drawn("slab", &sides, z, h).unwrap();
            shares_out(&rod, &slab, area * h, 1e-7);
        }
    }
}

/// Two arcs of one size, a hair apart, cross at one edge and again far from it.
#[test]
fn equal_arcs_cross_again_on_the_far_side() {
    let r = 9.0;
    for (cx, cy) in [(-3e-5, 1.2e-4), (-3e-4, 1.2e-3)] {
        // The second circle passes through the leftmost point of the first.
        let q = f64::hypot(r + cx, cy);
        let sides = [
            (-r, 0.0, None),
            (-r, -12.0, None),
            (cx + q, -12.0, None),
            (cx + q, cy, Some((cx, cy, true))),
        ];
        let rod = cylinder("rod", r.into(), 7.0.into()).unwrap();
        let slab = drawn("slab", &sides, 0.0, 7.0).unwrap();
        let both = boolean(&rod, &slab, Op::Union).unwrap();
        let common = boolean(&rod, &slab, Op::Intersection).unwrap();
        let [a, b, both, common] =
            [&rod, &slab, &both, &common].map(|s| s.measure().unwrap().volume.value);
        close(both + common, a + b, 1e-10, "shared out");
        assert!(both > a.max(b));
    }
}

/// Two planes a tiny angle apart cross in a line. A first cut
/// leaves an edge on a part of it, and the next one needs another part.
#[test]
fn one_flat_crossing_serves_two_cuts() {
    for slope in [5e-6, 2e-5, 1e-4] {
        let mut part = block("part", [v3(10.0), v3(20.0), v3(4.0)]).unwrap();
        let mut left = 800.0;
        for (name, y, wide) in [("a", 10.0, 4.0), ("b", -1.0, 1.4), ("c", 1.0, 3.0)] {
            let tool = block(name, [v3(40.0), v3(wide), v3(5.0)]).unwrap();
            let shift = [-20.0, y, 0.0].map(Var::from);
            let tool = tool.moved([0.0, 0.0, 1.0], 0.0.into(), shift);
            let shift = [5.0, 0.0, 4.0].map(Var::from);
            let tool = tool.moved([0.0, 1.0, 0.0], slope.into(), shift);
            part = boolean(&part, &tool, Op::Difference).unwrap();
            left -= 12.5 * slope.tan() * (y + wide - y.max(0.0));
            let volume = part.measure().unwrap().volume.value;
            close(volume, left, 1e-11, "cuts");
        }
    }
}

/// The upright edge of a block touches a rod, or stands beside it or in it by a hair.
#[test]
fn an_edge_can_pass_just_beside_a_rod() {
    let r = 25.0;
    for gap in [1e-10, 3e-9, 3e-8, 2e-7, 3e-7, 6e-7] {
        for q in [r + gap, r - gap] {
            let rod = cylinder("rod", r.into(), 31.5.into()).unwrap();
            let (sin, cos) = 0.7_f64.sin_cos();
            let (x, y) = (q * cos, q * sin);
            let corners = [(x, y), (x + 9.0, y), (x + 9.0, y + 14.0), (x, y + 14.0)];
            let block = drawn("block", &corners.map(|(x, y)| (x, y, None)), 0.0, 31.5);
            let block = block.unwrap();
            // Too fine to take the two as touching where they do not.
            let both = with_fit(1.5e-9, || boolean(&rod, &block, Op::Union)).unwrap();
            let volume = both.measure().unwrap().volume.value;
            let want = (PI * r * r + 9.0 * 14.0) * 31.5;
            close(volume, want, 1e-9, "both");
        }
    }
}

/// Two walls cross at such a small angle that they are the same but for a hair.
/// Taken as drawn, one is behind the other up to the crossing and before it after.
#[test]
fn walls_can_cross_at_a_tiny_angle() {
    let straight = |c: [(f64, f64); 4]| c.map(|(x, y)| (x, y, None));
    for slope in [5e-7, -5e-7, 3e-6, 1e-4] {
        let base = straight([(0.0, 0.0), (40.0, 0.0), (40.0, 20.0), (0.0, 20.0)]);
        let base = drawn("base", &base, 0.0, 10.0).unwrap();
        let y = |x: f64| 20.0 + slope * (x - 20.0);
        let top = straight([(5.0, y(5.0)), (35.0, y(35.0)), (35.0, 30.0), (5.0, 30.0)]);
        let top = drawn("top", &top, 2.0, 6.0).unwrap();
        // The wedge that is empty between the two, or shared by them.
        let wedge = 6.0 * 0.5 * 15.0 * 15.0 * f64::abs(slope);
        for (op, want) in [
            (Op::Union, 8000.0 + 1800.0 - wedge),
            (Op::Difference, 8000.0 - wedge),
        ] {
            let made = with_fit(1.5e-9, || boolean(&base, &top, op)).unwrap();
            close(made.measure().unwrap().volume.value, want, 1e-12, "walls");
        }
    }
}

/// At a still smaller angle rounding hides where two walls cross. The part is right
/// or refused, and the search for their line always ends.
#[test]
fn the_search_for_a_hidden_crossing_ends() {
    let mut built = 0;
    for k in 0..60 {
        let slope = 10_f64.powf(-9.0 + 0.05 * k as f64);
        let (sin, cos) = (0.3 + 0.1 * k as f64).sin_cos();
        let turn = |(x, y): (f64, f64)| (x * cos - y * sin, x * sin + y * cos, None);
        let y = |x: f64| 20.0 + slope * (x - 20.0);
        let base = [(0.0, 0.0), (40.0, 0.0), (40.0, 20.0), (0.0, 20.0)].map(turn);
        let top = [(5.0, y(5.0)), (35.0, y(35.0)), (35.0, 30.0), (5.0, 30.0)].map(turn);
        let base = drawn("base", &base, 0.0, 10.0).unwrap();
        let top = drawn("top", &top, 2.0, 6.0).unwrap();
        for limit in [1.5e-9, 5e-6] {
            if let Ok(both) = with_fit(limit, || boolean(&base, &top, Op::Union)) {
                let volume = both.measure().unwrap().volume.value;
                close(volume, 9800.0, 1e-6, "walls");
                built += 1;
            }
        }
    }
    assert!(built >= 60, "{built} of 120 built");
}

/// Two cuts leave a block a wall as wide as a hair, between two arcs. The foot
/// below it ends in one arc of almost the same size. Where that touches the wall,
/// the strip of floor between the two is too narrow to be a face.
#[test]
fn a_strip_too_narrow_for_a_face_is_left_out() {
    let (r, x) = (2.0, 1.5);
    for (a, off) in [
        (0.0015, 5e-6),
        (0.0029, 1.2e-5),
        (0.0061, 6e-5),
        (0.0077, 9e-6),
    ] {
        let y = a + (r * r + a * a - (x - r) * (x - r)).sqrt();
        // Through the same far points, and past the wall by a hair.
        let c = (x * x + y * y) / (2.0 * x) - off;
        let cut = |name: &str, up: f64| {
            let sides = [
                (6.0, up * 3.0, None),
                (x, up * y, Some((r, up * a, up > 0.0))),
                (0.0, 0.0, None),
                (0.0, up * 3.0, None),
            ];
            drawn(name, &sides, 0.0, 8.0)
        };
        let corners = [(0.0, -3.0), (9.0, -3.0), (9.0, 3.0), (0.0, 3.0)];
        let block = || drawn("block", &corners.map(|(x, y)| (x, y, None)), 0.0, 8.0);
        let sides = [
            (6.0, -3.0, None),
            (6.0, 3.0, None),
            (x, y, Some((c, 0.0, true))),
            (x, -y, None),
        ];
        let foot = || drawn("foot", &sides, -5.0, 5.0);
        let made = with_fit(5e-6, || {
            let one = boolean(&block()?, &cut("a", 1.0)?, Op::Difference)?;
            let both = boolean(&one, &foot()?, Op::Union)?;
            boolean(&both, &cut("b", -1.0)?, Op::Difference)
        });
        let volume = |s: Solid| s.measure().unwrap().volume.value;
        let loose = |f: &dyn Fn() -> Result<Solid>| volume(with_fit(5e-6, f).unwrap());
        let half = |up: f64| loose(&|| boolean(&block()?, &cut("a", up)?, Op::Difference));
        let exact = half(1.0) + half(-1.0) - loose(&block) + loose(&foot);
        close(volume(made.unwrap()), exact, 1e-6, "block on its foot");
    }
}

/// A short chord and the shallow arc over it enclose next to nothing. Their two corners
/// are the only places where they meet, though rounding puts the crossings beside them.
#[test]
fn a_thin_cap_stays_thin() {
    for (k, turn) in (0..40).map(|k| (k, 0.7 * k as f64)) {
        let (r, thick) = (60.0, 1e-6 * 1.4_f64.powi(k % 14));
        let half = (1.0_f64 - thick / r).acos();
        let at = |a: f64| (r * (turn + a).cos(), r * (turn + a).sin());
        let ((ax, ay), (bx, by)) = (at(-half), at(half));
        // Six digits after the point, as in a file.
        let six = |x: f64| (x * 1e9).round() / 1e9;
        let sides = [
            (six(ax), six(ay), Some((0.0, 0.0, true))),
            (six(bx), six(by), None),
        ];
        let Ok(part) = with_fit(5e-6, || drawn_within(0.0, "cap", &sides, 0.0, 90.0)) else {
            continue;
        };
        let area = r * r * (half - half.sin() * half.cos());
        let volume = part.measure().unwrap().volume.value;
        assert!(
            (volume / 90.0 - area).abs() < 1e-6,
            "{volume} for {}",
            90.0 * area
        );
    }
}

/// A disc sits in the rounded inner corner of a plate, both drawn with almost the same
/// circle. Their edges run side by side for a while before they part, and next to the
/// corners the two walls cross without ever being further apart than the tolerance.
#[test]
fn a_disc_fits_into_a_rounded_corner() {
    for (r, h, share, z) in [
        (9.6, 5.6e-4, 2.0, 7.2),
        (4.0, 3.6e-4, 1.5, 7.2),
        (6.0, 1.45e-4, 2.0, 6.0),
        (9.6, 1e-3, 2.0, 6.0),
        (4.0, 8e-4, 1.5, 6.0),
    ] {
        let e = share * h;
        let sides = [
            (0.0, r, Some((h, h, false))),
            (r, 0.0, None),
            (40.0, 0.0, None),
            (40.0, 40.0, None),
            (0.0, 40.0, None),
        ];
        let made = with_fit(5e-6, || {
            let plate = drawn("plate", &sides, 0.0, z)?;
            let disc = drawn("disc", &[(r, e, Some((e, e, true)))], 0.0, 6.0)?;
            boolean(&plate, &disc, Op::Union)
        });
        // Look from the corner of the square: how far out both circles are.
        let n = 20000;
        let step = 0.5 * PI / n as f64;
        let (mut corner, mut shared) = (0.0, 0.0);
        for i in 0..n {
            let (sin, cos) = ((i as f64 + 0.5) * step).sin_cos();
            let out = |c: f64, q: f64| {
                let b = c * (sin + cos);
                b + (b * b - 2.0 * c * c + q * q).sqrt()
            };
            let (a, b) = (out(h, f64::hypot(h, r - h)), out(e, r - e));
            corner += 0.5 * a * a * step;
            shared += (0.5 * (b * b - a * a)).max(0.0) * step;
        }
        let exact = (1600.0 - corner) * z + 6.0 * (PI * (r - e).powi(2) - shared);
        let volume = made.unwrap().measure().unwrap().volume.value;
        close(volume, exact, 1e-7, "disc in a corner");
    }
}

/// Two rods stand on the two sides of one plane. The outline of the second touches
/// that of the first from inside at the top and the bottom.
#[test]
fn outlines_can_touch_at_two_corners() {
    let r = 16.0;
    for off in [1e-3, 0.1] {
        let x = 12.0;
        // Two arcs with their centres at a distance `off` to either side.
        let q = r - off;
        let y = off + (q * q - x * x).sqrt();
        let sides = [
            (-x, -y, Some((0.0, -off, true))),
            (x, -y, None),
            (x, y, Some((0.0, off, true))),
            (-x, y, None),
        ];
        let rod = drawn("rod", &[(r, 0.0, Some((0.0, 0.0, true)))], 0.0, 30.0).unwrap();
        let lens = drawn("lens", &sides, -40.0, 40.0).unwrap();
        let both = boolean(&rod, &lens, Op::Union).unwrap();
        let [a, b, both] = [&rod, &lens, &both].map(|s| s.measure().unwrap().volume.value);
        close(both, a + b, 1e-12, "both rods");
        close(a, 30.0 * PI * r * r, 1e-12, "first rod");
    }
}

/// A straight bar runs smoothly into a bend with the same outline. The walls are
/// tangent all around the joint, and next to it they also cross where the bend starts
/// off sideways.
#[test]
fn a_bar_runs_into_a_bend() {
    let line = |x: f64, y: f64| (x, y, None);
    let arc = |x: f64, y: f64, cx: f64, cy: f64| (x, y, Some((cx, cy, true)));
    let round = vec![arc(2.0, 0.0, 0.0, 0.0), arc(-2.0, 0.0, 0.0, 0.0)];
    let quarters = vec![
        arc(2.0, 0.0, 0.0, 0.0),
        arc(0.0, 2.0, 0.0, 0.0),
        arc(-2.0, 0.0, 0.0, 0.0),
        arc(0.0, -2.0, 0.0, 0.0),
    ];
    let square = [(-2.0, -2.0), (2.0, -2.0), (2.0, 2.0), (-2.0, 2.0)];
    let square = square.map(|(x, y)| line(x, y)).to_vec();
    let rounded = vec![
        line(-3.0, -3.0),
        arc(3.0, -3.0, 3.0, -2.0),
        line(4.0, -2.0),
        arc(4.0, 2.0, 3.0, 2.0),
        line(3.0, 3.0),
        arc(-3.0, 3.0, -3.0, 2.0),
        line(-4.0, 2.0),
        arc(-4.0, -2.0, -3.0, -2.0),
    ];
    let cases = [
        (square, 8.0, 16.0),
        (round, 8.0, 4.0 * PI),
        (quarters, 8.0, 4.0 * PI),
        (rounded, 12.0, 44.0 + PI),
    ];
    for (sides, reach, area) in cases {
        let bar = drawn("bar", &sides, -10.0, 10.0).unwrap();
        let side = |&(x, y, arc): &Drawn| Side {
            start: [x, y].map(Var::from),
            arc: arc.map(|(cx, cy, left)| ([cx, cy].map(Var::from), left)),
            spline: None,
        };
        let ring: Vec<Side> = sides.iter().map(side).collect();
        let at = [reach, 0.0, 0.0].map(Var::from);
        let axis = [0.0, 1.0, 0.0].map(Var::from);
        for degrees in [90.0_f64, 30.0, 200.0] {
            let angle = degrees.to_radians();
            let bend = revolve("bend", &Frame::ground(), &ring, &at, &axis, &angle.into());
            let both = boolean(&bar, &bend.unwrap(), Op::Union).unwrap();
            let volume = both.measure().unwrap().volume.value;
            close(volume, area * (10.0 + reach * angle), 1e-9, "pipe");
        }
    }
}

/// Pieces of a grid with bent sides, as profiles of one sketch. Joined in the sketch,
/// any of them give the same volume, walls and ends as each extruded by itself.
#[test]
fn pieces_of_a_puzzle_join_in_the_sketch() {
    let mut draw = Draw(11);
    let n = 4;
    for round in 0..12 {
        let mut corner = vec![[0.0; 2]; (n + 1) * (n + 1)];
        for (k, c) in corner.iter_mut().enumerate() {
            let (i, j) = (k % (n + 1), k / (n + 1));
            *c = [i, j].map(|x| 10.0 * x as f64 + draw.next(-1.5, 1.5));
        }
        // How far out each side bends, to the right of its way up or across.
        let mut bends = std::collections::HashMap::new();
        for a in 0..corner.len() {
            for b in [a + 1, a + n + 1] {
                let bend = draw.next(-1.0, 1.0);
                bends.insert((a, b), if bend.abs() < 0.4 { 0.0 } else { bend });
            }
        }
        let side = |a: usize, b: usize| {
            let start = corner[a].map(Var::from);
            let (key, way) = ((a.min(b), a.max(b)), if a < b { 1.0 } else { -1.0 });
            let bend = way * bends[&key];
            if bend == 0.0 {
                return Side {
                    start,
                    arc: None,
                    spline: None,
                };
            }
            let (p, q) = (corner[a], corner[b]);
            let d = [q[0] - p[0], q[1] - p[1]];
            let l = d[0].hypot(d[1]);
            let r = (0.25 * l * l + bend * bend) / (2.0 * bend);
            let off = (r - bend) / l;
            let c = [
                0.5 * (p[0] + q[0]) - off * d[1],
                0.5 * (p[1] + q[1]) + off * d[0],
            ];
            Side {
                start,
                arc: Some((c.map(Var::from), bend > 0.0)),
                spline: None,
            }
        };
        let cell = |i: usize, j: usize| {
            let a = i + j * (n + 1);
            let around = [a, a + 1, a + n + 2, a + n + 1];
            let mut ring: Vec<Side> = (0..4)
                .map(|k| side(around[k], around[(k + 1) % 4]))
                .collect();
            if (i + j) % 2 == 1 {
                // Drawn the other way around.
                ring = (0..4)
                    .map(|k| side(around[3 - k], around[(6 - k) % 4]))
                    .collect();
            }
            vec![ring]
        };
        let mut cells = Vec::new();
        for i in 0..n {
            for j in 0..n {
                // The first two rounds take all pieces, and all but one in the middle.
                let skip = match round {
                    0 => false,
                    1 => (i, j) == (1, 2),
                    _ => draw.next(0.0, 1.0) < 0.4,
                };
                if !skip {
                    cells.push(cell(i, j));
                }
            }
        }
        let up = [0.0.into(), 0.0.into(), 3.0.into()];
        let build = |p: &[Vec<Side>]| extrude("p", &Frame::ground(), p, &up).unwrap();
        let volume = |s: &Solid| s.measure().unwrap().volume.value;
        let apart: f64 = cells.iter().map(|p| volume(&build(p))).sum();
        let joined = unite(&cells, 0.0);
        let whole: f64 = joined.iter().map(|p| volume(&build(p))).sum();
        close(whole, apart, 1e-12, "puzzle");
        match round {
            0 => assert_eq!((joined.len(), joined[0].len()), (1, 1)),
            1 => assert_eq!((joined.len(), joined[0].len()), (1, 2)),
            _ => {}
        }
        // Nothing is left that shares a side.
        assert_eq!(unite(&joined, 0.0).len(), joined.len());
    }
}

/// A disc fills the hole of a ring, also when only one of them has corners there.
#[test]
fn discs_fill_holes_in_the_sketch() {
    let circle = |r: f64| {
        let arc = Some(([0.0.into(), 0.0.into()], true));
        let start = [r.into(), 0.0.into()];
        vec![Side {
            start,
            arc,
            spline: None,
        }]
    };
    let halves = |up: f64| {
        let end = |x: f64| [Var::from(x * up), Var::from(0.0)];
        let arc = Some((end(0.0), true));
        let round = Side {
            start: end(4.0),
            arc,
            spline: None,
        };
        vec![vec![round, line(&end(-4.0)[0], &end(0.0)[1])]]
    };
    let ring = vec![circle(7.0), circle(4.0)];
    let whole = unite(&[ring.clone(), vec![circle(4.0)]], 0.0);
    assert_eq!((whole.len(), whole[0].len()), (1, 1));
    let whole = unite(&[halves(1.0), ring.clone(), halves(-1.0)], 0.0);
    assert_eq!((whole.len(), whole[0].len(), whole[0][0].len()), (1, 1, 1));
    // What overlaps stays as it is, and so do walls that a parameter moves apart.
    assert_eq!(unite(&[ring.clone(), vec![circle(7.0)]], 0.0).len(), 2);
    let r = &Var::parameters(&[4.0])[0];
    let mut moving = circle(4.0);
    moving[0].start[0] = r.clone();
    assert_eq!(unite(&[ring.clone(), vec![moving.clone()]], 0.0).len(), 2);
    assert_eq!(
        unite(&[vec![circle(7.0), moving.clone()], vec![moving]], 0.0).len(),
        1
    );
}

/// Three walls bent around circles much wider than the part, with a rod across each.
/// Points on them have fewer digits than the size of the part suggests.
#[test]
fn rods_cross_walls_of_very_wide_circles() {
    for wide in [3e2, 3e3, 3e4] {
        let at = |k: f64, r: f64| {
            let a = (90.0 + 120.0 * k).to_radians();
            (r * a.cos(), r * a.sin())
        };
        let half = 20.0 * 3.0_f64.sqrt();
        let far = (wide * wide - half * half).sqrt() - 20.0;
        let wall = |k: usize| {
            let ((x, y), (cx, cy)) = (at(k as f64, 40.0), at(k as f64 + 2.0, far));
            (x, y, Some((cx, cy, true)))
        };
        let sides: Vec<Drawn> = (0..3).map(wall).collect();
        let plate = drawn("plate", &sides, 0.0, 5.0).unwrap();
        let bump = wide * wide * (half / wide).asin() - half * (far + 20.0);
        let area = 0.75 * 3.0_f64.sqrt() * 1600.0 + 3.0 * bump;
        let own = plate.measure().unwrap().volume.value;
        close(own, 5.0 * area, 1e-9, "plate");
        for r in [9.0, 11.3] {
            let (x, y) = at(1.5, 19.0);
            let rod = drawn("rod", &[(x + r, y, Some((x, y, true)))], -1.0, 7.0).unwrap();
            let volume = |op| {
                let both = boolean(&plate, &rod, op).unwrap();
                assert_eq!(both.fit, 1e-9);
                both.measure().unwrap().volume.value
            };
            let (cut, common) = (volume(Op::Difference), volume(Op::Intersection));
            close(cut + common, own, 1e-11, "plate in two");
            close(
                volume(Op::Union),
                own + 7.0 * PI * r * r - common,
                1e-11,
                "union",
            );
        }
    }
}

/// A wall that lies on one of two that are almost in line belongs to the one that it
/// matches. On the other, the edge at its end would be far off, because the next wall
/// also starts at a small angle.
#[test]
fn a_wall_joins_the_closest_of_two_in_line() {
    let c = |x: f64, y: f64| [Var::from(x), Var::from(y)];
    let up = [0.0.into(), 0.0.into(), 30.0.into()];
    let make = |p: &[Point2]| extrude("part", &Frame::ground(), &[polygon(p)], &up).unwrap();
    for (bend, tilt) in [(3e-3, 5e-7), (1e-2, 5e-7), (3e-3, 2e-7)] {
        // Over the second plate, from left to right: a long wall, a short one, and one
        // that turns away a little.
        let above = make(&[
            c(-41.0, 40.0 * tilt),
            c(-1.0, 0.0),
            c(0.0, 0.0),
            c(3.0, 3.0 * bend),
            c(3.0, 2.0),
            c(-41.0, 2.0),
        ]);
        // They are too far apart for the finest fit.
        let gap = -5e-7;
        let below = make(&[c(-1.0, gap), c(-1.0, -40.0), c(2.0, -40.0), c(0.0, 0.0)]);
        let volume = |s: &Solid| s.measure().unwrap().volume.value;
        let both = with_fit(1e-6, || boolean(&above, &below, Op::Union)).unwrap();
        assert!(both.fit > 1e-9);
        close(
            volume(&both),
            volume(&above) + volume(&below),
            1e-6,
            "plates",
        );
    }
}

/// The walls inside a chamfered block run along the chamfers too, also where a face
/// beside a chamfer is open.
#[test]
fn chamfered_blocks_are_hollowed() {
    let ([a, b, h], w, t) = ([40.0, 26.0, 18.0], 5.0, 1.5);
    let slant = t * 2.0_f64.sqrt();
    let part = block("block", [a, b, h].map(Var::from)).unwrap();
    let edge = |s: &Solid, p: [f64; 3]| s.edge_near(&p).unwrap();
    let hollow = |s: &Solid, open: [f64; 3], facing: [f64; 3]| {
        let face = s.face_near(&open, Some(&facing)).unwrap();
        let shell = s.shelled("wall", &Var::from(t), &[face]).unwrap();
        shell.measure().unwrap().volume.value
    };
    let (up, down) = ([0.0, 0.0, 1.0], [0.0, 0.0, -1.0]);
    let (top, bottom) = ([18.0, 13.0, h], [18.0, 13.0, 0.0]);

    let one = [edge(&part, [a, 13.0, h])];
    let one = part.blended("cut", &one, &Shape::Flat(w.into())).unwrap();
    let all = (a * h - w * w / 2.0) * b;
    let room = |leg: f64| ((a - 2.0 * t) * (h - t) - leg * leg / 2.0) * (b - 2.0 * t);
    let leg = w - 2.0 * t + slant;
    close(hollow(&one, bottom, down), all - room(leg), 1e-12, "bottom");
    close(hollow(&one, top, up), all - room(leg + t), 1e-12, "top");

    // Four faces meet at each corner of the chamfers.
    let four = [[a, 13.0, h], [0.0, 13.0, h], [20.0, 0.0, h], [20.0, b, h]];
    let four = four.map(|p| edge(&part, p));
    let four = part.blended("cut", &four, &Shape::Flat(w.into())).unwrap();
    let volume =
        |a: f64, b: f64, h: f64, w: f64| a * b * h - (a + b) * w * w + 4.0 / 3.0 * w.powi(3);
    let all = volume(a, b, h, w);
    let room = volume(a - 2.0 * t, b - 2.0 * t, h - t, leg);
    close(hollow(&four, bottom, down), all - room, 1e-12, "four");
}

/// A fillet that runs around rounded corners may be almost as large as they are.
#[test]
fn rims_round_corners_little_larger_than_their_fillet() {
    let ([a, b, h], corner) = ([40.0, 26.0, 18.0], 5.0);
    let part = block("block", [a, b, h].map(Var::from)).unwrap();
    let upright = part.edges_along(&[0.0, 0.0, 1.0], 1e-6).unwrap();
    let part = part.blended("side", &upright, &Shape::Round(corner.into()));
    let part = part.unwrap();
    let rim = part.edge_near(&[20.0, 0.0, h]).unwrap();
    for share in [0.3, 0.6, 2.0 / 3.0, 0.8, 0.95] {
        let r = share * corner;
        let done = part
            .blended("rim", &[rim], &Shape::Round(r.into()))
            .unwrap();
        let level = |inset: f64| {
            let round = (corner - inset).powi(2);
            (a - 2.0 * inset) * (b - 2.0 * inset) - (4.0 - PI) * round
        };
        let slice = |turn: f64| level(r - r * turn.cos()) * r * turn.cos();
        let volume = level(0.0) * (h - r) + integral(0.0, 0.5 * PI, slice);
        let what = format!("share {share}");
        close(done.measure().unwrap().volume.value, volume, 1e-10, &what);
    }
}

/// A cut that ends on a face from behind, along a line, leaves a slit without width in
/// that face. The part is whole there.
#[test]
fn cuts_that_just_reach_a_face_are_right() {
    let ([a, b, h], long) = ([40.0, 26.0, 18.0], 12.0);
    let part = block("block", [a, b, h].map(Var::from)).unwrap();
    let round = cylinder("rod", 9.0.into(), h.into()).unwrap();
    // The first corner is on the wall `x = 0`, and the others are inside.
    let wedge = |y: f64, z: f64| {
        let corners = [(0.0, y), (11.0, y - 4.0), (14.0, y + 6.0)].map(|(x, y)| (x, y, None));
        drawn("wedge", &corners, z, long).unwrap()
    };
    let area = 0.5 * (11.0 * 6.0 + 4.0 * 14.0);
    for (what, z, inside) in [("within", 3.0, long), ("through", -2.0, 10.0)] {
        let cut = boolean(&part, &wedge(12.0, z), Op::Difference).unwrap();
        let volume = |s: &Solid| s.measure().unwrap().volume.value;
        close(volume(&cut), a * b * h - area * inside, 1e-12, what);
        // It can be worked on like any other.
        let less = boolean(&cut, &round, Op::Difference).unwrap();
        let both = boolean(&cut, &round, Op::Intersection).unwrap();
        close(volume(&less) + volume(&both), volume(&cut), 1e-10, what);
    }
}

/// An arc that touches the axis it turns about makes a ring that ends in a point there.
#[test]
fn arcs_that_touch_their_axis_turn_into_dimples() {
    let (wide, high) = (9.0, 12.0);
    let c = |x: f64, y: f64| line(&x.into(), &y.into());
    for (r, off) in [(2.0, 0.0), (1.9, 2e-16), (3.7, -4e-16)] {
        let centre = r + off;
        let top = |z: f64, turn: f64| Side {
            arc: Some(([centre, z - turn * r].map(Var::from), true)),
            ..c(
                if turn > 0.0 { r } else { 0.0 },
                if turn > 0.0 { z } else { z + r },
            )
        };
        // A dimple in the top, one in the bottom, and one in both.
        let lost = 2.0 * PI * r.powi(3) * (0.5 - PI / 4.0 + 1.0 / 3.0);
        for (above, below) in [(true, false), (false, true), (true, true)] {
            let mut ring = vec![];
            match below {
                true => ring.extend([top(0.0, -1.0), c(r, 0.0)]),
                false => ring.push(c(0.0, 0.0)),
            }
            ring.extend([c(wide, 0.0), c(wide, high)]);
            match above {
                true => ring.extend([top(high, 1.0), c(0.0, high - r)]),
                false => ring.push(c(0.0, high)),
            }
            let at = [0.0; 3].map(Var::from);
            let up = [0.0, 1.0, 0.0].map(Var::from);
            let turn = (2.0 * PI).into();
            let part = revolve("dish", &Frame::ground(), &ring, &at, &up, &turn).unwrap();
            let count = above as u8 as f64 + below as u8 as f64;
            let volume = PI * wide * wide * high - count * lost;
            let what = format!("radius {r}, above {above}, below {below}");
            close(part.measure().unwrap().volume.value, volume, 1e-12, &what);
            // Cut in two beside the points.
            let half = block("half", [20.0, 40.0, 40.0].map(Var::from)).unwrap();
            let half = half.moved(
                [0.0, 0.0, 1.0],
                0.0.into(),
                [0.3, -20.0, -20.0].map(Var::from),
            );
            let piece = |op| {
                boolean(&part, &half, op)
                    .unwrap()
                    .measure()
                    .unwrap()
                    .volume
                    .value
            };
            let sum = piece(Op::Difference) + piece(Op::Intersection);
            close(sum, volume, 1e-10, &what);
        }
    }
}

/// A hollow that opens at the bottom of a slot leaves the walls beside the slot whole.
#[test]
fn hollows_open_at_the_bottom_of_a_slot() {
    let ([a, b, h], [d, s], t) = ([40.0, 26.0, 18.0], [15.0, 6.0], 1.5);
    let part = block("block", [a, b, h].map(Var::from)).unwrap();
    let slot = block("slot", [d + 1.0, s, h + 2.0].map(Var::from)).unwrap();
    let slot = slot.moved(
        [0.0, 0.0, 1.0],
        0.0.into(),
        [a - d, 9.0, -1.0].map(Var::from),
    );
    let part = boolean(&part, &slot, Op::Difference).unwrap();
    let bottom = part
        .face_near(&[a - d, 12.0, 9.0], Some(&[1.0, 0.0, 0.0]))
        .unwrap();
    let shell = part.shelled("wall", &Var::from(t), &[bottom]).unwrap();
    let room = (a - 2.0 * t) * (b - 2.0 * t) - (d - t) * (s + 2.0 * t);
    let volume = (a * b - d * s) * h - room * (h - 2.0 * t);
    close(
        shell.measure().unwrap().volume.value,
        volume,
        1e-12,
        "shell",
    );
}

/// A round ends at the wall beside it, also where a step of the search for that place
/// lands right on the wall.
#[test]
fn rounds_end_where_a_step_lands_on_the_wall() {
    // The search goes by an eighth of the radius. Along this slope it takes twelve steps
    // back from the corner to the wall. Further from the origin, places are often equal.
    let volume = |r: f64, far: f64| {
        let corners = [(0.0, 0.0), (38.0, 0.0), (14.0, 16.0), (0.0, 16.0)];
        let corners = corners.map(|(x, y)| (x, y + far, None));
        let part = drawn("lean", &corners, 0.0, 9.0).unwrap();
        let edges = [[26.0, 8.0 + far, 9.0], [38.0, far, 4.0]];
        let edges = edges.map(|p| part.edge_near(&p).unwrap());
        let round = part.blended("rim", &edges, &Shape::Round(r.into()));
        round.map(|s| s.measure().unwrap().volume.value)
    };
    for k in 0..40 {
        let r = 0.7 + 0.0187 * k as f64;
        let [here, near, away] = [0.0, 16.0, 100.0].map(|far| volume(r, far).unwrap());
        close(near, here, 1e-12, "a little away");
        close(away, here, 1e-12, "further away");
    }
}

/// The smaller or larger part of a disc on one side of the axis, turned about it. A cut
/// or a turn can end exactly at the points where the arc meets the axis.
#[test]
fn an_arc_from_axis_to_axis_can_be_turned_and_cut() {
    let axis = |k: usize| [0, 1, 2].map(|i| Var::from((i == k) as u8 as f64));
    let make = |p: &[Var], angle: Var| {
        let frame = Frame {
            origin: axis(3),
            x: axis(0),
            y: axis(2),
        };
        let [c, r] = [0, 1].map(|k| p[k].clone());
        let high = (r.clone() * r - c.clone() * c.clone()).sqrt();
        let ring = [
            Side::arc([0.0.into(), -high.clone()], [c, 0.0.into()], true),
            Side::line([0.0.into(), high]),
        ];
        revolve("body", &frame, &ring, &axis(3), &axis(2), &angle)
    };
    for c in [-0.5, 0.5, 1.5] {
        let r = 2.0;
        // The profile's area and moment, the arc's moment, and their rates with `r`.
        let (t, h) = (PI - f64::acos(c / r), f64::sqrt(r * r - c * c));
        let area = r * r * t + c * h;
        let moment = c * area + 2.0 / 3.0 * h.powi(3);
        let wall = 2.0 * r * (c * t + h);
        let values = [c, r];
        for angle in [0.7, 0.5 * PI, PI, 4.0, 2.0 * PI] {
            let what = format!("centre {c}, turned by {angle}");
            let p = Var::parameters(&[c, r, angle]);
            let part = make(&p, p[2].clone()).unwrap();
            let m = part.measure().unwrap();
            let whole = angle == 2.0 * PI;
            let ends = if whole { 0.0 } else { 2.0 * area };
            close(m.volume.value, angle * moment, 1e-9, &what);
            close(m.area.value, angle * wall + ends, 1e-9, &what);
            let grown = [area, wall];
            for k in 0..2 {
                close(m.volume.gradient[k].unwrap(), angle * grown[k], 1e-8, &what);
            }
            if !whole {
                close(m.volume.gradient[2].unwrap(), moment, 1e-8, &what);
                close(m.area.gradient[2].unwrap(), wall, 1e-8, &what);
            }
            part.mesh(24).unwrap();
        }
        let part = make(&values.map(Var::from), (2.0 * PI).into()).unwrap();
        let block = |x: Var, y: Var| {
            let at = [x, y, Var::from(-10.0)];
            let b = block("cut", [10.0, 10.0, 20.0].map(Var::from)).unwrap();
            b.moved([0.0, 0.0, 1.0], 0.0.into(), at)
        };
        let d = Var::parameters(&[0.0, 0.0]);
        let [half, quarter] = [Var::from(-5.0), d[0].clone()].map(|x| block(x, d[1].clone()));
        let all = 2.0 * PI * moment;
        for (tool, share) in [(half, 0.5), (quarter, 0.25)] {
            for (op, kept) in [(Op::Difference, 1.0 - share), (Op::Intersection, share)] {
                let what = format!("centre {c}, {op:?} of {share}");
                let s = boolean(&part, &tool, op).unwrap();
                let v = s.measure().unwrap().volume;
                close(v.value, kept * all, 1e-9, &what);
                // The tool leaves through the middle of the body.
                let sign = if op == Op::Difference { 1.0 } else { -1.0 };
                let section = 2.0 * area * 2.0 * share;
                close(v.gradient[1].unwrap(), sign * section, 1e-8, &what);
                s.mesh(24).unwrap();
            }
        }
    }
}

/// A long wall does not move to a short one that happens to lie closer to a third.
#[test]
fn a_long_wall_stays_where_it_is() {
    let c = |x: f64, y: f64| [Var::from(x), Var::from(y)];
    let up = [0.0.into(), 0.0.into(), 30.0.into()];
    let make = |p: &[Point2]| extrude("part", &Frame::ground(), &[polygon(p)], &up).unwrap();
    let (bend, tilt) = (1e-3, 1e-6);
    let above = make(&[
        c(-41.0, 40.0 * tilt),
        c(-1.0, 0.0),
        c(0.0, 0.0),
        c(3.0, 3.0 * bend),
        c(3.0, 2.0),
        c(-41.0, 2.0),
    ]);
    // In line with the short wall.
    let below = make(&[c(-5.0, 0.0), c(-5.0, -40.0), c(2.0, -40.0), c(0.0, 0.0)]);
    let volume = |s: &Solid| s.measure().unwrap().volume.value;
    let both = with_fit(1e-6, || boolean(&above, &below, Op::Union)).unwrap();
    let sum = volume(&above) + volume(&below);
    close(volume(&both), sum, 3e-7, "plates");
}

/// Two cuts round the corners of a block with cylinders that almost coincide. The edge
/// that one leaves runs along the other cylinder, but beside its face.
#[test]
fn an_edge_beside_a_face_of_its_surface_is_clear() {
    let c = |x: f64, y: f64| [Var::from(x), Var::from(y)];
    let line = |p: [f64; 2]| line(&p[0].into(), &p[1].into());
    let (a, h) = (10.0, 7.0);
    let part = block("block", [2.0 * a, 2.0 * a, h].map(Var::from)).unwrap();
    let mut made = part;
    let mut left = 4.0 * a * a * h;
    for (r, up) in [(10.02, false), (10.02 + 1e-7, true)] {
        // The round starts and ends where it leaves the block.
        let half = f64::sqrt(r * r - a * a);
        let center = c(a, a);
        let (low, high) = (a - half, a + half);
        let from = |p: [f64; 2]| Side {
            arc: Some((center.clone(), !up)),
            ..line(p)
        };
        let ring = if up {
            vec![
                from([0.0, high]),
                line([low, 2.0 * a]),
                line([low, 21.0]),
                line([-1.0, 21.0]),
                line([-1.0, high]),
            ]
        } else {
            vec![
                from([0.0, low]),
                line([low, 0.0]),
                line([low, -1.0]),
                line([-1.0, -1.0]),
                line([-1.0, low]),
            ]
        };
        let long = [0.0.into(), 0.0.into(), h.into()];
        let tool = extrude("tool", &Frame::ground(), &[ring], &long).unwrap();
        made = boolean(&made, &tool, Op::Difference).unwrap();
        let sector = 0.5 * r * r * (PI / 2.0 - 2.0 * (half / r).asin());
        left -= (a * a - a * half - sector) * h;
    }
    close(
        made.measure().unwrap().volume.value,
        left,
        1e-9,
        "round corners",
    );
}

/// Walls that miss being tangent by the same small angle all along are offset as if
/// they were.
#[test]
fn walls_that_are_almost_tangent_all_along_become_shells() {
    let (l, w, t, h) = (20.0, 5.0, 1.0, 12.0);
    for miss in [1e-3, 2e-4, 0.0] {
        let flat = |x: f64, y: f64| line(&x.into(), &y.into());
        let round = arc(&l.into(), &0.0.into(), &(l - miss).into(), &w.into());
        let ring = vec![flat(0.0, 0.0), round, flat(l, 2.0 * w), flat(0.0, 2.0 * w)];
        let up = [0.0.into(), 0.0.into(), h.into()];
        let part = extrude("part", &Frame::ground(), &[ring], &up).unwrap();
        let top = part.face_near(&[3.0, 3.0, h], None).unwrap();
        let shell = with_fit(1e-6, || part.shelled("wall", &t.into(), &[top])).unwrap();
        // The length of the part at height `y` over its middle, summed up to `w`.
        let half = |r: f64, w: f64| {
            let round = w * (r * r - w * w).max(0.0).sqrt() + r * r * (w / r).min(1.0).asin();
            2.0 * w * (l - miss) + round
        };
        let r = w.hypot(miss);
        let inner = half(r - t, w - t) - 2.0 * t * (w - t);
        let exact = half(r, w) * h - inner * (h - t);
        close(shell.measure().unwrap().volume.value, exact, 1e-6, "shell");
    }
}

/// What runs inside `with_fit` can tell how loosely it may heal its input.
#[test]
fn the_fit_that_is_tried_can_be_read() {
    let tried = std::cell::RefCell::new(vec![]);
    let made = with_fit(1e-6, || {
        tried.borrow_mut().push(fit_now());
        if fit_now() < 5e-8 {
            Err(())
        } else {
            Ok(())
        }
    });
    assert!(made.is_ok());
    assert_eq!(*tried.borrow(), [1e-9, 1e-8, 1e-7]);
    assert_eq!(fit_now(), 1e-9);
}

/// A rod sticks out of both sides of a block, by so little that the circle where it
/// leaves the top hardly leaves the space around the block. The circle is one ring
/// however the steps along it fall.
#[test]
fn rings_that_hardly_leave_the_block_are_followed_once() {
    let (long, high, r, from, len) = (98.0, 130.0, 28.0, 122.0, 22.0);
    for i in 0..150 {
        let share = 0.85 + 0.001 * i as f64;
        let d = share * r;
        let part = block("block", [long, 2.0 * d, high].map(Var::from)).unwrap();
        let rod = cylinder("rod", r.into(), len.into()).unwrap();
        let at = [0.5 * long, d, from].map(Var::from);
        let rod = rod.moved([0.0, 0.0, 1.0], 0.0.into(), at);
        let both = boolean(&part, &rod, Op::Union).unwrap();
        // The rod between the sides of the block.
        let inside = 2.0 * r * r * (share.asin() + share * (1.0 - share * share).sqrt());
        let exact = long * 2.0 * d * high + PI * r * r * len - inside * (high - from);
        close(both.measure().unwrap().volume.value, exact, 1e-9, "volume");
    }
}
