//! Faces moved, offset and drafted, against closed forms and rebuilt parts.

#[path = "common/rates.rs"]
mod rates;

use rates::rates_match;
use solidgrad_kernel::*;
use std::f64::consts::PI;

fn fixed(v: [f64; 3]) -> [Var; 3] {
    v.map(Var::from)
}

/// Faces whose outward normal near their middle leans towards `way`.
fn facing(s: &Solid, way: [f64; 3]) -> usize {
    let hits: Vec<usize> = (0..s.faces.len())
        .filter(|f| {
            let f = &s.faces[*f];
            let shape = &s.surfaces[f.surface].shape;
            let along: f64 = (0..3).map(|k| shape.z[k] * f.sense * way[k]).sum();
            shape.kind == Kind::Plane && along > 1.0 - 1e-9
        })
        .collect();
    assert_eq!(hits.len(), 1);
    hits[0]
}

fn of_kind(s: &Solid, kind: Kind) -> Vec<usize> {
    let is = |f: &usize| s.surfaces[s.faces[*f].surface].shape.kind == kind;
    (0..s.faces.len()).filter(is).collect()
}

fn volume(s: Solid) -> f64 {
    s.measure().unwrap().volume.value
}

/// All faces but the flat ones that look up or down.
fn walls(s: &Solid) -> Vec<usize> {
    let level = |f: &usize| {
        let shape = &s.surfaces[s.faces[*f].surface].shape;
        shape.kind != Kind::Plane || shape.z[2].abs() < 0.9
    };
    (0..s.faces.len()).filter(level).collect()
}

fn up(neutral: f64, angle: Var) -> Draft {
    Draft {
        pull: fixed([0.0, 0.0, 1.0]),
        neutral: fixed([0.0, 0.0, neutral]),
        angle,
    }
}

/// Volume and its rates, against a closed form and its central differences.
fn check(
    what: &str,
    values: &[f64],
    part: impl Fn(&[Var]) -> Result<Solid>,
    exact: impl Fn(&[f64]) -> f64,
) {
    let m = part(&Var::parameters(values)).unwrap().measure().unwrap();
    let want = exact(values);
    let off = (m.volume.value / want - 1.0).abs();
    assert!(off < 1e-9, "{what}: {} is not {want}", m.volume.value);
    for k in 0..values.len() {
        let at = |h: f64| {
            let mut v = values.to_vec();
            v[k] += h;
            exact(&v)
        };
        let h = 1e-4;
        let slope = (8.0 * (at(h) - at(-h)) - at(2.0 * h) + at(-2.0 * h)) / (12.0 * h);
        let got = m.volume.gradient.get(k).copied().flatten().unwrap();
        let off = (got - slope).abs() / slope.abs().max(1e-3 * want);
        assert!(off < 1e-7, "{what}: rate {k} is {got}, not {slope}");
    }
}

fn integral(from: f64, to: f64, f: impl Fn(f64) -> f64) -> f64 {
    let n = 2000;
    let h = (to - from) / n as f64;
    let w = |i: usize| [1.0, 4.0, 2.0][if i == 0 || i == n { 0 } else { 2 - i % 2 }];
    (0..=n).map(|i| w(i) * f(from + i as f64 * h)).sum::<f64>() * h / 3.0
}

fn around(a: f64, b: f64) -> f64 {
    integral(0.0, 2.0 * PI, |t| (a * t.sin()).hypot(b * t.cos()))
}

#[test]
fn drafted_boxes_are_frustums() {
    for angle in [0.1, 0.0, -0.2] {
        let part = |p: &[Var]| {
            let b = block("b", [p[0].clone(), p[1].clone(), p[2].clone()])?;
            b.drafted("d", &walls(&b), &up(3.0, p[3].clone()))
        };
        let exact = |p: &[f64]| {
            let side = |w: f64, z: f64| w - 2.0 * (z - 3.0) * p[3].tan();
            integral(0.0, p[2], |z| side(p[0], z) * side(p[1], z))
        };
        check("box", &[20.0, 30.0, 10.0, angle], part, exact);
    }
}

#[test]
fn a_draft_angle_is_measured_from_the_pull() {
    let b = block("b", fixed([20.0, 30.0, 10.0])).unwrap();
    let once = b.drafted("d", &walls(&b), &up(0.0, 0.1.into())).unwrap();
    let twice = once
        .drafted("e", &walls(&once), &up(0.0, 0.05.into()))
        .unwrap();
    let direct = b.drafted("d", &walls(&b), &up(0.0, 0.05.into())).unwrap();
    let [a, b] = [twice, direct].map(|s| s.measure().unwrap().volume.value);
    assert!((a - b).abs() < 1e-9 * a);
}

#[test]
fn round_walls_become_cones() {
    for angle in [0.15, 0.0, -0.1] {
        // The boss gets slimmer and the hole wider.
        let part = |p: &[Var]| {
            let bore = cylinder("bore", p[1].clone(), 40.0.into())?;
            let bore = bore.moved([0.0, 0.0, 1.0], 0.0.into(), fixed([1.0, 0.0, -5.0]));
            let c = cylinder("boss", p[0].clone(), p[2].clone())?;
            let c = boolean(&c, &bore, Op::Difference)?;
            c.drafted("d", &walls(&c), &up(4.0, p[3].clone()))
        };
        let exact = |p: &[f64]| {
            let r = |r: f64, z: f64, way: f64| (r + way * (z - 4.0) * p[3].tan()).powi(2);
            PI * integral(0.0, p[2], |z| r(p[0], z, -1.0) - r(p[1], z, 1.0))
        };
        check("boss", &[12.0, 4.0, 20.0, angle], part, exact);
    }
}

#[test]
fn a_cone_is_drafted_again_from_the_neutral_plane() {
    let part = |p: &[Var]| {
        let c = cone("c", p[0].clone(), p[1].clone(), 10.0.into())?;
        c.drafted("d", &walls(&c), &up(6.0, p[2].clone()))
    };
    let exact = |p: &[f64]| {
        let r = 0.4 * p[0] + 0.6 * p[1];
        PI * integral(0.0, 10.0, |z| (r - (z - 6.0) * p[2].tan()).powi(2))
    };
    check("cone", &[9.0, 7.0, 0.1], part, exact);
}

fn rounded(w: &Var, d: &Var, r: &Var, h: &Var) -> Result<Solid> {
    let zero = || Var::from(0.0);
    let line = |x: Var, y: Var| Side {
        start: [x, y],
        arc: None,
        spline: None,
    };
    let arc = |x: Var, y: Var, cx: Var, cy: Var| Side {
        start: [x, y],
        arc: Some(([cx, cy], true)),
        spline: None,
    };
    let (w, d, r) = (|| w.clone(), || d.clone(), || r.clone());
    let ring = vec![
        line(r(), zero()),
        arc(w() - r(), zero(), w() - r(), r()),
        line(w(), r()),
        arc(w(), d() - r(), w() - r(), d() - r()),
        line(w() - r(), d()),
        arc(r(), d(), r(), d() - r()),
        line(zero(), d() - r()),
        arc(zero(), r(), r(), r()),
    ];
    extrude(
        "plate",
        &Frame::ground(),
        &[ring],
        &[zero(), zero(), h.clone()],
    )
}

#[test]
fn smoothly_joined_walls_stay_smooth() {
    let part = |p: &[Var]| {
        let s = rounded(&p[0], &p[1], &p[2], &8.0.into())?;
        s.drafted("d", &walls(&s), &up(0.0, p[3].clone()))
    };
    let exact = |p: &[f64]| {
        integral(0.0, 8.0, |z| {
            let in_by = z * p[3].tan();
            let (w, d, r) = (p[0] - 2.0 * in_by, p[1] - 2.0 * in_by, p[2] - in_by);
            w * d - (4.0 - PI) * r * r
        })
    };
    check("rounded plate", &[30.0, 20.0, 4.0, 0.12], part, exact);
}

#[test]
fn freeform_and_slanted_walls_lean_all_the_way_round() {
    // The outline at each height runs beside the one on the neutral plane.
    let grown = |a: f64, b: f64, by: f64| PI * a * b + around(a, b) * by + PI * by * by;
    let part = |p: &[Var]| {
        let zero = || Var::from(0.0);
        let map = Affine {
            axes: [
                [p[0].clone(), zero(), zero()],
                [zero(), p[1].clone(), zero()],
                fixed([0.0, 0.0, 1.0]),
            ],
            shift: fixed([0.0; 3]),
        };
        let bar = cylinder("bar", 5.0.into(), 10.0.into())?.mapped(&map)?;
        bar.drafted("d", &walls(&bar), &up(2.0, p[2].clone()))
    };
    let exact = |p: &[f64]| {
        let (a, b) = (5.0 * p[0], 5.0 * p[1]);
        integral(0.0, 10.0, |z| grown(a, b, -(z - 2.0) * p[2].tan()))
    };
    check("elliptic bar", &[2.0, 1.2, 0.1], part, exact);

    // radius, tilt, draft
    let part = |p: &[Var]| {
        let plate = block("plate", fixed([40.0, 30.0, 8.0]))?;
        let hole = cylinder("hole", p[0].clone(), 60.0.into())?;
        let hole = hole.moved([1.0, 0.0, 0.0], 0.0.into(), fixed([0.0, 0.0, -30.0]));
        let hole = hole.moved([0.0, 1.0, 0.0], p[1].clone(), fixed([20.0, 15.0, 4.0]));
        let s = boolean(&plate, &hole, Op::Difference)?;
        s.drafted("d", &of_kind(&s, Kind::Cylinder), &up(3.0, p[2].clone()))
    };
    let exact = |p: &[f64]| {
        let a = p[0] / p[1].cos();
        9600.0 - integral(0.0, 8.0, |z| grown(a, p[0], (z - 3.0) * p[2].tan()))
    };
    check("slanted hole", &[4.0, 0.3, 0.1], part, exact);
    // An upright hole that can tip over still has all its rates.
    check("upright hole", &[4.0, 0.0, 0.1], part, exact);
}

/// The part of a solid between two level planes.
fn between(s: &Solid, low: &Var, high: &Var) -> Result<Solid> {
    let slab = block(
        "slab",
        [40.0.into(), 40.0.into(), high.clone() - low.clone()],
    )?;
    let by = [(-20.0).into(), (-20.0).into(), low.clone()];
    let slab = slab.moved([0.0, 0.0, 1.0], 0.0.into(), by);
    boolean(s, &slab, Op::Intersection)
}

#[test]
fn balls_and_rings_become_cones() {
    // radius, neutral height, draft, ends
    let half = |p: &[f64]| (p[0] * p[0] - p[1] * p[1]).sqrt();
    let lean = |p: &[f64], z: f64| (z - p[1]) * p[2].tan();
    for angle in [0.1, 0.0, -0.2] {
        let at = [3.0, 0.5, angle, -1.0, 2.0];
        let part = |p: &[Var]| {
            let s = between(&sphere("ball", p[0].clone())?, &p[3], &p[4])?;
            let up = Draft {
                neutral: [0.0.into(), 0.0.into(), p[1].clone()],
                ..up(0.0, p[2].clone())
            };
            s.drafted("d", &of_kind(&s, Kind::Sphere), &up)
        };
        let exact = |p: &[f64]| PI * integral(p[3], p[4], |z| (half(p) - lean(p, z)).powi(2));
        check("ball", &at, part, exact);
        let part = |p: &[Var]| {
            let s = between(&torus("ring", 8.0.into(), p[0].clone())?, &p[3], &p[4])?;
            let up = Draft {
                neutral: [0.0.into(), 0.0.into(), p[1].clone()],
                ..up(0.0, p[2].clone())
            };
            s.drafted("d", &of_kind(&s, Kind::Torus), &up)
        };
        let exact = |p: &[f64]| 32.0 * PI * integral(p[3], p[4], |z| half(p) - lean(p, z));
        check("ring", &at, part, exact);
    }
    // On a wider foot, which the cone covers.
    let part = |p: &[Var]| {
        let ball = between(&sphere("ball", p[0].clone())?, &(-1.0).into(), &2.0.into())?;
        let foot = cylinder("foot", 3.05.into(), 1.0.into())?;
        let foot = foot.moved([0.0, 0.0, 1.0], 0.0.into(), fixed([0.0, 0.0, -2.0]));
        let s = boolean(&ball, &foot, Op::Union)?;
        s.drafted("d", &of_kind(&s, Kind::Sphere), &up(0.5, p[1].clone()))
    };
    let exact = |p: &[f64]| {
        let p = [p[0], 0.5, p[1]];
        PI * (3.05f64.powi(2) + integral(-1.0, 2.0, |z| (half(&p) - lean(&p, z)).powi(2)))
    };
    check("ball on a foot", &[3.0, 0.1], part, exact);
    // A round top is no wall, and half a ring has two.
    let round = [
        sphere("ball", 3.0.into()),
        torus("ring", 8.0.into(), 3.0.into()),
    ];
    for s in round {
        let s = between(&s.unwrap(), &0.0.into(), &10.0.into()).unwrap();
        assert!(s.drafted("d", &walls(&s), &up(1.0, 0.1.into())).is_err());
    }
}

#[test]
fn a_ring_can_lean_to_one_side() {
    let part = |p: &[Var]| {
        let s = between(
            &torus("ring", 8.0.into(), p[0].clone())?,
            &(-1.0).into(),
            &1.0.into(),
        )?;
        let (sin, cos) = p[2].clone().sin_cos();
        let pull = [sin, 0.0.into(), cos];
        let lean = Draft {
            pull,
            ..up(0.5, p[1].clone())
        };
        s.drafted("d", &of_kind(&s, Kind::Torus), &lean)
    };
    rates_match(&part, &[3.0, 0.1, 0.1], 1e-7);
    // All along the walls, the normal keeps its angle to the pull.
    let s = part(&[3.0, 0.1, 0.1].map(Var::from)).unwrap();
    let pull = [0.1f64.sin(), 0.0, 0.1f64.cos()];
    for f in s
        .faces
        .iter()
        .filter(|f| s.surfaces[f.surface].shape.kind == Kind::Spline)
    {
        for c in &f.loops[0] {
            let e = &s.edges[c.edge];
            for k in 0..5 {
                let t = e.range.0 + 0.2 * k as f64 * (e.range.1 - e.range.0);
                let p = s.sample(e, t).unwrap().p;
                let n = s.surfaces[f.surface].shape.project(&p).normal;
                let up: f64 = (0..3).map(|i| n[i] * pull[i] * f.sense).sum();
                assert!((up - 0.1f64.sin()).abs() < 1e-8, "{up}");
            }
        }
    }
}

fn drilled(x: &Var, r: &Var) -> Result<Solid> {
    let plate = block("plate", fixed([40.0, 30.0, 8.0]))?;
    let hole = cylinder("hole", r.clone(), 20.0.into())?;
    let at = [x.clone(), 15.0.into(), (-5.0).into()];
    let hole = hole.moved([0.0, 0.0, 1.0], 0.0.into(), at);
    boolean(&plate, &hole, Op::Difference)
}

fn shift(by: [Var; 3]) -> Placement {
    Placement::rotation(&fixed([0.0, 0.0, 1.0]), &0.0.into(), by)
}

#[test]
fn moving_a_face_is_like_changing_the_dimension() {
    let part = |p: &[Var]| {
        let s = drilled(&20.0.into(), &5.0.into())?;
        let s = s.offset_faces("a", &[facing(&s, [1.0, 0.0, 0.0])], &p[0])?;
        s.offset_faces("b", &of_kind(&s, Kind::Cylinder), &p[1])
    };
    let exact = |p: &[f64]| ((40.0 + p[0]) * 30.0 - PI * (5.0 - p[1]).powi(2)) * 8.0;
    check("offset faces", &[3.0, 1.0], part, exact);
    check("offset faces by nothing", &[0.0, 0.0], part, exact);

    let s = drilled(&20.0.into(), &5.0.into()).unwrap();
    let by = [Var::parameters(&[7.0])[0].clone(), 2.0.into(), 0.0.into()];
    let hole = of_kind(&s, Kind::Cylinder);
    let m = s.placed_faces("m", &hole, &shift(by)).unwrap();
    let want = drilled(&27.0.into(), &5.0.into())
        .unwrap()
        .measure()
        .unwrap();
    let got = m.measure().unwrap();
    assert!((got.volume.value - want.volume.value).abs() < 1e-8);
    // The hole keeps its name.
    let names = |s: &Solid| -> Vec<String> {
        let name = |f: &Face| s.surfaces[f.surface].name.clone();
        s.faces.iter().map(name).collect()
    };
    assert_eq!(names(&s), names(&m));
}

#[test]
fn a_rounded_end_can_be_pulled_out() {
    let part = |p: &[Var]| {
        let s = rounded(&30.0.into(), &20.0.into(), &4.0.into(), &8.0.into())?;
        let mut end: Vec<usize> = vec![facing(&s, [1.0, 0.0, 0.0])];
        let far = |f: &usize| s.surfaces[s.faces[*f].surface].shape.origin[0] > 15.0;
        end.extend(of_kind(&s, Kind::Cylinder).into_iter().filter(far));
        assert_eq!(end.len(), 3);
        // Without its rounds the end cannot move.
        assert!(s.offset_faces("a", &end[..1], &1.0.into()).is_err());
        s.placed_faces("a", &end, &shift([p[0].clone(), 0.0.into(), 0.0.into()]))
    };
    let exact = |p: &[f64]| ((30.0 + p[0]) * 20.0 - (4.0 - PI) * 16.0) * 8.0;
    check("rounded end", &[6.0], part, exact);
}

#[test]
fn a_face_can_be_turned() {
    let part = |p: &[Var]| {
        let b = block("b", fixed([20.0, 30.0, 10.0]))?;
        let top = facing(&b, [0.0, 0.0, 1.0]);
        // About the line through the middle of the top.
        let to = shift(fixed([-10.0, 0.0, -10.0])).then(&Placement::rotation(
            &fixed([0.0, 1.0, 0.0]),
            &p[0],
            fixed([10.0, 0.0, 12.0]),
        ));
        b.placed_faces("t", &[top], &to)
    };
    check("turned top", &[0.2], part, |_| 7200.0);
}

#[test]
fn faces_can_leave_the_part() {
    let s = drilled(&20.0.into(), &5.0.into()).unwrap();
    let hole = of_kind(&s, Kind::Cylinder);
    let go = |x: f64, y: f64, z: f64| s.placed_faces("m", &hole, &shift(fixed([x, y, z])));
    assert!(go(10.0, 0.0, 0.0).is_ok());
    // Over the side, and past it.
    let same = |x: f64| {
        let want = drilled(&(20.0 + x).into(), &5.0.into()).unwrap();
        let [got, want] = [go(x, 0.0, 0.0).unwrap(), want].map(volume);
        assert!((got - want).abs() < 1e-8, "{x}: {got} {want}");
    };
    [18.0, 24.0, 60.0].into_iter().for_each(same);
    let top = facing(&s, [0.0, 0.0, 1.0]);
    assert!(s.offset_faces("o", &[top], &(-7.0).into()).is_ok());
    // A round bar has no edge that shrinks to nothing first.
    let c = cylinder("c", 5.0.into(), 10.0.into()).unwrap();
    let top = facing(&c, [0.0, 0.0, 1.0]);
    assert!(c.offset_faces("o", &[top], &(-9.0).into()).is_ok());
    // A point, and a face square to the pull.
    let side = of_kind(&c, Kind::Cylinder);
    assert!(c.drafted("d", &side, &up(0.0, 0.6.into())).is_err());
    assert!(c.drafted("d", &[top], &up(0.0, 0.1.into())).is_err());
    assert!(c.drafted("d", &side, &up(0.0, 1.6.into())).is_err());
    assert!(c.drafted("d", &[], &up(0.0, 0.1.into())).is_err());
}

#[test]
fn hidden_collisions_are_found() {
    // A hollow ball shifted inside, through and out of its block.
    let b = block("b", fixed([20.0; 3])).unwrap();
    let ball = sphere("s", 5.0.into()).unwrap();
    let ball = ball.moved([0.0, 0.0, 1.0], 0.0.into(), fixed([10.0; 3]));
    let s = boolean(&b, &ball, Op::Difference).unwrap();
    let void = of_kind(&s, Kind::Sphere);
    let go = |x: f64| s.placed_faces("m", &void, &shift(fixed([x, 0.0, 0.0])));
    let whole = s.measure().unwrap().volume.value;
    assert!((go(4.0).unwrap().measure().unwrap().volume.value - whole).abs() < 1e-8);
    for x in [6.0, 10.0, 40.0] {
        let ball = sphere("s", 5.0.into()).unwrap();
        let ball = ball.moved([0.0, 0.0, 1.0], 0.0.into(), fixed([10.0 + x, 10.0, 10.0]));
        let want = volume(boolean(&b, &ball, Op::Difference).unwrap());
        let got = volume(go(x).unwrap());
        assert!((got - want).abs() < 1e-8, "{x}: {got} {want}");
    }
    // Two holes that pass each other inside, and then would meet there.
    let two = |r: f64| {
        let across = cylinder("a", r.into(), 40.0.into()).unwrap();
        let at = fixed([-10.0, 10.0, 6.0]);
        let across = across.moved([0.0, 1.0, 0.0], (0.5 * PI).into(), at);
        let along = cylinder("c", 3.0.into(), 40.0.into()).unwrap();
        let at = fixed([10.0, 30.0, 14.0]);
        let along = along.moved([1.0, 0.0, 0.0], (0.5 * PI).into(), at);
        let s = boolean(&b, &across, Op::Difference).unwrap();
        boolean(&s, &along, Op::Difference).unwrap()
    };
    let s = two(3.0);
    let holes = of_kind(&s, Kind::Cylinder);
    assert!(s.offset_faces("o", &holes[..1], &(-1.5).into()).is_ok());
    let wide = volume(s.offset_faces("o", &holes[..1], &(-2.5).into()).unwrap());
    let want = volume(two(5.5));
    assert!((wide - want).abs() < 1e-8, "{wide} {want}");
}

/// A block with an upright hole and a bore across it, which partly meet.
fn crossed(bore: f64) -> Solid {
    let hole = cylinder("hole", 3.45.into(), 40.0.into()).unwrap();
    let hole = hole.moved([0.0, 0.0, 1.0], 0.0.into(), fixed([13.82, 17.28, -10.0]));
    let across = cylinder("bore", 2.72.into(), 80.0.into()).unwrap();
    let at = fixed([-10.0, bore, 6.0]);
    let across = across.moved([0.0, 1.0, 0.0], (0.5 * PI).into(), at);
    let b = block("b", fixed([40.0, 30.0, 20.0])).unwrap();
    let b = boolean(&b, &hole, Op::Difference).unwrap();
    boolean(&b, &across, Op::Difference).unwrap()
}

#[test]
fn an_edge_that_changes_much_is_found() {
    let s = crossed(16.05);
    let bore: Vec<usize> = (0..s.faces.len())
        .filter(|f| s.surfaces[s.faces[*f].surface].name.starts_with("bore"))
        .collect();
    let go = |by: f64| s.placed_faces("m", &bore, &shift(fixed([0.0, by, 0.0])));
    let got = go(-4.8).unwrap().measure().unwrap().volume.value;
    let want = crossed(11.25).measure().unwrap().volume.value;
    assert!((got - want).abs() < 1e-7, "{got} {want}");
    // Then the two come apart, and an edge is gone.
    let got = volume(go(-8.0).unwrap());
    let want = volume(crossed(8.05));
    assert!((got - want).abs() < 1e-7, "{got} {want}");
}
