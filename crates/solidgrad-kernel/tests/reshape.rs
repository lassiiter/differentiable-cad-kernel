//! Moved walls that add, remove or join edges, against closed forms.

use solidgrad_kernel::*;
use std::f64::consts::PI;

type Part = Box<dyn Fn(&[Var]) -> Result<Solid>>;
type Exact = Box<dyn Fn(&[f64]) -> f64>;

fn fixed(v: [f64; 3]) -> [Var; 3] {
    v.map(Var::from)
}

fn at(s: Solid, by: [Var; 3]) -> Solid {
    s.moved([0.0, 0.0, 1.0], 0.0.into(), by)
}

fn shift(by: [Var; 3]) -> Placement {
    Placement::rotation(&fixed([0.0, 0.0, 1.0]), &0.0.into(), by)
}

fn boxed(size: [f64; 3]) -> Solid {
    block("box", size.map(Var::from)).unwrap()
}

/// All edges, or those along `way`.
fn edges(s: &Solid, way: Option<[f64; 3]>) -> Vec<usize> {
    match way {
        Some(way) => s.edges_along(&way, 1e-6).unwrap(),
        None => (0..s.edges.len()).collect(),
    }
}

fn every(s: &Solid, by: &Var) -> Result<Solid> {
    s.offset("o", &vec![by.clone(); s.faces.len()])
}

fn face(s: &Solid, p: [f64; 3], way: [f64; 3]) -> usize {
    s.face_near(&p, Some(&way)).unwrap()
}

fn of_kind(s: &Solid, kind: Kind) -> Vec<usize> {
    let is = |f: &usize| s.surfaces[s.faces[*f].surface].shape.kind == kind;
    (0..s.faces.len()).filter(is).collect()
}

const UP: [f64; 3] = [0.0, 0.0, 1.0];

/// A prism over a polygon in the plane `y = 0`, that long along `y`.
fn prism(corners: &[(f64, f64)], long: f64) -> Solid {
    let ring: Vec<Point2> = corners.iter().map(|c| [c.0.into(), c.1.into()]).collect();
    let frame = Frame {
        origin: fixed([0.0, long, 0.0]),
        x: fixed([1.0, 0.0, 0.0]),
        y: fixed([0.0, 0.0, 1.0]),
    };
    extrude(
        "prism",
        &frame,
        &[polygon(&ring)],
        &fixed([0.0, -long, 0.0]),
    )
    .unwrap()
}

fn cases() -> Vec<(&'static str, Vec<f64>, Part, Exact)> {
    let mut out: Vec<(&'static str, Vec<f64>, Part, Exact)> = vec![];
    let small = |t: f64| (40.0 - 2.0 * t) * (30.0 - 2.0 * t) * (20.0 - 2.0 * t);
    for (name, shape, which) in [
        ("one chamfer, thinner", Shape::Flat(1.0.into()), 1),
        ("one fillet, thinner", Shape::Round(1.0.into()), 1),
        ("four fillets, thinner", Shape::Round(1.0.into()), 4),
        ("all chamfers, thinner", Shape::Flat(1.0.into()), 12),
        ("all fillets, thinner", Shape::Round(1.0.into()), 12),
    ] {
        let part = move |p: &[Var]| {
            let b = boxed([40.0, 30.0, 20.0]);
            let on = match which {
                1 => vec![b.edge_near(&[40.0, 15.0, 20.0]).unwrap()],
                4 => edges(&b, Some(UP)),
                _ => edges(&b, None),
            };
            every(&b.blended("e", &on, &shape)?, &-p[0].clone())
        };
        out.push((
            name,
            vec![2.0],
            Box::new(part),
            Box::new(move |p| small(p[0])),
        ));
    }
    let boss = |p: &[Var]| {
        let b = boxed([40.0, 30.0, 20.0]);
        let c = at(
            cylinder("c", 2.0.into(), 12.0.into())?,
            fixed([20.0, 15.0, 13.0]),
        );
        every(&boolean(&b, &c, Op::Union)?, &-p[0].clone())
    };
    out.push((
        "boss, thinner",
        vec![3.0],
        Box::new(boss),
        Box::new(move |p| small(p[0])),
    ));
    let hole = |p: &[Var]| {
        let b = boxed([40.0, 30.0, 20.0]);
        let c = at(
            cylinder("c", 2.0.into(), 40.0.into())?,
            fixed([20.0, 15.0, -10.0]),
        );
        every(&boolean(&b, &c, Op::Difference)?, &p[0].clone())
    };
    out.push((
        "hole, thicker",
        vec![3.0],
        Box::new(hole),
        Box::new(move |p| small(-p[0])),
    ));
    let pocket = |p: &[Var]| {
        let b = boxed([40.0, 30.0, 20.0]);
        let c = at(boxed([4.0, 20.0, 40.0]), fixed([18.0, 5.0, 8.0]));
        every(&boolean(&b, &c, Op::Difference)?, &p[0].clone())
    };
    out.push((
        "pocket, thicker",
        vec![3.0],
        Box::new(pocket),
        Box::new(move |p| small(-p[0])),
    ));
    // Two blocks joined by a thin web come apart.
    let web = |p: &[Var]| {
        let ring = [
            (0.0, 0.0),
            (10.0, 0.0),
            (10.0, 4.0),
            (20.0, 4.0),
            (20.0, 0.0),
            (30.0, 0.0),
            (30.0, 12.0),
            (20.0, 12.0),
            (20.0, 6.0),
            (10.0, 6.0),
            (10.0, 12.0),
            (0.0, 12.0),
        ];
        every(&prism(&ring, 9.0), &-p[0].clone())
    };
    let left = |p: &[f64]| 2.0 * (10.0 - 2.0 * p[0]) * (12.0 - 2.0 * p[0]) * (9.0 - 2.0 * p[0]);
    out.push(("web, thinner", vec![1.5], Box::new(web), Box::new(left)));
    let roof = |p: &[Var]| {
        let s = prism(&[(0.0, 0.0), (20.0, 0.0), (14.0, 8.0), (6.0, 8.0)], 9.0);
        let top = face(&s, [10.0, 4.0, 8.0], UP);
        s.offset_faces("o", &[top], &p[0])
    };
    let ridge = |_: &[f64]| 0.5 * 20.0 * (10.0 * 8.0 / 6.0) * 9.0;
    out.push((
        "roof top past its ridge",
        vec![7.0],
        Box::new(roof),
        Box::new(ridge),
    ));
    let moved_hole = |p: &[Var]| {
        let b = boxed([40.0, 30.0, 20.0]);
        let c = at(
            cylinder("c", 5.0.into(), 40.0.into())?,
            fixed([20.0, 15.0, -10.0]),
        );
        let s = boolean(&b, &c, Op::Difference)?;
        let to = shift([p[0].clone(), 0.0.into(), 0.0.into()]);
        s.placed_faces("m", &of_kind(&s, Kind::Cylinder), &to)
    };
    let notch = |p: &[f64]| {
        let d = 20.0 - p[0];
        let gone = 25.0 * (d / 5.0).acos() - d * (25.0 - d * d).sqrt();
        (1200.0 - 25.0 * PI + gone) * 20.0
    };
    out.push((
        "hole over the side",
        vec![17.0],
        Box::new(moved_hole),
        Box::new(notch),
    ));
    let moved_boss = |p: &[Var]| {
        let b = boxed([40.0, 30.0, 20.0]);
        let c = at(boxed([10.0, 8.0, 12.0]), fixed([20.0, 11.0, 15.0]));
        let s = boolean(&b, &c, Op::Union)?;
        let walls = [
            face(&s, [20.0, 15.0, 24.0], [-1.0, 0.0, 0.0]),
            face(&s, [30.0, 15.0, 24.0], [1.0, 0.0, 0.0]),
        ];
        s.placed_faces("m", &walls, &shift([p[0].clone(), 0.0.into(), 0.0.into()]))
    };
    let same = |_: &[f64]| 24000.0 + 10.0 * 8.0 * 7.0;
    out.push((
        "boss over the side",
        vec![14.0],
        Box::new(moved_boss),
        Box::new(same),
    ));
    let pyramid = |p: &[Var]| {
        let b = boxed([20.0, 30.0, 40.0]);
        let walls: Vec<usize> = (0..6)
            .filter(|f| b.surfaces[b.faces[*f].surface].shape.z[2].abs() < 0.5)
            .collect();
        b.drafted(
            "d",
            &walls,
            &Draft {
                pull: fixed(UP),
                neutral: fixed([0.0; 3]),
                angle: p[0].clone(),
            },
        )
    };
    let hip = |p: &[f64]| {
        let h = 10.0 / p[0].tan();
        20.0 * 10.0 * h / 2.0 + 20.0 * 20.0 * h / 3.0
    };
    out.push((
        "block drafted to a ridge",
        vec![0.4],
        Box::new(pyramid),
        Box::new(hip),
    ));
    // Four faces meet at the tip, and part into a ridge.
    let tip = |p: &[Var]| {
        let a = prism(&[(0.0, 0.0), (20.0, 0.0), (10.0, 15.0)], 12.0);
        let b = prism(&[(0.0, 0.0), (12.0, 0.0), (6.0, 15.0)], 40.0);
        let b = b.moved(UP, (0.5 * PI).into(), fixed([30.0, 0.0, 0.0]));
        every(&boolean(&a, &b, Op::Intersection)?, &-p[0].clone())
    };
    let ridge = |p: &[f64]| {
        let t = p[0];
        // Half widths at each height.
        let (a, b) = ((10.0f64 / 15.0).atan(), (6.0f64 / 15.0).atan());
        let wide = |z: f64| 10.0 - z * a.tan() - t / a.cos();
        let deep = |z: f64| 6.0 - z * b.tan() - t / b.cos();
        let top = ((10.0 - t / a.cos()) / a.tan()).min((6.0 - t / b.cos()) / b.tan());
        let h = top - t;
        let f = |z: f64| 4.0 * wide(z) * deep(z);
        (f(t) + 4.0 * f(t + 0.5 * h) + f(top)) * h / 6.0
    };
    out.push((
        "tip of four faces",
        vec![1.0],
        Box::new(tip),
        Box::new(ridge),
    ));
    let rounded = |p: &[Var]| {
        let b = boxed([40.0, 30.0, 20.0]);
        let on: Vec<usize> = edges(&b, None)
            .into_iter()
            .filter(|e| {
                let e = &b.edges[*e];
                e.ends.unwrap().iter().all(|v| b.vertices[*v].p[2] > 19.0)
            })
            .collect();
        let s = b.blended("e", &on, &Shape::Round(3.0.into()))?;
        s.shelled("w", &p[0], &[face(&s, [20.0, 15.0, 20.0], UP)])
    };
    let rim = |p: &[f64]| {
        let round = |a: f64, b: f64, h: f64, r: f64| {
            let n = 2000;
            let slice = |k: usize| {
                let turn = 0.5 * PI * k as f64 / n as f64;
                let inset = r * (1.0 - turn.cos());
                let w = [1.0, 4.0, 2.0][if k == 0 || k == n { 0 } else { 2 - k % 2 }];
                w * (a - 2.0 * inset) * (b - 2.0 * inset) * r * turn.cos()
            };
            a * b * (h - r) + (0..=n).map(slice).sum::<f64>() * 0.5 * PI / n as f64 / 3.0
        };
        let t = p[0];
        let room = round(40.0 - 2.0 * t, 30.0 - 2.0 * t, 20.0 - 2.0 * t, 3.0 - t);
        round(40.0, 30.0, 20.0, 3.0) - room - 34.0 * 24.0 * t
    };
    out.push((
        "open at a rounded top",
        vec![1.0],
        Box::new(rounded),
        Box::new(rim),
    ));
    out
}

#[test]
fn edges_come_and_go() {
    for (name, values, part, exact) in cases() {
        let measured = |v: &[Var]| part(v).and_then(|s| s.measure());
        let m = measured(&Var::parameters(&values)).unwrap_or_else(|e| panic!("{name}: {e}"));
        let want = exact(&values);
        let off = m.volume.value / want - 1.0;
        assert!(off.abs() < 1e-9, "{name}: {} {want}", m.volume.value);
        // The formula gives the rate of the volume, and rebuilt parts those of the rest.
        let h = 1e-4;
        let steps = [h, -h, 2.0 * h, -2.0 * h];
        let central = |f: [f64; 4]| (8.0 * (f[0] - f[1]) - f[2] + f[3]) / (12.0 * h);
        let rate = |g: &Vec<Option<f64>>| g.first().copied().unwrap_or(Some(0.0)).unwrap();
        let got = rate(&m.volume.gradient);
        let slope = central(steps.map(|h| exact(&[values[0] + h])));
        assert!(
            (got - slope).abs() < 1e-7 * slope.abs().max(1.0),
            "{name}: {got} {slope}"
        );
        let around = steps.map(|h| measured(&[(values[0] + h).into()]).unwrap());
        let picks: [fn(&Measure) -> &_; 4] = [
            |m| &m.area,
            |m| &m.centroid[0],
            |m| &m.centroid[1],
            |m| &m.centroid[2],
        ];
        for (k, pick) in picks.into_iter().enumerate() {
            let got = rate(&pick(&m).gradient);
            let slope = central(std::array::from_fn(|i| pick(&around[i]).value));
            let small = 1e-6 * slope.abs().max(1.0);
            assert!((got - slope).abs() < small, "{name}, {k}: {got} {slope}");
        }
    }
}

/// A chamfer is lost if the walls beside it move first, but its own move keeps it.
#[test]
fn faces_that_come_back_are_kept() {
    // Along each edge a chamfer of leg `c` moves by `t`, as the faces beside it do.
    let left = |c: f64, t: f64| c - (2.0 - 2.0f64.sqrt()) * t;
    let part = |c: f64, t: f64| {
        let b = boxed([40.0, 30.0, 20.0]);
        let b = b
            .blended("e", &edges(&b, Some(UP)), &Shape::Flat(c.into()))
            .unwrap();
        every(&b, &(-t).into()).unwrap()
    };
    for (c, t) in [(1.5, 2.0), (2.0, 2.0), (3.0, 2.0), (1.0, 1.0)] {
        let cut = left(c, t);
        let area = (40.0 - 2.0 * t) * (30.0 - 2.0 * t) - 2.0 * cut * cut;
        let want = area * (20.0 - 2.0 * t);
        let s = part(c, t);
        let got = s.measure().unwrap().volume.value;
        assert!((got / want - 1.0).abs() < 1e-10, "{c} {t}: {got} {want}");
        assert_eq!(s.faces.len(), 10);
    }
}

/// Walls no thinner than the radius of a rounding have a sharp corner inside.
#[test]
fn shells_with_sharp_corners_inside() {
    let part = |r: f64, t: &Var, open: bool| {
        let b = boxed([40.0, 30.0, 20.0]);
        let s = b
            .blended("e", &edges(&b, Some(UP)), &Shape::Round(r.into()))
            .unwrap();
        let top = face(&s, [20.0, 15.0, 20.0], UP);
        s.shelled(
            "w",
            t,
            if open {
                std::slice::from_ref(&top)
            } else {
                &[]
            },
        )
    };
    for (r, t) in [(2.0, 2.0), (1.0, 2.0), (1.0, 3.5)] {
        for open in [true, false] {
            let s = part(r, &Var::parameters(&[t])[0], open).unwrap();
            let m = s.measure().unwrap();
            let deep = 20.0 - t * if open { 1.0 } else { 2.0 };
            let (a, b) = (40.0 - 2.0 * t, 30.0 - 2.0 * t);
            let want = (1200.0 - (4.0 - PI) * r * r) * 20.0 - a * b * deep;
            assert!((m.volume.value / want - 1.0).abs() < 1e-10, "{r} {t}");
            if r == t {
                continue;
            }
            let layers = if open { 1.0 } else { 2.0 };
            let rate = 2.0 * (a + b) * deep + layers * a * b;
            let got = m.volume.gradient[0].unwrap();
            assert!((got / rate - 1.0).abs() < 1e-10, "{r} {t}: {got} {rate}");
        }
    }
}

/// Moving several walls past others can mean more than one shape.
#[test]
fn unclear_moves_are_refused() {
    let b = boxed([15.0, 16.0, 28.0]);
    let step = at(boxed([13.0, 14.0, 5.0]), fixed([8.0, 7.0, 26.0]));
    let s = boolean(&b, &step, Op::Difference).unwrap();
    let walls = [
        face(&s, [8.0, 12.0, 27.0], [1.0, 0.0, 0.0]),
        face(&s, [12.0, 7.0, 27.0], [0.0, 1.0, 0.0]),
        face(&s, [12.0, 12.0, 26.0], UP),
    ];
    let go = |z: f64| s.placed_faces("m", &walls, &shift(fixed([-3.0, -2.0, z])));
    let got = go(-1.0).unwrap().measure().unwrap().volume.value;
    let want = 15.0 * 16.0 * 28.0 - 10.0 * 11.0 * 3.0;
    assert!((got - want).abs() < 1e-9, "{got} {want}");
    assert!(go(6.0).is_err());
    // A bump cannot hang over the edge of the face that it is on.
    let bump = at(boxed([4.0, 4.0, 4.0]), fixed([5.0, 5.0, 26.0]));
    let s = boolean(&b, &bump.renamed("bump"), Op::Union).unwrap();
    let of = |f: &usize| s.surfaces[s.faces[*f].surface].name.contains("bump");
    let sides: Vec<usize> = (0..s.faces.len()).filter(of).collect();
    assert_eq!(sides.len(), 5);
    let go = |x: f64| s.placed_faces("m", &sides, &shift(fixed([x, 0.0, 0.0])));
    assert!(go(5.0).is_ok());
    assert!(go(9.0).is_err());
}

/// A narrow step goes as a whole when the walls beside it move further than it is deep.
#[test]
fn narrow_steps_leave_nothing_behind() {
    // Lengths, corners, the way the walls move, and the exact volume then.
    type Blocks = [([f64; 3], [f64; 3]); 3];
    let cases: [(Blocks, f64, f64); 1] = [(
        [
            ([15.0, 38.0, 15.0], [0.0, 0.0, 0.0]),
            ([13.0, 11.0, 14.0], [7.0, 5.0, 12.5]),
            ([18.0, 18.0, 15.0], [7.5, 0.0, 11.0]),
        ],
        -3.2,
        3565.456,
    )];
    for (blocks, by, want) in cases {
        let mut parts = blocks.iter().enumerate().map(|(i, (size, corner))| {
            at(boxed(*size), fixed(*corner)).renamed(&format!("part {i}"))
        });
        let first = parts.next().unwrap();
        let s = parts.fold(first, |s, p| boolean(&s, &p, Op::Union).unwrap());
        let m = every(&s, &Var::parameters(&[by])[0])
            .unwrap()
            .measure()
            .unwrap();
        assert!((m.volume.value - want).abs() < 1e-9, "{}", m.volume.value);
        let rate = m.volume.gradient[0].unwrap();
        assert!(
            (rate - m.area.value).abs() < 1e-8,
            "{rate} {}",
            m.area.value
        );
    }
}
