//! Areas in which planes cut parts, against closed forms and rebuilds.

mod common;

use solidgrad_kernel::*;
use std::f64::consts::PI;

fn c(v: f64) -> Var {
    v.into()
}

/// A plane through a point, turned about the `y` axis by an angle in degrees.
fn plane(at: [Var; 3], tilt: Var) -> Frame {
    let (s, k) = (tilt * c(PI / 180.0)).sin_cos();
    Frame {
        origin: at,
        x: [k, c(0.0), -s],
        y: [0.0, 1.0, 0.0].map(c),
    }
}

fn close(a: f64, b: f64, tol: f64, what: &str) {
    assert!(
        (a - b).abs() <= tol * b.abs().max(1.0),
        "{what}: {a} against {b}"
    );
}

fn numbers(s: &Section) -> [&Quantity; 7] {
    let [x, y, z] = &s.centroid;
    let [a, b, d] = &s.spread;
    [&s.area, x, y, z, a, b, d]
}

/// Every number of a section and its rates, against rebuilds.
fn check(name: &str, values: &[f64], make: impl Fn(&[Var]) -> Result<Section>) -> Section {
    let at = |v: &[f64]| make(&Var::parameters(v)).unwrap();
    let own = at(values);
    let h = 1e-3;
    for k in 0..values.len() {
        let moved = |by: f64| {
            let mut v = values.to_vec();
            v[k] += by * h;
            at(&v)
        };
        let near = [-2.0, -1.0, 1.0, 2.0].map(moved);
        for (i, q) in numbers(&own).into_iter().enumerate() {
            let [a, b, d, e] = [0, 1, 2, 3].map(|j| numbers(&near[j])[i].value);
            let slope = (a - 8.0 * b + 8.0 * d - e) / (12.0 * h);
            let got = q.gradient[k].unwrap_or_else(|| panic!("{name} {i} has no rate {k}"));
            // The numbers are rounded in proportion to their size, and the step divides that.
            // Second moments share the size of the largest.
            let size = match i {
                0..=3 => q.value.abs(),
                _ => own.spread.iter().fold(0.0, |m, q| q.value.abs().max(m)),
            };
            let rounding = 1e-13 * size / h;
            assert!(
                (got - slope).abs() <= 1e-7 * slope.abs().max(1.0) + rounding,
                "{name} number {i} parameter {k}: {got} against {slope}"
            );
        }
    }
    own
}

/// Area inside the outline, by its corners.
fn outlined(s: &Section) -> f64 {
    let flat = |p: &[f64; 3]| {
        let d: [f64; 3] = std::array::from_fn(|i| p[i] - s.origin[i]);
        let dot = |a: &[f64; 3]| (0..3).map(|i| a[i] * d[i]).sum::<f64>();
        [dot(&s.x), dot(&s.y)]
    };
    let ring = |l: &Vec<[f64; 3]>| {
        let p: Vec<[f64; 2]> = l.iter().map(flat).collect();
        let next = |i: usize| p[(i + 1) % p.len()];
        let part = |i: usize| p[i][0] * next(i)[1] - p[i][1] * next(i)[0];
        0.5 * (0..p.len()).map(part).sum::<f64>()
    };
    s.loops.iter().map(ring).sum()
}

#[test]
fn a_tilted_cut_through_a_rod_is_an_ellipse() {
    let s = check("rod", &[5.0, 12.0, 30.0], |p| {
        let rod = cylinder("rod", p[0].clone(), c(40.0))?;
        rod.section(&plane([c(0.0), c(0.0), p[1].clone()], p[2].clone()), 256)
    });
    let (a, b) = (5.0, 5.0 / 30.0_f64.to_radians().cos());
    close(s.area.value, PI * a * b, 1e-11, "area");
    close(s.centroid[2].value, 12.0, 1e-11, "height");
    close(s.spread[0].value, PI / 4.0 * a * b.powi(3), 1e-11, "xx");
    close(s.spread[1].value, PI / 4.0 * a.powi(3) * b, 1e-11, "yy");
    close(s.spread[2].value, 0.0, 1e-9, "xy");
    assert_eq!(s.loops.len(), 1);
    close(outlined(&s), s.area.value, 1e-3, "outline");
}

#[test]
fn holes_and_separate_pieces_count() {
    // A plate with a slanted hole, cut across the hole and along it.
    let part = |p: &[Var]| {
        let mut all: Vec<Var> = [40.0, 30.0, 8.0].map(c).to_vec();
        all.extend([p[0].clone(), p[1].clone(), c(20.0), c(15.0)]);
        common::build("slanted_hole", &all)
    };
    let s = check("across", &[3.0, 25.0, 3.0], |p| {
        part(p)?.section(&plane([c(20.0), c(15.0), p[2].clone()], c(0.0)), 256)
    });
    let hole = PI * 9.0 / 25.0_f64.to_radians().cos();
    close(s.area.value, 1200.0 - hole, 1e-11, "area across");
    assert_eq!(s.loops.len(), 2);
    close(outlined(&s), s.area.value, 1e-3, "outline across");
    let s = check("along", &[3.0, 25.0, 14.0], |p| {
        let frame = Frame {
            origin: [c(0.0), p[2].clone(), c(0.0)],
            x: [1.0, 0.0, 0.0].map(c),
            y: [0.0, 0.0, 1.0].map(c),
        };
        part(p)?.section(&frame, 64)
    });
    let wide = 2.0 * 8.0_f64.sqrt() / 25.0_f64.to_radians().cos();
    close(s.area.value, 8.0 * (40.0 - wide), 1e-11, "area along");
    assert_eq!(s.loops.iter().map(Vec::len).collect::<Vec<_>>(), [4, 4]);
}

#[test]
fn curved_and_blended_parts_can_be_cut() {
    for (name, values) in [
        ("rounded_tee", &[8.0, 1.0][..]),
        ("rounded_tray", &[30.0, 4.0, 1.0]),
        ("uneven_round_chain", &[30.0, 7.0, 1.0, 4.0]),
        ("rounded_wavy_rim", &[12.0, 3.0, 4.0, 1.0]),
    ] {
        let middle = common::build(name, &Var::parameters(values)).unwrap();
        let at = middle.bounds.center().map(|x| c(x + 0.137));
        let s = check(name, values, |p| {
            common::build(name, p)?.section(&plane(at.clone(), c(20.0)), 256)
        });
        close(outlined(&s), s.area.value, 1e-3, name);
    }
}

#[test]
fn planes_that_miss_or_lie_on_faces() {
    let brick = block(
        "brick",
        Var::parameters(&[30.0, 20.0, 12.0]).try_into().unwrap(),
    )
    .unwrap();
    let level = |s: &Solid, z: f64| s.section(&plane([c(0.0), c(0.0), c(z)], c(0.0)), 32);
    for z in [-100.0, -0.5, 12.5, 100.0] {
        let s = level(&brick, z).unwrap();
        assert_eq!((s.area.value, s.loops.len()), (0.0, 0), "height {z}");
        assert_eq!(s.area.gradient, vec![Some(0.0); 3]);
    }
    assert!(level(&brick, 12.0).is_err());
    assert!(level(&brick, 0.0).is_err());
    let s = level(&brick, 1e-3).unwrap();
    close(s.area.gradient[0].unwrap(), 20.0, 1e-12, "width");
    close(s.area.gradient[1].unwrap(), 30.0, 1e-12, "depth");
    // Through an edge the area has a rate to each side, and no derivative.
    let sum = |a: &Solid, b: &Solid| boolean(a, b, Op::Union).unwrap();
    let up = |z: f64| plane([c(0.0), c(0.0), c(z)], c(0.0));
    let ring = [[0.0, 0.0], [10.0, 6.0], [0.0, 9.0]].map(|p| p.map(c));
    let side = Frame {
        origin: [0.0; 3].map(c),
        x: [1.0, 0.0, 0.0].map(c),
        y: [0.0, 0.0, 1.0].map(c),
    };
    let ridge = extrude("ridge", &side, &[polygon(&ring)], &[0.0, 8.0, 0.0].map(c)).unwrap();
    let z = Var::parameters(&[6.0]).remove(0);
    let s = ridge
        .section(&plane([c(0.0), c(0.0), z], c(0.0)), 32)
        .unwrap();
    close(s.area.value, 80.0, 1e-12, "ridge");
    assert_eq!(s.area.gradient, vec![None]);
    // A plane between two parts that do not touch.
    let far = brick.moved([0.0, 0.0, 1.0], c(0.0), [0.0, 0.0, 40.0].map(c));
    let both = sum(&brick, &far.renamed("2"));
    assert_eq!(both.section(&up(20.0), 32).unwrap().area.value, 0.0);
    close(
        both.section(&up(45.0), 32).unwrap().area.value,
        600.0,
        1e-13,
        "far",
    );
}
