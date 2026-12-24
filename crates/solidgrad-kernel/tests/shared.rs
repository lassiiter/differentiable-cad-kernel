//! Features that share a freeform face, against the same part made in one go.

#[path = "common/rates.rs"]
mod rates;

use rates::rates_match;
use solidgrad_kernel::*;

fn c(v: f64) -> Var {
    v.into()
}

fn ground(z: f64) -> Frame {
    let mut frame = Frame::ground();
    frame.origin[2] = c(z);
    frame
}

/// A smooth outline that `p` stretches.
fn egg(p: &Var) -> Vec<Side> {
    let at = [
        [6.0, 0.0],
        [2.0, 4.0],
        [-4.0, 3.0],
        [-5.0, -2.0],
        [1.0, -4.0],
    ];
    let points = at.map(|q| [p.clone() * c(q[0]), c(q[1])]);
    vec![Side::around(&points).unwrap()]
}

fn wall(p: &Var, from: f64, height: Var) -> Solid {
    extrude("egg", &ground(from), &[egg(p)], &[c(0.0), c(0.0), height]).unwrap()
}

#[test]
fn walls_of_one_outline_run_on() {
    // The second starts on top of the first, or beside it, and is lower or far higher.
    let cases = [(2.0, 1.0), (1.0, 2.0), (2.0, 0.05), (0.05, 40.0)];
    for (low, high) in cases {
        for start in [low, 0.4 * low, 0.0] {
            for op in [Op::Union, Op::Difference, Op::Intersection] {
                let a = wall(&c(1.0), 0.0, c(low));
                let b = wall(&c(1.0), start, c(high));
                let area = a.measure().unwrap().volume.value / low;
                let end = start + high;
                let length = match op {
                    Op::Union => low.max(end),
                    Op::Difference => low - (low.min(end) - start),
                    Op::Intersection => low.min(end) - start,
                };
                let s = boolean(&a, &b, op);
                let s = s.unwrap_or_else(|e| panic!("{low} {high} {start} {op:?}: {e}"));
                let m = s.measure().unwrap();
                assert!(
                    (m.volume.value / area - length).abs() < 1e-9 * (low + high),
                    "{low} {high} {start} {op:?}: {} {length}",
                    m.volume.value / area
                );
            }
        }
    }
}

/// A block under a part of a curve of degree three, from `t` to `to` along it.
fn under(p: &[Var], t: f64, to: f64, height: Var) -> Solid {
    let poles = [
        [c(0.0), p[0].clone()],
        [c(3.0), c(7.0)],
        [c(6.0), c(1.0)],
        [c(10.0), c(4.0)],
    ];
    // The poles of the part, by mixing the ends in turn.
    let pole = |k: usize| -> Point2 {
        let mut q = poles.clone();
        for level in 0..3 {
            let s = if level < k { to } else { t };
            for i in 0..3 - level {
                let mix = |d: usize| q[i][d].clone() * c(1.0 - s) + q[i + 1][d].clone() * c(s);
                q[i] = [mix(0), mix(1)];
            }
        }
        q[0].clone()
    };
    let [a, b, d, e] = [0, 1, 2, 3].map(pole);
    let sides = vec![
        Side::line([a[0].clone(), c(-1.0)]),
        Side::line([e[0].clone(), c(-1.0)]),
        Side::bezier(e, vec![d, b]),
        Side::line(a),
    ];
    extrude("block", &ground(0.0), &[sides], &[c(0.0), c(0.0), height]).unwrap()
}

#[test]
fn parts_of_one_curve_run_on() {
    // Side by side, overlapping, one within the other, and of other heights.
    let whole = |p: &[Var]| Ok(under(p, 0.0, 1.0, c(2.0)));
    let at = [3.0];
    let all = rates_match(&whole, &at, 1e-8).volume;
    for parts in [
        [(0.0, 0.5), (0.5, 1.0)],
        [(0.3, 1.0), (0.0, 0.7)],
        [(0.0, 1.0), (0.2, 0.6)],
        [(0.2, 0.6), (0.0, 1.0)],
        [(0.0, 0.1), (0.1, 1.0)],
    ] {
        let make = |p: &[Var]| {
            let [a, b] = parts.map(|(t, to)| under(p, t, to, c(2.0)));
            boolean(&a, &b, Op::Union)
        };
        let s = make(&Var::parameters(&at)).unwrap_or_else(|e| panic!("{parts:?}: {e}"));
        assert_eq!((s.faces.len(), s.edges.len()), (6, 12), "{parts:?}");
        let m = rates_match(&make, &at, 1e-7);
        let off = [
            m.volume.value - all.value,
            m.volume.gradient[0].unwrap() - all.gradient[0].unwrap(),
        ];
        assert!(off.iter().all(|x| x.abs() < 1e-8), "{parts:?}: {off:?}");
        let low = |p: &[Var]| {
            let [(a, b), (d, e)] = parts;
            let parts = [under(p, a, b, c(2.0)), under(p, d, e, p[1].clone())];
            boolean(&parts[0], &parts[1], Op::Union)
        };
        rates_match(&low, &[3.0, 1.2], 1e-6);
    }
}

#[test]
fn walls_that_part_give_no_wrong_rates() {
    // Each half has its own outline. They agree now, and their volumes just add up.
    let make = |p: &[Var]| {
        let (a, b) = (wall(&p[0], 0.0, c(2.0)), wall(&p[1], 2.0, c(1.0)));
        boolean(&a, &b, Op::Union)
    };
    let m = make(&Var::parameters(&[1.0, 1.0]))
        .unwrap()
        .measure()
        .unwrap();
    for (rate, height) in m.volume.gradient.iter().zip([2.0, 1.0]) {
        // The area of the outline is in proportion to the parameter.
        let exact = m.volume.value / 3.0 * height;
        assert!(
            rate.is_none_or(|r| (r - exact).abs() < 1e-8),
            "{rate:?} {exact}"
        );
    }
}

#[test]
fn shared_walls_can_be_cut_and_scaled() {
    let make = |p: &[Var]| {
        let stem = boolean(
            &wall(&p[0], 0.0, c(2.0)),
            &wall(&p[0], 2.0, p[1].clone()),
            Op::Union,
        )?;
        let drill = cylinder("drill", c(0.5), c(20.0))?;
        let drill = drill.moved([1.0, 0.0, 0.0], c(1.5), [c(0.5), c(9.0), c(2.0)]);
        let s = boolean(&stem, &drill, Op::Difference)?;
        let axis = |k: usize, by: Var| {
            let mut out = [c(0.0), c(0.0), c(0.0)];
            out[k] = by;
            out
        };
        s.mapped(&Affine {
            axes: [axis(0, c(1.0)), axis(1, p[2].clone()), axis(2, c(1.0))],
            shift: axis(0, c(0.0)),
        })
    };
    rates_match(&make, &[1.0, 1.5, 1.2], 1e-6);
}
