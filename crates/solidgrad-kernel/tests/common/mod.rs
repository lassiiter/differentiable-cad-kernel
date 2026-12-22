//! The parts used to test the core.
#![allow(dead_code)]

use solidgrad_kernel::*;
use std::f64::consts::{FRAC_PI_2, PI};

const X: [f64; 3] = [1.0, 0.0, 0.0];
const Y: [f64; 3] = [0.0, 1.0, 0.0];

fn fixed(v: [f64; 3]) -> [Var; 3] {
    v.map(Var::from)
}
fn degrees(a: &Var) -> Var {
    a.clone() * Var::from(PI / 180.0)
}
fn shifted(s: Solid, by: [Var; 3]) -> Solid {
    s.moved(X, 0.0.into(), by)
}

fn across(s: Solid, by: [Var; 3]) -> Solid {
    s.moved(Y, FRAC_PI_2.into(), by)
}

/// Parameters are listed next to each part in `validation/occt/gate.py`.
pub fn build(name: &str, p: &[Var]) -> Result<Solid> {
    let p = |i: usize| p[i].clone();
    let c = |v: f64| Var::from(v);
    match name {
        // width, depth, thickness, radius, tilt, x, y
        "slanted_hole" => {
            let plate = block("plate", [p(0), p(1), p(2)])?;
            let drill = shifted(cylinder("drill", p(3), c(60.0))?, fixed([0.0, 0.0, -30.0]));
            let middle = p(2) * c(0.5);
            let drill = drill.moved(Y, degrees(&p(4)), [p(5), p(6), middle]);
            boolean(&plate, &drill, Op::Difference)
        }
        // main radius, main length, branch radius, branch length, height, tilt
        "tee" => {
            let main = cylinder("main", p(0), p(1))?;
            let branch = cylinder("branch", p(2), p(3))?;
            let tilt = c(FRAC_PI_2) - degrees(&p(5));
            boolean(
                &main,
                &branch.moved(Y, tilt, [c(0.0), c(0.0), p(4)]),
                Op::Union,
            )
        }
        _ => held_out(name, &p),
    }
}

/// Parts chosen before they were first run, to test the core as it stood.
fn held_out(name: &str, p: &dyn Fn(usize) -> Var) -> Result<Solid> {
    let c = |v: f64| Var::from(v);
    match name {
        // radius, branch radius, wall
        "hollow_tee" => {
            let outer = {
                let branch = cylinder("branch", p(1), c(25.0))?;
                let branch = across(branch, fixed([0.0, 0.0, 20.0]));
                boolean(&cylinder("main", p(0), c(40.0))?, &branch, Op::Union)?
            };
            let bore = cylinder("bore", p(0) - p(2), c(50.0))?;
            let port = cylinder("port", p(1) - p(2), c(30.0))?;
            let part = boolean(
                &outer,
                &shifted(bore, fixed([0.0, 0.0, -5.0])),
                Op::Difference,
            )?;
            boolean(
                &part,
                &across(port, fixed([0.0, 0.0, 20.0])),
                Op::Difference,
            )
        }
        // radius, tilt, x
        "tilted_hole_through_side" => {
            let drill = shifted(cylinder("drill", p(0), c(60.0))?, fixed([0.0, 0.0, -30.0]));
            let drill = drill.moved(Y, degrees(&p(1)), [p(2), c(15.0), c(4.0)]);
            boolean(
                &block("plate", fixed([40.0, 30.0, 8.0]))?,
                &drill,
                Op::Difference,
            )
        }
        // radius, tilt
        "two_crossing_holes" => {
            let hole = shifted(cylinder("hole", p(0), c(20.0))?, fixed([20.0, 15.0, -5.0]));
            let plate = boolean(
                &block("plate", fixed([40.0, 30.0, 8.0]))?,
                &hole,
                Op::Difference,
            )?;
            let drill = shifted(
                cylinder("drill", c(2.0), c(60.0))?,
                fixed([0.0, 0.0, -30.0]),
            );
            let drill = drill.moved(Y, degrees(&p(1)), fixed([22.0, 15.3, 4.0]));
            boolean(&plate, &drill, Op::Difference)
        }
        // shaft radius, hole radius
        "cross_drilled_shaft" => {
            let drill = across(cylinder("drill", p(1), c(30.0))?, fixed([-15.0, 0.0, 20.0]));
            boolean(&cylinder("shaft", p(0), c(40.0))?, &drill, Op::Difference)
        }
        // sphere radius, hole radius, offset
        "sphere_off_centre_hole" => {
            let drill = shifted(cylinder("drill", p(1), c(40.0))?, [p(2), c(0.0), c(-20.0)]);
            boolean(&sphere("ball", p(0))?, &drill, Op::Difference)
        }
        // cylinder radius, ball radius, offset
        "off_axis_ball_end" => {
            let ball = shifted(sphere("ball", p(1))?, [p(2), c(0.0), c(20.0)]);
            boolean(&cylinder("post", p(0), c(20.0))?, &ball, Op::Union)
        }
        // bottom radius, top radius, hole radius
        "cone_cross_hole" => {
            let drill = across(cylinder("drill", p(2), c(40.0))?, fixed([-20.0, 0.0, 12.0]));
            boolean(&cone("cone", p(0), p(1), c(30.0))?, &drill, Op::Difference)
        }
        // radius, radius, spacing
        "two_spheres" => {
            let other = shifted(sphere("right", p(1))?, [p(2), c(0.0), c(0.0)]);
            boolean(&sphere("left", p(0))?, &other, Op::Union)
        }
        // size, tilt
        "tilted_boxes" => {
            let bar = shifted(
                block("bar", [p(0), p(0), c(50.0)])?,
                fixed([-4.0, -5.0, -25.0]),
            );
            let bar = bar.moved(Y, degrees(&p(1)), fixed([15.0, 12.0, 6.0]));
            boolean(&block("base", fixed([30.0, 25.0, 12.0]))?, &bar, Op::Union)
        }
        // leg thickness
        "l_bracket" => {
            let leg = block("leg", [p(0), c(20.0), c(30.0)])?;
            boolean(&block("foot", [c(40.0), c(20.0), p(0)])?, &leg, Op::Union)
        }
        // boss radius
        "boss_on_plate" => {
            let boss = shifted(cylinder("boss", p(0), c(20.0))?, fixed([20.0, 20.0, 0.0]));
            boolean(&block("plate", fixed([40.0, 40.0, 6.0]))?, &boss, Op::Union)
        }
        // radius of both pipes
        "equal_tee" => {
            let branch = across(cylinder("branch", p(0), c(25.0))?, fixed([0.0, 0.0, 20.0]));
            boolean(&cylinder("main", p(0), c(40.0))?, &branch, Op::Union)
        }
        _ => shaped(name, p),
    }
}

fn side(x: Var, y: Var, arc: Option<(Var, Var)>) -> Side {
    Side {
        start: [x, y],
        arc: arc.map(|(x, y)| ([x, y], true)),
    }
}

/// A slot of half length `l` and radius `r` around the origin.
pub fn slot(l: &Var, r: &Var) -> Vec<Side> {
    let o = || Var::from(0.0);
    let (l, r, m, s) = (l.clone(), r.clone(), -l.clone(), -r.clone());
    vec![
        side(m.clone(), s.clone(), None),
        side(l.clone(), s, Some((l.clone(), o()))),
        side(l, r.clone(), None),
        side(m.clone(), r, Some((m, o()))),
    ]
}

/// A 40 by 30 block with a wavy bicubic top, `a` high.
pub fn wavy(h: &Var, a: &Var) -> Solid {
    let heights: Vec<Var> = (0..30)
        .map(|k| {
            let (i, j) = ((k % 6) as f64, (k / 6) as f64);
            let wave = (1.3 * i + 0.4).sin() * (0.9 * j - 0.3).cos();
            h.clone() + a.clone() * Var::from(wave)
        })
        .collect();
    terrain("top", [40.0.into(), 30.0.into()], [3, 3], [6, 5], &heights).unwrap()
}

/// Sketched and freeform parts.
fn shaped(name: &str, p: &dyn Fn(usize) -> Var) -> Result<Solid> {
    let c = |v: f64| Var::from(v);
    let ground = Frame::ground();
    match name {
        // half length, radius, turn, thickness
        "slotted_plate" => {
            let along = fixed([0.0, 0.0, 20.0]);
            let tool = extrude("slot", &ground, &[slot(&p(0), &p(1))], &along)?;
            let tool = tool.moved([0.0, 0.0, 1.0], degrees(&p(2)), fixed([20.0, 15.0, -5.0]));
            boolean(
                &block("plate", [c(40.0), c(30.0), p(3)])?,
                &tool,
                Op::Difference,
            )
        }
        // half length, radius, height, hole radius, hole tilt
        "slotted_bar" => {
            let along = [c(0.0), c(0.0), p(2)];
            let hole = vec![side(p(3), c(0.0), Some((c(0.0), c(0.0))))];
            let bar = extrude("bar", &ground, &[slot(&p(0), &p(1)), hole], &along)?;
            let drill = shifted(
                cylinder("drill", c(1.5), c(60.0))?,
                fixed([0.0, 0.0, -30.0]),
            );
            let drill = drill.moved(Y, degrees(&p(4)), fixed([11.0, 0.0, 5.0]));
            boolean(&bar, &drill, Op::Difference)
        }
        // height, wave, hole radius
        "wavy_block_with_hole" => {
            let drill = shifted(cylinder("drill", p(2), c(30.0))?, fixed([20.0, 14.0, -5.0]));
            boolean(&wavy(&p(0), &p(1)), &drill, Op::Difference)
        }
        // height, wave, hole radius
        "wavy_block_with_side_hole" => {
            let drill = across(cylinder("drill", p(2), c(50.0))?, fixed([-5.0, 15.0, 8.0]));
            boolean(&wavy(&p(0), &p(1)), &drill, Op::Difference)
        }
        _ => Err(Error::InvalidInput("unknown part")),
    }
}
