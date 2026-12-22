//! The parts used to test the core. Shared by the example and the tests.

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

/// Parameters are listed next to each part in `validation/occt/new_core.py`.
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
    let across = |s: Solid, by: [Var; 3]| s.moved(Y, c(FRAC_PI_2), by);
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
        _ => Err(Error::InvalidInput("unknown part")),
    }
}
