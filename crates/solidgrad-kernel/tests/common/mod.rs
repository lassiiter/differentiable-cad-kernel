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

/// A square turned by `angle`, as a loft section at height `z`.
fn square(half: &Var, angle: f64, z: Var) -> (Frame, Vec<Side>) {
    let (s, c) = angle.sin_cos();
    let corner = |i: f64, j: f64| -> Point2 {
        [i * c - j * s, i * s + j * c].map(|k| half.clone() * Var::from(k))
    };
    let corners = [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)];
    let mut frame = Frame::ground();
    frame.origin[2] = z;
    (frame, polygon(&corners.map(|(i, j)| corner(i, j))))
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
        spline: None,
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
        _ => round(name, p),
    }
}

/// Turn corners, given by radius and height, around the z axis.
pub fn turned(name: &str, points: &[Point2], degree: Var) -> Result<Solid> {
    let axis = |k: usize| fixed(std::array::from_fn(|i| (i == k) as u8 as f64));
    let frame = Frame {
        origin: axis(3),
        x: axis(0),
        y: axis(2),
    };
    let ring = polygon(points);
    revolve(name, &frame, &ring, &axis(3), &axis(2), &degrees(&degree))
}

/// Tori, sharp cones and turned parts.
fn round(name: &str, p: &dyn Fn(usize) -> Var) -> Result<Solid> {
    let c = |v: f64| Var::from(v);
    match name {
        // ring and tube radius
        "torus" => torus("ring", p(0), p(1)),
        // ring and tube radius, turn of the cut
        "half_torus" => {
            let half = shifted(
                block("half", fixed([60.0, 30.0, 20.0]))?,
                fixed([-30.0, 0.0, -10.0]),
            );
            let half = half.moved([0.0, 0.0, 1.0], degrees(&p(2)), fixed([0.0; 3]));
            boolean(&torus("ring", p(0), p(1))?, &half, Op::Intersection)
        }
        // ring and tube radius, height of the slice
        "sliced_torus" => {
            let slab = shifted(
                block("slab", fixed([60.0, 60.0, 20.0]))?,
                [c(-30.0), c(-30.0), p(2)],
            );
            boolean(&torus("ring", p(0), p(1))?, &slab, Op::Difference)
        }
        // ring, tube and hole radius
        "drilled_torus" => {
            let drill = across(cylinder("drill", p(2), c(60.0))?, fixed([-30.0, 1.0, 1.0]));
            boolean(&torus("ring", p(0), p(1))?, &drill, Op::Difference)
        }
        // radius, height, hole radius
        "drilled_sharp_cone" => {
            let drill = across(cylinder("drill", p(2), c(40.0))?, fixed([-20.0, 0.0, 8.0]));
            boolean(&cone("cone", p(0), c(0.0), p(1))?, &drill, Op::Difference)
        }
        // radius, height
        "funnel" => cone("cone", c(0.0), p(0), p(1)),
        // radius, wall, angle
        "turned_pulley" => {
            let ring = [
                [c(4.0), c(0.0)],
                [p(0), c(0.0)],
                [p(0) - c(5.0), p(1)],
                [p(0), p(1) + p(1)],
                [c(4.0), p(1) + p(1)],
            ];
            turned("pulley", &ring, p(2))
        }
        // distances of the arc's middle and ends from the axis, half height, angle
        "pointed_ball" => {
            let arc = Some(([p(0), c(0.0)], true));
            let line = Side {
                start: [p(1), p(2)],
                arc: None,
                spline: None,
            };
            let start = [p(1), -p(2)];
            let sides = [
                Side {
                    start,
                    arc,
                    spline: None,
                },
                line,
            ];
            let to = fixed([0.0, 0.0, 1.0]);
            let origin = fixed([0.0; 3]);
            let (x, y) = (fixed(X), to.clone());
            let frame = Frame { origin, x, y };
            revolve(
                "ball",
                &frame,
                &sides,
                &fixed([0.0; 3]),
                &to,
                &degrees(&p(3)),
            )
        }
        // distance of the arc's middle from the axis, half height, hole radius
        "drilled_pointed_ball" => {
            let ball = build("pointed_ball", &[p(0), c(0.0), p(1), c(360.0)])?;
            let drill = across(cylinder("drill", p(2), c(60.0))?, fixed([-30.0, 1.0, 1.0]));
            boolean(&ball, &drill, Op::Difference)
        }
        // radius, stretch along x, hole radius
        "drilled_oval_bar" => {
            let axes = [[p(1), c(0.0), c(0.0)], fixed(Y), fixed([0.0, 0.0, 1.0])];
            let shift = fixed([0.0; 3]);
            let bar = cylinder("bar", p(0), c(20.0))?.mapped(&Affine { axes, shift })?;
            let hole = across(cylinder("hole", p(2), c(40.0))?, fixed([-20.0, 1.0, 9.0]));
            boolean(&bar, &hole, Op::Difference)
        }
        // end radius, lean along x
        "leaning_slot" => {
            let r = p(0);
            let side = |x: Var, y: Var, c: Option<Point2>| Side {
                start: [x, y],
                arc: c.map(|c| (c, true)),
                spline: None,
            };
            let ring = vec![
                side(c(0.0), -r.clone(), None),
                side(c(12.0), -r.clone(), Some([c(12.0), c(0.0)])),
                side(c(12.0), r.clone(), None),
                side(c(0.0), r, Some([c(0.0), c(0.0)])),
            ];
            extrude(
                "slot",
                &Frame::ground(),
                &[ring],
                &[p(1) * c(10.0), c(1.0), c(10.0)],
            )
        }
        // half-width below, half-width above, hole radius
        "tapered_loft" => {
            let top = square(&p(1), 0.0, c(20.0));
            let body = loft("loft", &[square(&p(0), 0.0, c(0.0)), top], false)?;
            let hole = shifted(cylinder("hole", p(2), c(40.0))?, fixed([1.0, 1.0, -10.0]));
            boolean(&body, &hole, Op::Difference)
        }
        // half-width below, half-width above, height
        "twisted_loft" => {
            let top = square(&p(1), 0.5, p(2));
            loft("loft", &[square(&p(0), 0.0, c(0.0)), top], false)
        }
        // bar radius, helix radius, height, turns
        "spring" => helix("spring", p(0), p(1), p(2), p(3)),
        // bar radius, helix radius, height
        "cut_spring" => {
            let spring = helix("spring", p(0), p(1), p(2), c(1.7))?;
            let room = block("room", [c(20.0), c(20.0), p(2) - c(2.0)])?;
            boolean(
                &spring,
                &shifted(room, fixed([-10.0, -10.0, 1.0])),
                Op::Intersection,
            )
        }
        // plate radius, boss radius, blend radius
        "blended_boss" => {
            let [big, small, r] = [p(0), p(1), p(2)];
            let arc = Some((small.clone() + r.clone(), c(6.0) + r.clone()));
            let mut ring = vec![
                side(c(0.0), c(0.0), None),
                side(big.clone(), c(0.0), None),
                side(big, c(6.0), None),
                side(small.clone() + r.clone(), c(6.0), arc),
                side(small.clone(), c(6.0) + r, None),
                side(small, c(20.0), None),
                side(c(0.0), c(20.0), None),
            ];
            ring[3].arc.as_mut().unwrap().1 = false;
            let axis = |k: usize| fixed(std::array::from_fn(|i| (i == k) as u8 as f64));
            let frame = Frame {
                origin: axis(3),
                x: axis(0),
                y: axis(2),
            };
            revolve(
                "boss",
                &frame,
                &ring,
                &axis(3),
                &axis(2),
                &degrees(&c(360.0)),
            )
        }
        name if name.starts_with("uneven_") => uneven(name, p),
        _ => finished(name, p),
    }
}

/// Parts with rounded or bevelled edges, and hollow ones.
fn finished(name: &str, p: &dyn Fn(usize) -> Var) -> Result<Solid> {
    let c = |v: f64| Var::from(v);
    let all = |s: Solid, shape: Shape| s.blended("finish", &s.sharp_edges()?, &shape);
    let one = |s: Solid, at: [f64; 3], shape: Shape| {
        let edge = s.edge_near(&at)?;
        s.blended("finish", &[edge], &shape)
    };
    let brick = || block("brick", [p(0), c(20.0), c(12.0)]);
    let drilled = |r: Var, tilt: f64| {
        let drill = shifted(cylinder("drill", r, c(40.0))?, fixed([0.0, 0.0, -20.0]));
        let drill = drill.moved(Y, degrees(&c(tilt)), fixed([12.0, 9.0, 6.0]));
        boolean(&brick()?, &drill, Op::Difference)
    };
    match name {
        // width, radius
        "rounded_brick" => all(brick()?, Shape::Round(p(1))),
        // width, lean, radius
        "rounded_wedge" => {
            let corners = [[c(0.0), c(0.0)], [p(0), c(0.0)], [p(1), c(15.0)]];
            let wedge = extrude(
                "wedge",
                &Frame::ground(),
                &[polygon(&corners)],
                &fixed([0.0, 0.0, 8.0]),
            )?;
            all(wedge, Shape::Round(p(2)))
        }
        // how far each side leans, size. The four edges around the top are blended, and
        // at every corner the two blends reach the edge below at different heights.
        "leaning_rounded_top" | "leaning_beveled_top" => {
            let size = p(2);
            let shape = match name {
                "leaning_rounded_top" => Shape::Round(size),
                _ => Shape::Flat(size),
            };
            let s = leaning(&p(0), &p(1))?;
            let edges = rim_of_leaning(&s, [p(0).v, p(1).v], &[0, 1, 2, 3])?;
            s.blended("top", &edges, &shape)
        }
        // hole's distance from the edge, hole radius, size. The hole breaks into the blend.
        "drilled_before_round"
        | "drilled_after_round"
        | "drilled_before_bevel"
        | "drilled_after_bevel" => {
            let blend = |s: Solid| {
                let shape = match name.ends_with("round") {
                    true => Shape::Round(p(2)),
                    false => Shape::Flat(p(2)),
                };
                one(s, [0.0, 1.0, 12.0], shape)
            };
            let drill = |s: Solid| {
                let tool = cylinder("drill", p(1), c(30.0))?;
                let shift = [p(0), c(11.0), c(-9.0)];
                let tool = tool.moved([0.0, 0.0, 1.0], c(0.0), shift);
                boolean(&s, &tool, Op::Difference)
            };
            let plate = block("plate", [c(30.0), c(20.0), c(12.0)])?;
            match name.starts_with("drilled_before") {
                true => blend(drill(plate)?),
                false => drill(blend(plate)?),
            }
        }
        // width, radius
        "mitred_brick" => {
            let s = brick()?;
            let edges = [[9.0, 0.0, 12.0], [0.0, 9.0, 12.0]].map(|at| s.edge_near(&at));
            let [a, b] = edges;
            s.blended("finish", &[a?, b?], &Shape::Round(p(1)))
        }
        // width, setback
        "bevelled_brick" => all(brick()?, Shape::Flat(p(1))),
        // width, hole radius, radius
        "drilled_rounded_brick" => all(drilled(p(1), 0.0)?, Shape::Round(p(2))),
        // width, hole radius, radius
        "rounded_slanted_rim" => one(
            drilled(p(1), 20.0)?,
            [14.0, 9.0 + p(1).v, 12.0],
            Shape::Round(p(2)),
        ),
        // main radius, radius
        "rounded_tee" => {
            let branch = across(
                cylinder("branch", c(5.0), c(20.0))?,
                fixed([0.0, 0.0, 20.0]),
            );
            let tee = boolean(&cylinder("main", p(0), c(40.0))?, &branch, Op::Union)?;
            one(tee, [p(0).v, 0.0, 25.0], Shape::Round(p(1)))
        }
        // wave, thickness, hole radius, radius
        "rounded_wavy_rim" => {
            let base = build("wavy_block_with_hole", &[p(0), p(1), p(2)])?;
            let sharp = base.sharp_edges()?;
            let ring = sharp.into_iter().find(|&e| base.edges[e].ends.is_none());
            base.blended("finish", &[ring.unwrap()], &Shape::Round(p(3)))
        }
        // width, wall
        "open_box" => {
            let s = brick()?;
            let top = s.face_near(&[5.0, 5.0, 12.0], None)?;
            s.shelled("hollow", &p(1), &[top])
        }
        // width, radius, wall
        "rounded_tray" => {
            let s = brick()?;
            let mut s = s.blended(
                "sides",
                &s.edges_along(&[0.0, 0.0, 1.0], 0.1)?,
                &Shape::Round(p(1)),
            )?;
            s = one(s, [9.0, 0.0, 0.0], Shape::Round(p(1) * c(0.4)))?;
            let top = s.face_near(&[9.0, 9.0, 12.0], None)?;
            s.shelled("hollow", &p(2), &[top])
        }
        // ring and tube radius, angle, fillet radius
        "rounded_torus_end" | "rounded_torus_ends" => {
            let s = torus_part(p)?;
            let rim = |a: f64| {
                let inner = p(0).v - p(1).v;
                s.edge_near(&[inner * a.cos(), inner * a.sin(), 0.0])
            };
            let mut edges = vec![rim(degrees(&p(2)).v)?];
            if name == "rounded_torus_ends" {
                edges.push(rim(0.0)?);
            }
            s.blended("round", &edges, &Shape::Round(p(3)))
        }
        // ring and tube radius, angle, wall
        "hollow_torus_part" | "torus_pipe" => {
            let s = torus_part(p)?;
            let flat = |i: &usize| s.surfaces[s.faces[*i].surface].shape.kind == Kind::Plane;
            let mut open: Vec<usize> = (0..s.faces.len()).filter(flat).collect();
            open.retain(|_| name == "torus_pipe");
            s.shelled("hollow", &p(3), &open)
        }
        // ball radius, height of the flat, fillet radius or wall, tilt, spin
        "rounded_cut_ball" | "hollow_cut_ball" => {
            let tool = block("tool", fixed([60.0; 3]))?;
            let tool = shifted(tool, [c(-30.0), c(-30.0), p(1)]);
            let tool = tool.moved(Y, p(3), fixed([0.0; 3]));
            let tool = tool.moved([0.0, 0.0, 1.0], p(4), fixed([0.0; 3]));
            let s = boolean(&sphere("ball", p(0))?, &tool, Op::Difference)?;
            match name {
                "hollow_cut_ball" => s.shelled("hollow", &p(2), &[]),
                _ => s.blended("round", &s.sharp_edges()?, &Shape::Round(p(2))),
            }
        }
        _ => touching(name, p),
    }
}

/// Part of a torus around the z axis, from the x axis on.
/// The name of the surface below the highest flat face, for `Shape::Uneven`.
pub fn top_name(s: &Solid) -> String {
    let flat = |f: &&Face| {
        let shape = &s.surfaces[f.surface].shape;
        shape.kind == Kind::Plane && shape.z[2].abs() > 0.99
    };
    let faces = s.faces.iter().filter(flat);
    let top = faces.max_by(|a, b| a.bounds.hi[2].total_cmp(&b.bounds.hi[2]));
    s.surfaces[top.unwrap().surface].name.clone()
}

/// Chamfers of two lengths, and fillets whose radius changes along the edge.
fn uneven(name: &str, p: &dyn Fn(usize) -> Var) -> Result<Solid> {
    let c = |v: f64| Var::from(v);
    let ends = |a: Var, b: Var| vec![(c(0.0), a), (c(1.0), b)];
    let brick = || block("brick", [p(0), c(20.0), c(12.0)]);
    let near = |s: &Solid, at: &[[f64; 3]]| {
        let edges = at.iter().map(|p| s.edge_near(p));
        edges.collect::<Result<Vec<usize>>>()
    };
    // A plate with rounded corners.
    let plate = |r: Var| {
        let s = block("plate", [p(0), c(20.0), c(12.0)])?;
        let edges = s.edges_along(&[0.0, 0.0, 1.0], 0.01)?;
        s.blended("corners", &edges, &Shape::Round(r))
    };
    let bevel = |s: Solid, at: &[[f64; 3]], a: Var, b: Var| {
        let shape = Shape::Uneven([a, b], top_name(&s));
        s.blended("finish", &near(&s, at)?, &shape)
    };
    let vary = |s: Solid, at: &[[f64; 3]], radii: Vec<(Var, Var)>, start: [f64; 3]| {
        let edges = near(&s, at)?;
        s.blended("finish", &edges, &Shape::Varying(radii, start))
    };
    match name {
        // width, length on the top, length down the side
        "uneven_bevel" => bevel(brick()?, &[[9.0, 0.0, 12.0]], p(1), p(2)),
        "uneven_bevel_around" => {
            let at = [
                [9.0, 0.0, 12.0],
                [0.0, 9.0, 12.0],
                [9.0, 20.0, 12.0],
                [p(0).v, 9.0, 12.0],
            ];
            bevel(brick()?, &at, p(1), p(2))
        }
        "uneven_bevel_rounded" => bevel(plate(c(4.0))?, &[[9.0, 0.0, 12.0]], p(1), p(2)),
        // width, length on the top, length down the hole, tilt of the hole
        "uneven_bevel_hole" => {
            let drill = shifted(
                cylinder("drill", c(3.0), c(40.0))?,
                fixed([0.0, 0.0, -20.0]),
            );
            let drill = drill.moved(Y, degrees(&p(3)), fixed([12.0, 9.0, 12.0]));
            let s = boolean(&brick()?, &drill, Op::Difference)?;
            bevel(s, &[[12.0, 12.0, 12.0]], p(1), p(2))
        }
        // width, radius at the start, radius at the end
        "uneven_round" => {
            let radii = ends(p(1), p(2));
            vary(brick()?, &[[9.0, 0.0, 12.0]], radii, [0.0; 3])
        }
        // width, three radii, place of the middle one
        "uneven_round_bow" => {
            let radii = vec![(c(0.0), p(1)), (p(4), p(2)), (c(1.0), p(3))];
            vary(brick()?, &[[9.0, 0.0, 12.0]], radii, [0.0; 3])
        }
        // how far each side leans, radii
        "uneven_round_leaning" => {
            let s = leaning(&p(0), &p(1))?;
            let edges = rim_of_leaning(&s, [p(0).v, p(1).v], &[0])?;
            let shape = Shape::Varying(ends(p(2), p(3)), [0.0, 0.0, 0.0]);
            s.blended("finish", &edges, &shape)
        }
        // width, radii of the two edges, which are the same where they meet
        "uneven_round_mitre" => {
            let at = [[9.0, 0.0, 12.0], [0.0, 9.0, 12.0]];
            vary(brick()?, &at, ends(p(1), p(2)), [0.0, 0.0, 12.0])
        }
        // width, corner radius, radii at the start, half way around and three quarters
        "uneven_round_around" => {
            let radii = vec![
                (c(0.0), p(2)),
                (c(0.5), p(3)),
                (c(0.75), p(4)),
                (c(1.0), p(2)),
            ];
            vary(plate(p(1))?, &[[9.0, 0.0, 12.0]], radii, [0.0, 0.0, 12.0])
        }
        // width, corner radius, radii: over a side, a round corner and the next side
        "uneven_round_chain" => {
            let s = block("plate", [p(0), c(20.0), c(12.0)])?;
            let edge = s.edge_near(&[0.0, 0.0, 6.0])?;
            let s = s.blended("corner", &[edge], &Shape::Round(p(1)))?;
            let at = [[9.0, 0.0, 12.0]];
            vary(s, &at, ends(p(2), p(3)), [p(0).v, 0.0, 12.0])
        }
        // height of the step, radii: where a step meets a floor
        "uneven_round_inside" => {
            let step = block("step", [c(10.0), c(20.0), c(5.0) + p(0)])?;
            let s = boolean(
                &block("floor", [c(30.0), c(20.0), c(5.0)])?,
                &step,
                Op::Union,
            )?;
            let edges = near(&s, &[[10.0, 9.0, 5.0]])?;
            s.blended(
                "finish",
                &edges,
                &Shape::Varying(ends(p(1), p(2)), [0.0; 3]),
            )
        }
        // width, tilt of the wall, radii: along half of the rim of a slanted cut
        // `uneven_even_curved` has the first of them all along, as a plain fillet.
        "uneven_round_curved" | "uneven_even_curved" => {
            let rod = cylinder("rod", c(8.0), p(0))?;
            let half = block("half", [c(40.0), c(20.0), c(60.0)])?;
            let half = shifted(half, fixed([-20.0, 0.0, -10.0]));
            let s = boolean(&rod, &half, Op::Intersection)?;
            let cut = block("cut", [c(60.0), c(60.0), c(30.0)])?;
            let cut = shifted(cut, fixed([-30.0, -30.0, 0.0]));
            let cut = cut.moved(Y, degrees(&p(1)), [c(0.0), c(0.0), p(0) * c(0.5)]);
            let s = boolean(&s, &cut, Op::Difference)?;
            let z = p(0).v * 0.5;
            let at = [[0.0, 8.0, z]];
            if name == "uneven_even_curved" {
                return s.blended("finish", &near(&s, &at)?, &Shape::Round(p(2)));
            }
            vary(s, &at, ends(p(2), p(3)), [-8.0, 0.0, z])
        }
        _ => Err(Error::InvalidInput("unknown part")),
    }
}

fn torus_part(p: &dyn Fn(usize) -> Var) -> Result<Solid> {
    let zero = || Var::from(0.0);
    let axis = |k: usize| fixed(std::array::from_fn(|i| (i == k) as u8 as f64));
    let frame = Frame {
        origin: axis(3),
        x: axis(0),
        y: axis(2),
    };
    let ring = [Side {
        start: [p(0) + p(1), zero()],
        arc: Some(([p(0), zero()], true)),
        spline: None,
    }];
    revolve("arch", &frame, &ring, &axis(3), &axis(2), &degrees(&p(2)))
}

/// Solids that touch themselves or whose faces are tangent where they meet,
/// and sectors with their tips and rounded corners.
fn touching(name: &str, p: &dyn Fn(usize) -> Var) -> Result<Solid> {
    let c = |v: f64| Var::from(v);
    let round = |s: &Solid, at: &[[f64; 3]], r: Var| {
        let edges = at
            .iter()
            .map(|p| s.edge_near(p))
            .collect::<Result<Vec<_>>>();
        s.blended("finish", &edges?, &Shape::Round(r))
    };
    match name {
        // radius of the post, which is as wide as the bar
        "post_in_bar" => {
            let bar = block("bar", [c(10.0), p(0) + p(0), c(1.0)])?;
            let post = shifted(cylinder("post", p(0), c(3.0))?, [c(5.0), p(0), c(0.0)]);
            boolean(&bar, &post, Op::Union)
        }
        // distance from the ring's axis to the bar's side
        "bar_in_ring" => {
            let ring = torus("ring", c(2.0), c(1.0))?;
            let bar = block("bar", fixed([4.0, 1.0, 4.0]))?;
            let bar = shifted(bar, [c(-4.0), p(0) - c(2.0), c(0.0)]);
            boolean(&ring, &bar, Op::Union)
        }
        // radius
        "resting_ball" => {
            let slab = block("slab", fixed([10.0, 10.0, 4.0]))?;
            let ball = shifted(sphere("ball", p(0))?, [c(5.0), c(5.0), p(0) + c(4.0)]);
            boolean(&slab, &ball, Op::Union)
        }
        // bar radius, hole radius
        "hole_to_the_wall" => {
            // Its flat end reaches the wall at two points of the rim.
            let bar = cylinder("bar", p(0), c(16.0))?;
            let far = (p(0) * p(0) - p(1) * p(1)).sqrt();
            let tool = cylinder("tool", p(1), far + c(10.0))?;
            let tool = shifted(tool, [c(0.0), c(0.0), c(-10.0)]);
            let tool = across(tool, [c(0.0), c(0.0), c(8.0)]);
            boolean(&bar, &tool, Op::Difference)
        }
        // size
        "corner_boxes" => {
            let one = |name, x: f64| {
                let at = [p(0) * c(x), p(0) * c(x), c(0.0)];
                Ok(shifted(block(name, [p(0), p(0), p(0)])?, at))
            };
            boolean(&one("a", 0.0)?, &one("b", 1.0)?, Op::Union)
        }
        // radius
        "cut_equal_pipes" => {
            let a = shifted(cylinder("a", p(0), c(40.0))?, fixed([0.0, 0.0, -20.0]));
            let b = across(cylinder("b", p(0), c(40.0))?, fixed([-20.0, 0.0, 0.0]));
            boolean(&a, &b, Op::Difference)
        }
        // radius, height, angle
        "cone_sector" => {
            let ring = [[c(0.0), c(0.0)], [p(0), c(0.0)], [c(0.0), p(1)]];
            turned("cone", &ring, p(2))
        }
        // radius, height, angle, fillet
        "rounded_cylinder_sector" => {
            let ring = [
                [c(0.0), c(0.0)],
                [p(0), c(0.0)],
                [p(0), p(1)],
                [c(0.0), p(1)],
            ];
            let s = turned("wedge", &ring, p(2))?;
            let (sin, cos) = degrees(&p(2)).v.sin_cos();
            let half = 0.5 * p(0).v;
            round(&s, &[[half * cos, half * sin, p(1).v]], p(3))
        }
        // radius, height, angle, fillet
        "rounded_cone_sector" => {
            let s = touching("cone_sector", p)?;
            let (sin, cos) = degrees(&p(2)).v.sin_cos();
            let half = 0.5 * p(0).v;
            round(&s, &[[half * cos, half * sin, 0.5 * p(1).v]], p(3))
        }
        // radius of both fillets
        "twice_rounded_corner" => {
            let s = block("cube", fixed([5.0; 3]))?;
            let s = round(&s, &[[5.0, 2.5, 5.0]], p(0))?;
            let k = 5.0 - p(0).v * (1.0 - 0.5f64.sqrt());
            let edge = s.edge_near(&[k, 5.0, k])?;
            s.blended("again", &[edge], &Shape::Round(p(0)))
        }
        // radii of the upright edge and of the two above
        "corner_of_two_sizes" => {
            let s = block("plate", fixed([100.0, 100.0, 10.0]))?;
            let at = |p: [f64; 3]| s.edge_near(&p);
            let first = (vec![at([100.0, 0.0, 5.0])?], Shape::Round(p(0)));
            let above = vec![at([100.0, 50.0, 10.0])?, at([50.0, 0.0, 10.0])?];
            s.blended_each("finish", &[(above, Shape::Round(p(1))), first])
        }
        // radii of the two edges
        "mitre_of_two_sizes" => {
            let s = block("cube", fixed([5.0; 3]))?;
            let a = vec![s.edge_near(&[5.0, 2.5, 5.0])?];
            let b = vec![s.edge_near(&[2.5, 0.0, 5.0])?];
            let sets = [(a, Shape::Round(p(0))), (b, Shape::Round(p(1)))];
            s.blended_each("finish", &sets)
        }
        _ => Err(Error::InvalidInput("unknown part")),
    }
}

/// A bar 14 high and 10 long whose two sides lean by these amounts.
pub fn leaning(left: &Var, right: &Var) -> Result<Solid> {
    let c = |x: f64| Var::from(x);
    let corners = [
        [c(0.0), c(0.0)],
        [c(20.0), c(0.0)],
        [c(20.0) + right.clone(), c(14.0)],
        [left.clone(), c(14.0)],
    ];
    let up = [0.0, 0.0, 10.0].map(Var::from);
    extrude("bar", &Frame::ground(), &[polygon(&corners)], &up)
}

/// Edges around its top: those of the two sides, then those of the two ends.
pub fn rim_of_leaning(s: &Solid, lean: [f64; 2], which: &[usize]) -> Result<Vec<usize>> {
    let [left, right] = [lean[0], 20.0 + lean[1]];
    let middle = 0.5 * (left + right);
    let at = [
        [left, 14.0, 5.0],
        [right, 14.0, 5.0],
        [middle, 14.0, 0.0],
        [middle, 14.0, 10.0],
    ];
    which.iter().map(|k| s.edge_near(&at[*k])).collect()
}
