//! Shapes that touch at the tip of a cone, at a point of an edge or along a line, put
//! together in every way.

#[path = "common/rates.rs"]
mod rates;

use rates::rates_match;
use solidgrad_kernel::*;
use std::collections::HashMap;
use std::f64::consts::PI;

/// A shape: its kind, its sizes, the quarter turns about an axis, and its place.
type Made = (&'static str, [f64; 3], (usize, i32), [f64; 3]);

fn made(name: &str, (kind, sizes, (axis, quarters), place): Made) -> Solid {
    let [a, b, c] = sizes.map(Var::from);
    let solid = match kind {
        "block" => block(name, [a, b, c]),
        "rod" => cylinder(name, a, b),
        "cone" => cone(name, a, b, c),
        "ring" => torus(name, a, b),
        _ => sphere(name, a),
    };
    let mut about = [0.0; 3];
    about[axis] = 1.0;
    let turn = Var::from(0.5 * PI * quarters as f64);
    solid.unwrap().moved(about, turn, place.map(Var::from))
}

/// Volume of a mesh whose sides are all shared by two triangles.
fn closed_volume(mesh: &Mesh, what: &str) -> f64 {
    let mut open: HashMap<[u32; 2], [i32; 2]> = HashMap::new();
    let mut volume = 0.0;
    for t in &mesh.triangles {
        for (a, b) in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
            open.entry([a.min(b), a.max(b)]).or_default()[(a < b) as usize] += 1;
        }
        let [a, b, c] = t.map(|i| mesh.positions[i as usize]);
        volume += a[0] * (b[1] * c[2] - b[2] * c[1]) + a[1] * (b[2] * c[0] - b[0] * c[2])
            - a[2] * (b[1] * c[0] - b[0] * c[1]);
    }
    assert!(open.values().all(|n| *n == [1, 1]), "{what}: open mesh");
    volume / 6.0
}

/// Pairs that touch in some way, and what the touch is.
const PAIRS: &[(&str, Made, Made)] = &[
    (
        "a side of a block runs through the tip of a cone",
        ("cone", [2.0, 0.0, 2.0], (0, 0), [0.0; 3]),
        ("block", [4.0, 4.0, 4.0], (0, 0), [0.0, -2.0, 0.0]),
    ),
    (
        "a corner of a block lies on the axis of a cone",
        ("cone", [2.0, 0.0, 2.0], (0, 0), [0.0; 3]),
        ("block", [4.0, 4.0, 4.0], (0, 0), [0.0; 3]),
    ),
    (
        "a rod runs through the tip of a cone",
        ("cone", [1.0, 0.0, 3.0], (0, 0), [1.0, -2.0, 0.0]),
        ("rod", [1.0, 4.0, 0.0], (0, 1), [0.0, 0.0, 3.0]),
    ),
    (
        "a cone ends on a side of a block",
        ("block", [1.0, 1.0, 2.0], (1, 1), [0.0, 1.0, 3.0]),
        ("cone", [1.0, 0.0, 3.0], (0, 0), [1.0, 1.0, 0.0]),
    ),
    (
        "an edge of a block touches a ring",
        ("block", [4.0, 3.0, 1.0], (0, 0), [3.0, -2.0, 3.0]),
        ("ring", [2.0, 1.0, 0.0], (0, 0), [1.0, -1.0, 3.0]),
    ),
    (
        "the rim of a rod touches a ring",
        ("rod", [1.0, 1.0, 0.0], (0, 0), [-1.0, 0.0, 0.0]),
        ("ring", [2.0, 1.0, 0.0], (0, 0), [2.0, 0.0, 1.0]),
    ),
    (
        "the rims of two rods touch from within",
        ("rod", [2.0, 2.0, 0.0], (0, 2), [-1.0, 3.0, 2.0]),
        ("rod", [1.0, 3.0, 0.0], (0, 0), [-1.0, 2.0, -1.0]),
    ),
    (
        "a rod touches the end of another along a line",
        ("rod", [2.0, 1.0, 0.0], (1, 1), [1.0, 2.0, 2.0]),
        ("rod", [1.0, 1.0, 0.0], (0, 1), [2.0, 2.0, 1.0]),
    ),
    (
        "a ball touches the rim of a cone from within",
        ("cone", [1.0, 0.0, 3.0], (0, 0), [-1.0, 0.0, 0.0]),
        ("ball", [2.0, 0.0, 0.0], (0, 0), [0.0, 1.0, 0.0]),
    ),
    (
        "a side of a block touches the inside of a ring",
        ("ring", [2.0, 1.0, 0.0], (0, 0), [2.0, 3.0, 3.0]),
        ("block", [2.0, 4.0, 4.0], (0, 0), [1.0, 2.0, -1.0]),
    ),
    (
        "the parts of a ring share an edge",
        ("block", [1.0, 4.0, 4.0], (0, 0), [1.0, 0.0, 0.0]),
        ("ring", [2.0, 1.0, 0.0], (0, 0), [2.0, 2.0, 3.0]),
    ),
    (
        "two rings touch and cross",
        ("ring", [2.0, 1.0, 0.0], (1, 1), [1.0, 3.0, 1.0]),
        ("ring", [2.0, 1.0, 0.0], (1, 1), [1.0, 3.0, 3.0]),
    ),
    (
        "a rod touches a ball from within",
        ("ball", [2.0, 0.0, 0.0], (0, 2), [3.0, 1.0, -1.0]),
        ("rod", [1.0, 2.0, 0.0], (1, 1), [2.0, 2.0, -1.0]),
    ),
];

/// The common part and what is left of either shape add up, and all of them have a
/// closed mesh.
#[test]
fn parts_of_touching_shapes_add_up() {
    for (what, a, b) in PAIRS {
        let (a, b) = (made("a", *a), made("b", *b));
        let volume = |s: &Solid| s.measure().unwrap().volume.value;
        let piece = |a: &Solid, b: &Solid, op: Op| {
            let made = boolean(a, b, op).unwrap_or_else(|e| panic!("{what}: {e}"));
            let mesh = made.mesh(24).unwrap_or_else(|e| panic!("{what}: {e}"));
            let (exact, flat) = (volume(&made), closed_volume(&mesh, what));
            assert!(
                (exact - flat).abs() < 0.03 * exact + 0.02,
                "{what}: {exact} {flat}"
            );
            exact
        };
        let common = piece(&a, &b, Op::Intersection);
        let sums = [
            (piece(&a, &b, Op::Difference) + common, volume(&a)),
            (piece(&b, &a, Op::Difference) + common, volume(&b)),
            (piece(&a, &b, Op::Union) + common, volume(&a) + volume(&b)),
        ];
        for (sum, whole) in sums {
            assert!((sum - whole).abs() < 1e-9 * whole, "{what}: {sum} {whole}");
        }
    }
}

/// A cone cut in half along its axis, and a quarter cut out of one.
#[test]
fn cones_are_cut_through_the_tip() {
    for (deep, share) in [(4.0, 0.5), (0.0, 0.25)] {
        let make = |p: &[Var]| {
            let whole = cone("cone", p[0].clone(), 0.0.into(), p[1].clone())?;
            let size = [12.0, 12.0 + 2.0 * deep, 12.0].map(Var::from);
            let wall = block("wall", size)?;
            let wall = wall.moved(
                [1.0, 0.0, 0.0],
                0.0.into(),
                [0.0, -2.0 * deep, 0.0].map(Var::from),
            );
            boolean(&whole, &wall, Op::Intersection)
        };
        let (r, h) = (3.0, 5.0);
        let m = rates_match(&make, &[r, h], 1e-5);
        let volume = share * PI * r * r * h / 3.0;
        assert!((m.volume.value - volume).abs() < 1e-10 * volume);
        assert!((m.volume.gradient[0].unwrap() - 2.0 * volume / r).abs() < 1e-9);
        assert!((m.volume.gradient[1].unwrap() - volume / h).abs() < 1e-9);
    }
}
