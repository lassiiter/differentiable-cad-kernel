//! Meshes: closed, close to the solid, and with rates that match rebuilding.

mod common;

use common::build;
use solidgrad_kernel::*;
use std::collections::HashMap;
use std::f64::consts::PI;

/// Every part with parameters at which it is well defined.
const PARTS: &[(&str, &[f64])] = &[
    ("slanted_hole", &[40.0, 30.0, 8.0, 3.0, 25.0, 20.0, 15.0]),
    ("tee", &[8.0, 40.0, 5.0, 25.0, 20.0, 10.0]),
    ("hollow_tee", &[8.0, 5.0, 1.5]),
    ("tilted_hole_through_side", &[3.0, 40.0, 36.0]),
    ("two_crossing_holes", &[4.0, 30.0]),
    ("cross_drilled_shaft", &[8.0, 3.0]),
    ("sphere_off_centre_hole", &[10.0, 3.0, 4.0]),
    ("off_axis_ball_end", &[6.0, 9.0, 2.0]),
    ("cone_cross_hole", &[10.0, 5.0, 3.0]),
    ("two_spheres", &[10.0, 7.0, 9.0]),
    ("tilted_boxes", &[8.0, 20.0]),
    ("l_bracket", &[6.0]),
    ("boss_on_plate", &[7.0]),
    ("equal_tee", &[8.0]),
    ("slotted_plate", &[9.0, 4.0, 20.0, 8.0]),
    ("slotted_bar", &[12.0, 6.0, 9.0, 3.0, 15.0]),
    ("wavy_block_with_hole", &[12.0, 3.0, 4.0]),
    ("wavy_block_with_side_hole", &[12.0, 3.0, 2.0]),
    ("torus", &[15.0, 5.0]),
    ("half_torus", &[15.0, 5.0, 20.0]),
    ("sliced_torus", &[15.0, 5.0, 2.0]),
    ("drilled_torus", &[15.0, 5.0, 2.0]),
    ("drilled_sharp_cone", &[10.0, 25.0, 2.0]),
    ("funnel", &[10.0, 25.0]),
    ("turned_pulley", &[20.0, 5.0, 90.0]),
    ("blended_boss", &[20.0, 8.0, 3.0]),
    ("tapered_loft", &[10.0, 6.0, 2.0]),
    ("twisted_loft", &[10.0, 7.0, 20.0]),
    ("spring", &[1.0, 6.0, 10.0, 2.3]),
    ("cut_spring", &[1.0, 6.0, 9.0]),
    ("drilled_oval_bar", &[5.0, 1.5, 2.0]),
    ("leaning_slot", &[4.0, 0.5]),
    ("rounded_brick", &[30.0, 2.0]),
    ("bevelled_brick", &[30.0, 2.0]),
    ("rounded_wedge", &[20.0, 5.0, 1.0]),
    ("leaning_rounded_top", &[4.0, 6.0, 1.0]),
    ("drilled_before_round", &[7.0, 4.0, 4.5]),
    ("leaning_beveled_top", &[4.0, 6.0, 2.0]),
    ("mitred_brick", &[30.0, 2.0]),
    ("drilled_rounded_brick", &[30.0, 4.0, 1.5]),
    ("rounded_slanted_rim", &[30.0, 4.0, 1.0]),
    ("rounded_tee", &[8.0, 1.0]),
    ("rounded_wavy_rim", &[12.0, 3.0, 4.0, 1.0]),
    ("open_box", &[30.0, 1.5]),
    ("rounded_tray", &[30.0, 4.0, 1.0]),
    ("rounded_torus_end", &[20.0, 5.0, 270.0, 1.0]),
    ("hollow_torus_part", &[20.0, 5.0, 200.0, 1.0]),
    ("post_in_bar", &[1.0]),
    ("resting_ball", &[3.0]),
    ("corner_boxes", &[2.0]),
    ("cut_equal_pipes", &[8.0]),
    ("cone_sector", &[10.0, 20.0, 270.0]),
    ("rounded_cylinder_sector", &[10.0, 8.0, 270.0, 1.5]),
    ("rounded_cone_sector", &[10.0, 20.0, 270.0, 2.0]),
    ("twice_rounded_corner", &[2.0]),
    ("corner_of_two_sizes", &[10.0, 4.0]),
    ("mitre_of_two_sizes", &[2.0, 1.5]),
    ("pointed_ball", &[3.0, 0.0, 9.0, 360.0]),
    ("pointed_ball", &[-3.0, 0.0, 9.0, 360.0]),
    ("pointed_ball", &[3.0, 1.5, 9.0, 130.0]),
    ("pointed_ball", &[-3.0, 1.5, 9.0, 250.0]),
    ("drilled_pointed_ball", &[3.0, 9.0, 2.0]),
    ("drilled_pointed_ball", &[-3.0, 9.0, 2.0]),
];

/// `PARTS`, or those with `ONLY` in their name.
fn parts() -> impl Iterator<Item = &'static (&'static str, &'static [f64])> {
    let only = std::env::var("ONLY").unwrap_or_default();
    PARTS.iter().filter(move |p| p.0.contains(&only))
}

/// Runs a check on all parts at once.
fn each(check: impl Fn(&str, &[f64]) + Sync) {
    std::thread::scope(|scope| {
        for (name, values) in parts() {
            let check = &check;
            scope.spawn(move || check(name, values));
        }
    });
}

fn volume(m: &Mesh) -> f64 {
    let six = |t: &[u32; 3]| {
        let [a, b, c] = t.map(|i| m.positions[i as usize]);
        a[0] * (b[1] * c[2] - b[2] * c[1])
            + a[1] * (b[2] * c[0] - b[0] * c[2])
            + a[2] * (b[0] * c[1] - b[1] * c[0])
    };
    m.triangles.iter().map(six).sum::<f64>() / 6.0
}

/// Every edge is used once in each direction, and faces agree with normals.
fn check_shape(name: &str, m: &Mesh) {
    let mut count: HashMap<(u32, u32), i32> = HashMap::new();
    for t in &m.triangles {
        for k in 0..3 {
            *count.entry((t[k], t[(k + 1) % 3])).or_default() += 1;
        }
    }
    for ((a, b), n) in &count {
        assert_eq!((*n, count.get(&(*b, *a))), (1, Some(&1)), "{name}: {a} {b}");
    }
    let mut used = vec![false; m.positions.len()];
    for (t, n) in m.triangles.iter().zip(&m.normal_triangles) {
        let [a, b, c] = t.map(|i| m.positions[i as usize]);
        t.iter().for_each(|i| used[*i as usize] = true);
        let (u, v): ([f64; 3], [f64; 3]) = (
            std::array::from_fn(|i| b[i] - a[i]),
            std::array::from_fn(|i| c[i] - a[i]),
        );
        let w: [f64; 3] = std::array::from_fn(|i| {
            u[(i + 1) % 3] * v[(i + 2) % 3] - u[(i + 2) % 3] * v[(i + 1) % 3]
        });
        let size = w.iter().map(|x| x * x).sum::<f64>().sqrt();
        for i in n {
            let n = m.normals[*i as usize];
            let cos = (0..3).map(|k| n[k] * w[k]).sum::<f64>() / size;
            assert!(cos > 0.7, "{name}: a triangle is turned by {cos}");
        }
    }
    assert!(used.iter().all(|u| *u), "{name}: a point is not used");
}

#[test]
fn meshes_are_closed_and_converge() {
    each(|name, values| {
        let solid = build(name, &Var::parameters(values)).unwrap();
        let exact = solid.measure().unwrap().volume.value;
        // The mean distance of triangle middles from the surface.
        let off = |n: usize| {
            let m = solid.mesh(n).unwrap_or_else(|e| panic!("{name}: {e}"));
            check_shape(name, &m);
            let error = volume(&m) / exact - 1.0;
            assert!(
                error.abs() < 20.0 / (n * n) as f64,
                "{name}: volume off by {error}"
            );
            let mut sum = [0.0; 2];
            for (t, f) in m.triangles.iter().zip(&m.triangle_faces) {
                let [a, b, c] = t.map(|i| m.positions[i as usize]);
                let mid = std::array::from_fn(|k| (a[k] + b[k] + c[k]) / 3.0);
                let s = &solid.surfaces[solid.faces[*f as usize].surface].shape;
                let u: [f64; 3] = std::array::from_fn(|k| b[k] - a[k]);
                let v: [f64; 3] = std::array::from_fn(|k| c[k] - a[k]);
                let square = |a: f64, b: f64| (a - b) * (a - b);
                let area = square(u[1] * v[2], u[2] * v[1])
                    + square(u[2] * v[0], u[0] * v[2])
                    + square(u[0] * v[1], u[1] * v[0]);
                sum[0] += area.sqrt();
                sum[1] += area.sqrt() * s.project(&mid).distance.abs();
            }
            sum[1] / sum[0]
        };
        let (a, b) = (off(48), off(96));
        assert!(b < 0.4 * a + 1e-12, "{name}: {a} then {b}");
    });
}

/// The ball's coordinates turn when its edge is rounded. The mesh once kept
/// the part of the ball that they covered before.
#[test]
fn rounded_cut_balls_are_meshed_whole() {
    for values in [[10.0, 5.0, 1.0, 1.53, 1.0], [14.16, -9.85, 0.4, 0.31, 2.0]] {
        let solid = build("rounded_cut_ball", &Var::parameters(&values)).unwrap();
        let mesh = solid.mesh(96).unwrap();
        check_shape("rounded_cut_ball", &mesh);
        let error = volume(&mesh) / solid.measure().unwrap().volume.value - 1.0;
        assert!(error.abs() < 1e-2, "{values:?}: volume off by {error}");
    }
}

#[test]
fn rates_match_building_again() {
    each(|name, values| {
        let shape = |k: usize, by: f64| {
            let mut v = values.to_vec();
            v[k] += by;
            build(name, &Var::parameters(&v)).unwrap()
        };
        let mesh = shape(0, 0.0).mesh(24).unwrap();
        for (k, value) in values.iter().enumerate() {
            if mesh.rates.undefined.contains(&k) {
                continue;
            }
            let h = 2e-4 * value;
            let m = [-2.0, -1.0, 1.0, 2.0].map(|j| {
                let made = shape(k, j * h).mesh_like(&mesh);
                made.unwrap_or_else(|e| panic!("{name}: parameter {k}: {e}"))
            });
            let slope = |f: &dyn Fn(&Mesh) -> f64| {
                let [a, b, c, d] = [0, 1, 2, 3].map(|i| f(&m[i]));
                (a - 8.0 * b + 8.0 * c - d) / (12.0 * h)
            };
            let (dp, dn) = mesh.rates.forward(k);
            let mut worst: (f64, usize) = (0.0, 0);
            for (i, d) in dp.iter().enumerate() {
                for (a, d) in d.iter().enumerate() {
                    let off = (d - slope(&|m| m.positions[i][a])).abs();
                    if off > worst.0 {
                        worst = (off, i);
                    }
                }
            }
            assert!(worst.0 < 1e-7, "{name}: parameter {k} position {worst:?}");
            for (i, d) in dn.iter().enumerate() {
                for (a, d) in d.iter().enumerate() {
                    let off = (d - slope(&|m| m.normals[i][a])).abs();
                    assert!(off < 1e-7, "{name}: parameter {k} normal {i} off by {off}");
                }
            }
            // The backward pass is the transpose of the forward one.
            let weigh = |i: usize| -> [f64; 3] {
                std::array::from_fn(|a| (1.7 * i as f64 + 0.9 * a as f64).sin())
            };
            let wp: Vec<_> = (0..dp.len()).map(weigh).collect();
            let wn: Vec<_> = (0..dn.len()).map(|i| weigh(i + 5)).collect();
            let sum = |w: &[[f64; 3]], d: &[[f64; 3]]| -> f64 {
                w.iter()
                    .flatten()
                    .zip(d.iter().flatten())
                    .map(|(a, b)| a * b)
                    .sum()
            };
            let there = sum(&wp, &dp) + sum(&wn, &dn);
            let back = mesh.rates.backward(&wp, &wn)[k];
            assert!(
                (there - back).abs() < 1e-9 * (1.0 + there.abs()),
                "{name}: {there} {back}"
            );
        }
    });
}

/// Other systems take the degenerate torus of STEP for a whole one, and have to be
/// shown the poles.
#[test]
fn pointed_balls_are_written_with_their_poles() {
    for distance in [3.0, -3.0] {
        let values = [distance, 0.0, 9.0, 360.0].map(Var::from);
        let text = build("pointed_ball", &values).unwrap().to_step().unwrap();
        // Two halves that share the circle between them, with a pole each.
        assert_eq!(text.matches("SURFACE_OF_REVOLUTION").count(), 2);
        assert_eq!(text.matches("ORIENTED_EDGE").count(), 2);
        assert_eq!(text.matches("VERTEX_LOOP").count(), 2);
        assert!(!text.contains("TOROIDAL"));
    }
}

/// With few sides to a circle, the wide arc of a hole beside a wall is as straight
/// as its chord, and nothing is left of the face between them.
#[test]
fn coarse_meshes_are_closed() {
    let rod = |name: &str, r: f64, height: f64, at: [f64; 3], turn: f64| {
        let made = cylinder(name, r.into(), height.into()).unwrap();
        made.moved([0.0, 1.0, 0.0], turn.into(), at.map(Var::from))
    };
    let less = |a: &Solid, b: &Solid| boolean(a, b, Op::Difference).unwrap();
    let block = block("block", [40.0, 30.0, 20.0].map(Var::from)).unwrap();
    let notched = less(&block, &rod("hole", 4.4, 35.0, [20.0, 34.0, 15.0], 0.0));
    let drill = rod("drill", 3.3, 80.0, [-10.0, 7.4, 6.0], PI / 2.0);
    let solids = [less(&notched, &drill), notched];
    let made = parts().map(|(name, values)| build(name, &Var::parameters(values)).unwrap());
    for (i, solid) in solids.into_iter().chain(made).enumerate() {
        for sides in 3..8 {
            let mesh = solid.mesh(sides);
            let mesh = mesh.unwrap_or_else(|e| panic!("{i} with {sides} sides: {e}"));
            let mut open: HashMap<[u32; 2], i32> = HashMap::new();
            for t in &mesh.triangles {
                for (a, b) in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
                    *open.entry([a.min(b), a.max(b)]).or_default() += if a < b { 1 } else { -1 };
                }
            }
            assert!(
                open.values().all(|n| *n == 0),
                "{i} with {sides} sides is open"
            );
        }
    }
}
