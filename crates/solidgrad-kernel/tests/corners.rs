//! Corners where more than three edges meet, or chamfers of different sizes.

#[path = "common/rates.rs"]
mod rates;

use rates::rates_match;
use solidgrad_kernel::*;
use std::f64::consts::PI;

const Y: [f64; 3] = [0.0, 1.0, 0.0];
const Z: [f64; 3] = [0.0, 0.0, 1.0];

fn c(x: f64) -> Var {
    Var::from(x)
}

fn still() -> [Var; 3] {
    [c(0.0), c(0.0), c(0.0)]
}

fn cosine(x: &Var) -> Var {
    let slope = -x.v.sin();
    Var {
        v: x.v.cos(),
        d: x.d.iter().map(|d| d * slope).collect(),
    }
}

fn close(a: f64, b: f64, tol: f64, what: &str) {
    assert!((a - b).abs() <= tol * b.abs(), "{what}: {a} against {b}");
}

/// A flat wall: the angle of its normal from the z axis and around it, and its distance
/// from the origin.
type Wall = [Var; 3];

/// The inside of some walls, within a cube of half width 40.
fn within(walls: &[Wall]) -> Result<Solid> {
    let half = c(40.0);
    let cube = |to: Var| {
        let size = [c(80.0), c(80.0), c(80.0)];
        let shift = [-half.clone(), -half.clone(), to - c(80.0)];
        Ok(block("wall", size)?.moved(Z, c(0.0), shift))
    };
    let mut out: Solid = cube(half.clone())?;
    for [tilt, turn, far] in walls {
        let cut = cube(far.clone())?.moved(Y, tilt.clone(), still());
        out = boolean(&out, &cut.moved(Z, turn.clone(), still()), Op::Intersection)?;
    }
    Ok(out)
}

/// Volume and area of the inside of some walls when a ball of radius `r` has rounded all
/// edges. The centres of the balls fill a smaller part with flat walls. Growing that by
/// `r` adds a slab on each face, a sector along each edge and one whole ball.
fn rounded(walls: &[[f64; 3]], r: f64) -> [f64; 2] {
    let planes: Vec<([f64; 3], f64)> = walls
        .iter()
        .map(|[tilt, turn, far]| {
            let n = [tilt.sin() * turn.cos(), tilt.sin() * turn.sin(), tilt.cos()];
            (n, far - r)
        })
        .collect();
    let dot = |a: &[f64; 3], b: &[f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let cross = |a: &[f64; 3], b: &[f64; 3]| -> [f64; 3] {
        std::array::from_fn(|i| a[(i + 1) % 3] * b[(i + 2) % 3] - a[(i + 2) % 3] * b[(i + 1) % 3])
    };
    let n = planes.len();
    let mut points: Vec<[f64; 3]> = Vec::new();
    for i in 0..n {
        for j in 0..i {
            for k in 0..j {
                let [a, b, d] = [i, j, k].map(|w| planes[w]);
                let det = dot(&a.0, &cross(&b.0, &d.0));
                if det.abs() < 1e-9 {
                    continue;
                }
                let [u, v, w] = [cross(&b.0, &d.0), cross(&d.0, &a.0), cross(&a.0, &b.0)];
                let p = std::array::from_fn(|i| (a.1 * u[i] + b.1 * v[i] + d.1 * w[i]) / det);
                let inside = planes.iter().all(|(n, far)| dot(n, &p) < far + 1e-9);
                let new = |q: &[f64; 3]| (0..3).any(|i| (p[i] - q[i]).abs() > 1e-7);
                if inside && points.iter().all(new) {
                    points.push(p);
                }
            }
        }
    }
    let (mut volume, mut area, mut bend) = (0.0, 0.0, 0.0);
    for (i, (m, far)) in planes.iter().enumerate() {
        let on = |w: usize, p: &[f64; 3]| (dot(&planes[w].0, p) - planes[w].1).abs() < 1e-7;
        let mut face = 0.0;
        for j in (0..n).filter(|j| *j != i) {
            let ends: Vec<_> = points.iter().filter(|p| on(i, p) && on(j, p)).collect();
            let [p, q] = ends[..] else { continue };
            let along: [f64; 3] = std::array::from_fn(|k| q[k] - p[k]);
            let len = dot(&along, &along).sqrt();
            let other = &planes[j];
            let between = dot(m, &other.0).acos();
            bend += 0.5 * len * between;
            // The distance of this edge from the foot of the origin on the face.
            let out = (other.1 - far * between.cos()) / between.sin();
            face += 0.5 * len * out;
        }
        area += face;
        volume += face * far / 3.0;
    }
    [
        volume + area * r + bend * r * r / 2.0 + 4.0 / 3.0 * PI * r.powi(3),
        area + bend * r + 4.0 * PI * r * r,
    ]
}

fn check(name: &str, walls: &dyn Fn(&[Var]) -> Vec<Wall>, at: &[f64], r: f64) {
    let make = |p: &[Var]| {
        let sharp = within(&walls(p))?;
        let edges = sharp.sharp_edges()?;
        sharp.blended("round", &edges, &Shape::Round(p[p.len() - 1].clone()))
    };
    let mut all = at.to_vec();
    all.push(r);
    let m = rates_match(&make, &all, 1e-7);
    let cube = [
        [0.0, 0.0],
        [PI, 0.0],
        [PI / 2.0, 0.0],
        [PI / 2.0, PI / 2.0],
        [PI / 2.0, PI],
        [PI / 2.0, 1.5 * PI],
    ];
    let mut flat: Vec<[f64; 3]> = cube.iter().map(|w| [w[0], w[1], 40.0]).collect();
    flat.extend(
        walls(&Var::parameters(&all))
            .iter()
            .map(|w| [w[0].v, w[1].v, w[2].v]),
    );
    let [volume, area] = rounded(&flat, r);
    close(m.volume.value, volume, 1e-11, name);
    close(m.area.value, area, 1e-11, name);
}

/// Walls through the point (0, 0, 10) that lean at some angles, over a floor at 0.
fn spire(walls: &[(Var, f64)]) -> Vec<Wall> {
    let mut out = vec![[c(PI), c(0.0), c(0.0)]];
    for (tilt, turn) in walls {
        out.push([tilt.clone(), c(*turn), c(10.0) * cosine(tilt)]);
    }
    out
}

/// The ball rolls between the two steeper walls at the top.
#[test]
fn four_different_edges_meet_at_a_tip() {
    let walls = |p: &[Var]| {
        let [a, b] = [0, 1].map(|i| p[i].clone());
        spire(&[
            (a.clone(), 0.0),
            (b.clone(), PI / 2.0),
            (a, PI),
            (b, 1.5 * PI),
        ])
    };
    check("tip", &walls, &[0.9, 0.7], 0.8);
}

/// All walls of an even pyramid touch the ball at once.
#[test]
fn a_ball_touches_all_walls_of_a_pyramid() {
    for n in [4, 5, 6] {
        let walls = |p: &[Var]| {
            let wall = |k: usize| (p[0].clone(), 2.0 * PI * k as f64 / n as f64);
            spire(&(0..n).map(wall).collect::<Vec<_>>())
        };
        check("pyramid", &walls, &[0.8], 0.7);
    }
}

/// Five edges with no symmetry: the ball rests at three places.
#[test]
fn five_different_edges_meet_at_a_tip() {
    let walls = |p: &[Var]| {
        let turns = [0.0, 1.1, 2.5, 3.6, 5.0];
        let all: Vec<_> = (0..5).map(|k| (p[k].clone(), turns[k])).collect();
        spire(&all)
    };
    check("uneven tip", &walls, &[0.75, 0.82, 0.7, 0.86, 0.78], 0.6);
}

/// The same corner filled from the inside of a hollow, as if a round spire had been cut
/// out of the block.
#[test]
fn a_hollow_tip_is_filled() {
    let upright = |s: &Solid| -> Vec<usize> {
        let top = |e: &usize| s.distance_to_edge(*e, &[0.0, 0.0, 10.0]).unwrap() < 1e-6;
        s.sharp_edges().unwrap().into_iter().filter(top).collect()
    };
    let make = |p: &[Var], first: bool| {
        let [a, b, r] = [0, 1, 2].map(|i| p[i].clone());
        let wall = |tilt: &Var, turn: f64| (tilt.clone(), turn);
        let walls = [
            wall(&a, 0.0),
            wall(&b, PI / 2.0),
            wall(&a, PI),
            wall(&b, 1.5 * PI),
        ];
        let spire = within(&spire(&walls))?;
        let around = block("around", [c(90.0), c(90.0), c(30.0)])?;
        let around = around.moved(Z, c(0.0), [c(-45.0), c(-45.0), c(-10.0)]);
        let shape = Shape::Round(r);
        if first {
            let round = spire.blended("round", &upright(&spire), &shape)?;
            return boolean(&around, &round, Op::Difference);
        }
        let part = boolean(&around, &spire, Op::Difference)?;
        assert_eq!(upright(&part).len(), 4);
        part.blended("round", &upright(&part), &shape)
    };
    let at = [0.9, 0.7, 0.8];
    let m = rates_match(&|p| make(p, false), &at, 1e-7);
    let other = make(&Var::parameters(&at), true)
        .unwrap()
        .measure()
        .unwrap();
    close(m.volume.value, other.volume.value, 1e-12, "volume");
    close(m.area.value, other.area.value, 1e-12, "area");
}

/// If one wall of a pyramid leans more or less than the others, the ball rolls between
/// two walls or between the other two. The volume then has a different rate to each side.
#[test]
fn a_ball_on_four_walls_has_no_rate_where_they_part() {
    let turns = [0.0, PI / 2.0, PI, 1.5 * PI];
    let p = Var::parameters(&[0.8, 0.8, 0.7]);
    let tilts = [&p[0], &p[1], &p[1], &p[1]];
    let sharp = within(&spire(&[0, 1, 2, 3].map(|k| (tilts[k].clone(), turns[k])))).unwrap();
    let edges = sharp.sharp_edges().unwrap();
    let part = sharp.blended("round", &edges, &Shape::Round(p[2].clone()));
    let volume = part.unwrap().measure().unwrap().volume;
    assert_eq!(volume.gradient[0], None);
    assert_eq!(volume.gradient[1], None);
    assert!(volume.gradient[2].is_some());
}

/// Chamfers along the edges of an even pyramid end on a flat facet. Cutting along the
/// same planes gives the same part. No plane fits an uneven tip.
#[test]
fn chamfers_of_a_pyramid_end_on_one_facet() {
    let turns = [0.0, PI / 2.0, PI, 1.5 * PI];
    let upright = |s: &Solid| -> Vec<usize> {
        let top = |e: &usize| s.distance_to_edge(*e, &[0.0, 0.0, 10.0]).unwrap() < 1e-6;
        s.sharp_edges().unwrap().into_iter().filter(top).collect()
    };
    let make = |p: &[Var]| {
        let sharp = within(&spire(&turns.map(|t| (p[0].clone(), t))))?;
        sharp.blended("bevel", &upright(&sharp), &Shape::Flat(p[1].clone()))
    };
    let (tilt, d) = (0.8_f64, 1.2_f64);
    let m = rates_match(&make, &[tilt, d], 1e-7);
    // An edge runs along (1, 1, -k), and a line on the wall at a distance d from it.
    let k = tilt.tan();
    let mut walls = spire(&turns.map(|t| (c(tilt), t)));
    // Contacts on the wall towards x: (x, x - w, 10 - k x), where w is level.
    let w = d * (2.0 + k * k).sqrt() / (1.0 + k * k).sqrt();
    // The facet goes through the tips (x, 0), where w = x.
    walls.push([c(0.0), c(0.0), c(10.0 - k * w)]);
    for t in turns {
        // This plane leans less than the edge, and passes (w, 0, 10 - k w) and (0, w, ..).
        let lean = (k / 2.0_f64.sqrt()).atan();
        let far = (10.0 - k * w) * lean.cos() + w / 2.0_f64.sqrt() * lean.sin();
        walls.push([c(lean), c(t + PI / 4.0), c(far)]);
    }
    let cut = within(&walls).unwrap().measure().unwrap();
    close(m.volume.value, cut.volume.value, 1e-11, "volume");
    close(m.area.value, cut.area.value, 1e-11, "area");

    let tilts = [0.8, 0.6, 0.8, 0.6];
    let sharp = within(&spire(&[0, 1, 2, 3].map(|k| (c(tilts[k]), turns[k])))).unwrap();
    assert!(sharp
        .blended("bevel", &upright(&sharp), &Shape::Flat(c(1.0)))
        .is_err());
}

/// Three chamfers of different sizes end on the facet through the points where two of them
/// meet on a wall. If one is as large as the others together, they leave no facet.
#[test]
fn chamfers_of_three_sizes_share_a_corner() {
    let make = |p: &[Var]| {
        let s = block("cube", [c(20.0), c(20.0), c(20.0)])?;
        let edges = [[10.0, 0.0, 0.0], [0.0, 10.0, 0.0], [0.0, 0.0, 10.0]];
        let set = |k: usize| Ok((vec![s.edge_near(&edges[k])?], Shape::Flat(p[k].clone())));
        let sets = [0, 1, 2].map(set).into_iter().collect::<Result<Vec<_>>>()?;
        s.blended_each("bevel", &sets)
    };
    // What three bars with a triangle as section take off, less what they share. The bars
    // meet at `tip`, and the facet cuts that off.
    let exact = |[a, b, d]: [f64; 3], facet: bool| {
        let steps = 4000;
        let mut shared = 0.0;
        // At a height z, two bars cover strips and one the rest of a triangle.
        for k in 0..steps {
            let z = d.max(a).max(b) * (k as f64 + 0.5) / steps as f64;
            let (y, x) = ((a - z).max(0.0), (b - z).max(0.0));
            let strips = 20.0 * (x + y) - x * y;
            let past = |t: f64| t.max(0.0).powi(2) / 2.0;
            shared += (strips + past(d - x - y)) * d.max(a).max(b) / steps as f64;
        }
        let rest = (20.0 - d.max(a).max(b)) * d * d / 2.0;
        let tip = [(b + d - a) / 2.0, (a + d - b) / 2.0, (a + b - d) / 2.0];
        let points = [[b, a, 0.0], [d, 0.0, a], [0.0, d, b]];
        let [u, v, w] = points.map(|p| [0, 1, 2].map(|i: usize| p[i] - tip[i]));
        let turn = |i: usize, j: usize| v[i] * w[j] - v[j] * w[i];
        let cut = u[0] * turn(1, 2) + u[1] * turn(2, 0) + u[2] * turn(0, 1);
        8000.0 - shared - rest - if facet { cut.abs() / 6.0 } else { 0.0 }
    };
    for (sizes, faces, facet) in [([2.0, 2.5, 3.0], 10, true), ([1.0, 1.2, 3.0], 9, false)] {
        let m = rates_match(&make, &sizes, 1e-7);
        close(m.volume.value, exact(sizes, facet), 1e-7, "volume");
        let part = make(&Var::parameters(&sizes)).unwrap();
        assert_eq!(part.faces.len(), faces);
    }
}

#[test]
fn fillets_of_three_sizes_are_refused() {
    let s = block("cube", [c(20.0), c(20.0), c(20.0)]).unwrap();
    let edges = [[10.0, 0.0, 0.0], [0.0, 10.0, 0.0], [0.0, 0.0, 10.0]];
    let set = |k: usize| {
        let r = Shape::Round(c(1.0 + k as f64));
        (vec![s.edge_near(&edges[k]).unwrap()], r)
    };
    assert!(s.blended_each("fillet", &[0, 1, 2].map(set)).is_err());
}
