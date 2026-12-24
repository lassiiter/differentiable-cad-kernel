//! Fillets whose radius changes around an edge without ends, or that meet at a corner.

#[path = "common/rates.rs"]
mod rates;

use rates::rates_match;
use solidgrad_kernel::*;
use std::f64::consts::PI;

const Y: [f64; 3] = [0.0, 1.0, 0.0];

fn c(x: f64) -> Var {
    Var::from(x)
}

fn law(radii: &[Var]) -> Vec<(Var, Var)> {
    let last = (radii.len() - 1) as f64;
    let place = |k: usize| c(k as f64 / last);
    radii
        .iter()
        .enumerate()
        .map(|(k, r)| (place(k), r.clone()))
        .collect()
}

fn close(a: &Quantity, b: &Quantity, tol: f64) {
    let (a, b) = (a.value, b.value);
    assert!((a - b).abs() <= tol * b.abs(), "{a} against {b}");
}

/// The rim of a leaning rod on a plate, with three radii around it.
fn leaning_rod(lean: &Var) -> Result<(Solid, Vec<usize>)> {
    let plate = block("plate", [c(20.0), c(20.0), c(5.0)])?;
    let plate = plate.moved(Y, c(0.0), [c(-10.0), c(-10.0), c(-5.0)]);
    let rod = cylinder("rod", c(5.0), c(20.0))?;
    let rod = rod.moved(Y, lean.clone(), [c(0.0), c(0.0), c(-3.0)]);
    let s = boolean(&plate, &rod, Op::Union)?;
    let edge = s.edge_near(&[0.0, 5.0, 0.0])?;
    Ok((s, vec![edge]))
}

/// The start lies beside the edge, so the place where the law starts moves as well.
#[test]
fn a_radius_changes_around_an_edge_without_ends() {
    let make = |p: &[Var]| {
        let (s, edge) = leaning_rod(&p[0])?;
        let [a, b, d] = [1, 2, 3].map(|k| p[k].clone());
        let radii = law(&[a.clone(), b, d, a]);
        s.blended("fillet", &edge, &Shape::Varying(radii, [3.0, 7.0, 2.0]))
    };
    rates_match(&make, &[0.3, 1.0, 1.6, 1.3], 1e-7);
}

#[test]
fn an_even_radius_around_an_edge_makes_a_plain_fillet() {
    let (s, edge) = leaning_rod(&c(0.3)).unwrap();
    let even = Shape::Varying(law(&[c(1.0), c(1.0), c(1.0)]), [3.0, 7.0, 2.0]);
    let [a, b] = [even, Shape::Round(c(1.0))].map(|shape| {
        let part = s.blended("fillet", &edge, &shape).unwrap();
        part.measure().unwrap()
    });
    close(&a.volume, &b.volume, 1e-10);
    close(&a.area, &b.area, 1e-9);
}

fn skewed(width: &Var) -> Result<Solid> {
    let base = [
        [c(0.0), c(0.0)],
        [width.clone(), c(4.0)],
        [c(24.0), c(20.0)],
        [c(0.0), c(20.0)],
    ];
    let up = [c(1.2), c(0.0), c(20.0)];
    extrude("block", &Frame::ground(), &[polygon(&base)], &up)
}

fn at_origin(s: &Solid) -> Vec<usize> {
    let near = |e: &usize| s.distance_to_edge(*e, &[0.0; 3]).unwrap() < 1e-9;
    s.sharp_edges().unwrap().into_iter().filter(near).collect()
}

/// The three fillets leave the ball in the corner with its radius.
#[test]
fn three_changing_radii_meet_at_a_corner() {
    let make = |p: &[Var]| {
        let s = skewed(&p[0])?;
        let radii = law(&p[1..3]);
        s.blended("fillet", &at_origin(&s), &Shape::Varying(radii, [0.0; 3]))
    };
    rates_match(&make, &[20.0, 2.0, 3.0], 2e-7);
    // The normal does not jump where a fillet leaves the ball.
    let part = make(&[c(20.0), c(2.0), c(3.0)]).unwrap();
    let kind = |f: usize| part.surfaces[part.faces[f].surface].shape.kind;
    let ball = (0..part.faces.len()).find(|f| kind(*f) == Kind::Sphere);
    let ball = &part.faces[ball.unwrap()];
    for e in ball.loops.iter().flatten() {
        let e = &part.edges[e.edge];
        for t in [0.2, 0.5, 0.8] {
            let p = part.sample(e, e.range.0 + t * (e.range.1 - e.range.0));
            let [a, b] = e.between.map(|s| {
                part.surfaces[s]
                    .shape
                    .project(&p.as_ref().unwrap().p)
                    .normal
            });
            let cos: f64 = (0..3).map(|i| a[i] * b[i]).sum();
            assert!(1.0 - cos.abs() < 1e-12, "{cos}");
        }
    }
}

/// Radii that are the same from both ends need no start, and all corners get one ball.
#[test]
fn all_edges_of_a_cube_can_bulge_alike() {
    let cube = block("cube", [c(20.0), c(20.0), c(20.0)]).unwrap();
    let all = cube.sharp_edges().unwrap();
    let round = |radii: &[f64]| {
        let radii: Vec<Var> = radii.iter().map(|r| c(*r)).collect();
        cube.blended("fillet", &all, &Shape::Varying(law(&radii), [0.0; 3]))
            .unwrap()
            .measure()
            .unwrap()
            .volume
            .value
    };
    let r = 2.0_f64;
    let inner = 20.0 - 2.0 * r;
    let even = inner.powi(3)
        + 6.0 * inner * inner * r
        + 3.0 * PI * inner * r * r
        + 4.0 / 3.0 * PI * r.powi(3);
    assert!((round(&[2.0, 2.0, 2.0]) / even - 1.0).abs() < 1e-11);
    // The volume that each fillet takes off is the integral of (1 - pi/4) r^2 beyond the
    // balls, which rest a radius away from both ends.
    let shape = Law::level(&law(&[c(2.0), c(2.6), c(2.0)]), false, [true; 2]).unwrap();
    let n = 2000;
    let more: f64 = (0..n)
        .map(|k| shape.value((k as f64 + 0.5) / n as f64).powi(2) - r * r)
        .sum();
    let expected = even - 12.0 * (1.0 - PI / 4.0) * inner * more / n as f64;
    let v = round(&[2.0, 2.6, 2.0]);
    assert!((v / expected - 1.0).abs() < 1e-7, "{v} against {expected}");
}
