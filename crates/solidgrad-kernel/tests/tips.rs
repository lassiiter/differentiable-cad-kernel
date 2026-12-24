//! Surfaces that run to a point or close both ways: round parts stretched unevenly,
//! against the same parts before the stretch, and turned freeform sides that reach the axis.

mod common;

use common::build;
use solidgrad_kernel::*;
use std::collections::HashMap;

fn fixed(v: [f64; 3]) -> [Var; 3] {
    v.map(Var::from)
}

/// Stretched along each axis and sheared, by one parameter each.
fn map(p: &[Var]) -> Affine {
    let zero = || Var::from(0.0);
    Affine {
        axes: [
            [p[0].clone(), zero(), zero()],
            [p[3].clone(), p[1].clone(), zero()],
            [zero(), zero(), p[2].clone()],
        ],
        shift: fixed([1.0, 2.0, 3.0]),
    }
}

const STRETCH: [f64; 4] = [1.3, 0.8, 1.1, 0.2];

/// Volume with its rates against those before the stretch, and rates of the area
/// against its differences.
fn check(
    what: &str,
    values: &[f64],
    part: &dyn Fn(&[Var], &[Var]) -> Result<Solid>,
    plain: &dyn Fn(&[Var]) -> Result<Solid>,
) {
    let all: Vec<f64> = values.iter().chain(&STRETCH).copied().collect();
    let n = values.len();
    let made = |all: &[f64]| {
        let p = Var::parameters(all);
        part(&p[..n], &p[n..])
    };
    let s = made(&all).unwrap_or_else(|e| panic!("{what}: {e}"));
    let m = s.measure().unwrap_or_else(|e| panic!("{what}: {e}"));
    let before = plain(&Var::parameters(values))
        .unwrap()
        .measure()
        .unwrap()
        .volume;
    let grown = STRETCH[0] * STRETCH[1] * STRETCH[2];
    let want = grown * before.value;
    let off = (m.volume.value / want - 1.0).abs();
    println!("{what}: volume off {off:.1e} area {}", m.area.value);
    assert!(
        off < 1e-9,
        "{what}: volume {} is not {want}",
        m.volume.value
    );
    for k in 0..n + 4 {
        let want = match k.checked_sub(n) {
            Some(3) => 0.0,
            Some(i) => want / STRETCH[i],
            None => grown * before.gradient[k].unwrap(),
        };
        let got = m.volume.gradient[k].unwrap();
        assert!(
            (got - want).abs() < 1e-7 * grown * before.value,
            "{what}: rate {k} of the volume is {got}, not {want}"
        );
    }
    // All parameters move at once, each at a rate of its own.
    let ways: Vec<f64> = (0..n + 4).map(|k| 0.4 + 0.17 * k as f64).collect();
    let at = |h: f64| {
        let moved: Vec<f64> = all.iter().zip(&ways).map(|(x, w)| x + h * w).collect();
        made(&moved).unwrap().measure().unwrap().area.value
    };
    let slope = (at(1e-4) - at(-1e-4)) / 2e-4;
    let got: f64 = (m.area.gradient.iter().zip(&ways))
        .map(|(g, w)| g.unwrap() * w)
        .sum();
    assert!(
        (got - slope).abs() < 1e-6 * m.area.value,
        "{what}: the area changes by {slope}, not {got}"
    );
    // The mesh is closed, lies close and moves with the part.
    let mesh = s.mesh(48).unwrap_or_else(|e| panic!("{what}: {e}"));
    let mut sides: HashMap<[u32; 2], i32> = HashMap::new();
    for t in &mesh.triangles {
        for k in 0..3 {
            let (a, b) = (t[k], t[(k + 1) % 3]);
            *sides.entry([a.min(b), a.max(b)]).or_default() += if a < b { 1 } else { -1 };
        }
    }
    assert!(sides.values().all(|x| *x == 0), "{what}: the mesh is open");
    let volume: f64 = mesh
        .triangles
        .iter()
        .map(|t| {
            let [a, b, c] = t.map(|i| mesh.positions[i as usize]);
            (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
                + a[2] * (b[0] * c[1] - b[1] * c[0]))
                / 6.0
        })
        .sum();
    let off = (volume / want - 1.0).abs();
    println!("   mesh {} triangles, off {off:.1e}", mesh.triangles.len());
    assert!(off < 0.02, "{what}: the mesh holds {volume}, not {want}");
    // Other systems get the same part.
    let back = read_step(&s.to_step().unwrap()).unwrap();
    let back = back.iter().map(|p| {
        p.solid
            .as_ref()
            .unwrap_or_else(|e| panic!("{what}: {e}"))
            .measure()
            .unwrap()
    });
    let [volume, area] = back.fold([0.0; 2], |s, m| {
        [s[0] + m.volume.value, s[1] + m.area.value]
    });
    assert!(
        (volume / want - 1.0).abs() < 1e-8,
        "{what}: read back as {volume}"
    );
    assert!((area / m.area.value - 1.0).abs() < 1e-8);
}

/// An arc turned around the axis that it ends on, from the distance of its middle and
/// half the height.
fn lemon(p: &[Var]) -> Result<Solid> {
    let still = |x: f64| Var::from(x);
    build(
        "pointed_ball",
        &[p[0].clone(), still(0.0), p[1].clone(), still(360.0)],
    )
}

fn drill(r: &Var, at: [f64; 3], turn: f64) -> Result<Solid> {
    let drill = cylinder("drill", r.clone(), 80.0.into())?;
    let drill = drill.moved([1.0, 0.0, 0.0], 0.0.into(), fixed([0.0, 0.0, -40.0]));
    Ok(drill.moved([0.6, 0.8, 0.0], turn.into(), fixed(at)))
}

#[test]
fn whole_round_parts_stretch() {
    let parts: [(&str, &[f64]); 8] = [
        ("sphere", &[10.0]),
        ("torus", &[15.0, 5.0]),
        ("drilled_torus", &[15.0, 5.0, 2.0]),
        ("drilled_sharp_cone", &[10.0, 25.0, 2.0]),
        ("funnel", &[10.0, 25.0]),
        ("lemon", &[3.0, 9.0]),
        ("lemon", &[-3.0, 9.0]),
        ("two_spheres", &[10.0, 7.0, 9.0]),
    ];
    let only = std::env::var("ONLY").unwrap_or_default();
    let all: Vec<_> = parts.into_iter().filter(|p| p.0.contains(&only)).collect();
    together(&all, |(name, values)| {
        let plain = |p: &[Var]| match *name {
            "sphere" => sphere("ball", p[0].clone()),
            "lemon" => lemon(p),
            _ => build(name, p),
        };
        check(name, values, &|p, m| plain(p)?.mapped(&map(m)), &plain);
    });
}

#[test]
fn stretched_parts_can_be_cut() {
    let shapes: [(&str, &[f64]); 4] = [
        ("ball", &[10.0, 2.0]),
        ("ring", &[14.0, 5.0, 2.0]),
        ("cone", &[10.0, 25.0, 2.0]),
        ("lemon", &[-3.0, 9.0, 2.0]),
    ];
    let only = std::env::var("ONLY").unwrap_or_default();
    let mut all = vec![];
    for (name, values) in shapes.into_iter().filter(|p| p.0.contains(&only)) {
        let at = [(1.0, 1.5), (3.0, 0.7), (0.3, 0.1)];
        all.extend(at.into_iter().enumerate().map(|at| (name, values, at)));
    }
    together(&all, |(name, values, (k, (x, turn)))| {
        let whole = |p: &[Var]| match *name {
            "ball" => sphere("ball", p[0].clone()),
            "ring" => torus("ring", p[0].clone(), p[1].clone()),
            "cone" => cone("cone", p[0].clone(), 0.0.into(), p[1].clone()),
            _ => lemon(p),
        };
        let height = if *name == "cone" { 8.0 } else { 0.0 };
        let tool = |p: &[Var]| drill(&p[p.len() - 1], [*x, 0.5, height + 0.3], *turn);
        let op = if *k == 1 { Op::Union } else { Op::Difference };
        let plain = |p: &[Var]| boolean(&whole(p)?, &tool(p)?, op);
        let part = |p: &[Var], m: &[Var]| {
            let m = map(m);
            boolean(&whole(p)?.mapped(&m)?, &tool(p)?.mapped(&m)?, op)
        };
        check(&format!("{name} {k}"), values, &part, &plain);
    });
}

/// Each case on a thread of its own. Fails after all have run.
fn together<T: Sync>(all: &[T], run: impl Fn(&T) + Sync) {
    std::thread::scope(|s| {
        for x in all {
            s.spawn(|| run(x));
        }
    });
}

/// A curve from the outside to the axis at the top, and what it holds when turned.
/// Its poles are as far out as `r` and as high as `z` say.
fn bullet(r: &[Var], z: &[Var], turn: f64) -> Result<Solid> {
    let last = r.len() - 1;
    let at = |i: usize| [r[i].clone(), z[i].clone()];
    let mut sides = vec![Side {
        start: at(0),
        arc: None,
        spline: Some(Spline {
            degree: last,
            knots: vec![(0.0, 1), (1.0, 1)],
            poles: (1..last).map(at).collect(),
        }),
    }];
    sides.push(Side::line(at(last)));
    if r[0].v != 0.0 {
        sides.push(Side::line([0.0.into(), z[0].clone()]));
    }
    let frame = Frame {
        origin: fixed([0.0; 3]),
        x: fixed([1.0, 0.0, 0.0]),
        y: fixed([0.0, 0.0, 1.0]),
    };
    let up = fixed([0.0, 0.0, 1.0]);
    revolve(
        "bullet",
        &frame,
        &sides,
        &fixed([0.0; 3]),
        &up,
        &turn.to_radians().into(),
    )
}

#[test]
fn turned_curves_can_end_on_the_axis() {
    // Pointed and rounded at the top, and rounded or pointed below as well.
    let shapes: [(&str, &[f64], &[f64]); 4] = [
        ("pointed", &[5.0, 7.0, 3.0, 0.0], &[0.0, 5.0, 9.0, 12.0]),
        ("rounded", &[5.0, 7.0, 4.0, 0.0], &[0.0, 5.0, 11.0, 11.0]),
        (
            "egg",
            &[0.0, 5.0, 7.0, 4.0, 0.0],
            &[0.0, 0.0, 5.0, 11.0, 11.0],
        ),
        (
            "drop",
            &[0.0, 5.0, 7.0, 4.0, 0.0],
            &[0.0, 0.0, 5.0, 8.0, 13.0],
        ),
    ];
    let mut all = vec![];
    for (name, r, z) in shapes {
        for (turn, cut) in [
            (360.0, ""),
            (250.0, ""),
            (360.0, "drilled"),
            (360.0, "halved"),
        ] {
            all.push((name, r, z, turn, cut));
        }
    }
    together(&all, |(name, r, z, turn, cut)| {
        let n = r.len();
        let values: Vec<f64> = r[1..n - 1].iter().chain(z[1..].iter()).copied().collect();
        // Poles level with the top or the bottom stay so.
        let level = |i: usize| z[i] == z[n - 1] || z[i] == z[0];
        let part = |p: &[Var]| {
            let mut far: Vec<Var> = r.iter().map(|x| Var::from(*x)).collect();
            let mut high = vec![Var::from(z[0])];
            far[1..n - 1].clone_from_slice(&p[..n - 2]);
            for i in 1..n {
                let to = if z[i] == z[n - 1] { n - 1 } else { i };
                let own = p[n - 2 + to - 1].clone();
                high.push(if level(i) && z[i] == z[0] {
                    z[0].into()
                } else {
                    own
                });
            }
            let s = bullet(&far, &high, *turn)?;
            let tool = match *cut {
                "drilled" => drill(&1.0.into(), [1.5, 0.5, 6.0], 0.8)?,
                // Its side goes through the axis.
                "halved" => {
                    let half = block("half", fixed([40.0, 20.0, 40.0]))?;
                    half.moved([0.0, 0.0, 1.0], 0.0.into(), fixed([-20.0, 0.0, -10.0]))
                }
                _ => return Ok(s),
            };
            boolean(&s, &tool, Op::Difference)
        };
        let what = format!("{name} {turn} {cut}");
        let m = part(&Var::parameters(&values)).unwrap_or_else(|e| panic!("{what}: {e}"));
        let m = m.measure().unwrap_or_else(|e| panic!("{what}: {e}"));
        let volume = |p: &[f64]| {
            let plain: Vec<Var> = p.iter().map(|x| Var::from(*x)).collect();
            part(&plain).unwrap().measure().unwrap().volume.value
        };
        let text = part(&Var::parameters(&values)).unwrap().to_step().unwrap();
        let back = read_step(&text).unwrap().remove(0).solid;
        let back = back.unwrap_or_else(|e| panic!("{what}: {e}"));
        let off = back.measure().unwrap().volume.value / m.volume.value - 1.0;
        assert!(off.abs() < 1e-9, "{what}: read back off by {off}");
        if *cut != "drilled" {
            // Of a Bezier curve, by its poles.
            let choose =
                |i: usize| (0..i).fold(1.0, |c, j| c * (n - 1 - j) as f64 / (j + 1) as f64);
            let on = |poles: &[f64], t: f64| -> f64 {
                let part =
                    |i: usize| choose(i) * t.powi(i as i32) * (1.0 - t).powi((n - 1 - i) as i32);
                poles.iter().enumerate().map(|(i, p)| p * part(i)).sum()
            };
            let steps = 20_000;
            let disc = |k: usize| {
                let [a, b] = [k, k + 1].map(|k| k as f64 / steps as f64);
                on(r, 0.5 * (a + b)).powi(2) * (on(z, b) - on(z, a))
            };
            let left = if *cut == "halved" { 0.5 } else { 1.0 };
            let want = 0.5 * left * turn.to_radians() * (0..steps).map(disc).sum::<f64>();
            assert!(
                (m.volume.value / want - 1.0).abs() < 1e-7,
                "{what}: {} is not {want}",
                m.volume.value
            );
        }
        let ways: Vec<f64> = (0..values.len()).map(|k| 0.4 + 0.17 * k as f64).collect();
        let at = |h: f64| {
            let moved: Vec<f64> = values.iter().zip(&ways).map(|(x, w)| x + h * w).collect();
            volume(&moved)
        };
        let slope = (at(1e-4) - at(-1e-4)) / 2e-4;
        let got: f64 = (m.volume.gradient.iter().zip(&ways))
            .map(|(g, w)| g.unwrap() * w)
            .sum();
        assert!(
            (got / slope - 1.0).abs() < 1e-6,
            "{what}: the volume changes by {slope}, not {got}"
        );
    });
}

/// Every face moves out by the same distance, so the volume grows by the area.
#[test]
fn faces_that_run_to_a_smooth_tip_can_be_offset() {
    let stretch = |s: Solid| s.mapped(&map(&STRETCH.map(Var::from)));
    let round = |p: &[Var]| {
        let r = [p[0].clone(), 3.5.into(), 2.0.into(), 0.0.into()];
        let z = [0.0.into(), 2.5.into(), p[1].clone(), p[1].clone()];
        bullet(&r, &z, 360.0)
    };
    let part = |name: &str, p: &[Var]| match name {
        "ball" => stretch(sphere("ball", p[0].clone())?),
        "ring" => stretch(torus("ring", p[0].clone(), p[1].clone())?),
        "bullet" => round(p),
        // The edge runs around the tip, but not always forwards.
        _ => {
            let half = block("half", [20.0, 20.0, 20.0].map(Var::from))?;
            let to = [p[2].clone(), (-10.0).into(), (-10.0).into()];
            let half = half.moved([0.0, 0.0, 1.0], 0.0.into(), to);
            boolean(&round(p)?, &half, Op::Difference)
        }
    };
    let shapes: [(&str, &[f64]); 4] = [
        ("ball", &[5.0]),
        ("ring", &[7.0, 2.5]),
        ("bullet", &[2.5, 5.5]),
        ("cut bullet", &[2.5, 5.5, 0.4]),
    ];
    together(&shapes, |(name, values)| {
        let n = values.len();
        let moved = |by: f64, more: f64| {
            let all: Vec<f64> = values.iter().map(|x| x + more).chain([by]).collect();
            let p = Var::parameters(&all);
            let s = part(name, &p).unwrap_or_else(|e| panic!("{name}: {e}"));
            let out = s.offset("wall", &vec![p[n].clone(); s.faces.len()]);
            out.unwrap_or_else(|e| panic!("{name} by {by}: {e}"))
        };
        for by in [-0.2, 0.2] {
            let s = moved(by, 0.0);
            let m = s.measure().unwrap();
            let rate = m.volume.gradient[n].unwrap();
            println!("{name} by {by}: off {:.1e}", rate / m.area.value - 1.0);
            assert!(
                (rate / m.area.value - 1.0).abs() < 1e-8,
                "{name} by {by}: the volume grows by {rate}, not {}",
                m.area.value
            );
            // The sizes of the part move at once.
            let [low, high] = [-1e-4, 1e-4].map(|x| moved(by, x).measure().unwrap().volume.value);
            let slope = (high - low) / 2e-4;
            let got: f64 = m.volume.gradient[..n].iter().map(|g| g.unwrap()).sum();
            assert!(
                (got / slope - 1.0).abs() < 1e-6,
                "{name} by {by}: the volume changes by {slope}, not {got}"
            );
            let mesh = s.mesh(24).unwrap_or_else(|e| panic!("{name} by {by}: {e}"));
            assert!(mesh.triangles.len() > 50);
        }
    });
}

#[test]
fn a_sharp_tip_is_not_offset() {
    let s = cone("cone", 5.0.into(), 0.0.into(), 8.0.into()).unwrap();
    let s = s.mapped(&map(&STRETCH.map(Var::from))).unwrap();
    let out = s.offset("wall", &vec![0.2.into(); s.faces.len()]);
    assert!(out.unwrap_err().to_string().contains("sharp tip"));
}
