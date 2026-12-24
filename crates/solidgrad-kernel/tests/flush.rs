//! Rates to either side of shapes whose faces line up.

use solidgrad_kernel::*;
use std::f64::consts::PI;

const Z: [f64; 3] = [0.0, 0.0, 1.0];

fn var(v: f64) -> Var {
    Var::from(v)
}

fn at(s: Solid, by: [Var; 3]) -> Solid {
    s.moved(Z, var(0.0), by)
}

fn close(got: Option<f64>, want: f64, what: &str) {
    let got = got.unwrap_or_else(|| panic!("{what}: withheld, not {want}"));
    let slack = 1e-10 * (1.0 + want.abs());
    assert!((got - want).abs() < slack, "{what}: {got}, not {want}");
}

fn both(q: &Quantity, k: usize, want: [f64; 2], what: &str) {
    for (got, want) in q.sides[k].into_iter().zip(want) {
        close(got, want, what);
    }
    if want[0] == want[1] {
        close(q.gradient[k], want[0], what);
    } else {
        assert_eq!(q.gradient[k], None, "{what}");
    }
}

/// A 10 x 10 block beside or under a post, both of adjustable height.
fn pair(p: &[Var], post: Solid, by: [Var; 3]) -> Result<Solid> {
    let base = block("base", [var(10.0), var(10.0), p[0].clone()])?;
    boolean(&base, &at(post, by), Op::Union)
}

/// A post that ends level with the block it stands in.
#[test]
fn level_tops_have_a_rate_to_each_side() {
    let p = Var::parameters(&[5.0, 5.0]);
    let post = cylinder("post", var(2.0), p[1].clone()).unwrap();
    let part = pair(&p, post, [var(5.0), var(5.0), var(0.0)]).unwrap();
    let m = part.measure().unwrap();
    let disc = 4.0 * PI;
    both(&m.volume, 0, [100.0 - disc, 100.0], "block volume");
    both(&m.volume, 1, [0.0, disc], "post volume");
    both(&m.area, 0, [40.0 - 4.0 * PI, 40.0], "block area");
    both(&m.area, 1, [0.0, 4.0 * PI], "post area");
    // Together the whole top moves, and what each does alone does not add up.
    let slope = |way: &[f64]| part.slope(way).unwrap();
    close(slope(&[1.0, 1.0])[0], 100.0, "both up");
    close(slope(&[-1.0, -1.0])[0], -100.0, "both down");
    close(slope(&[1.0, 1.0])[1], 40.0, "area, both up");
    close(slope(&[-1.0, 2.0])[0], 3.0 * disc - 100.0, "apart");
    close(slope(&[0.0, 0.0])[0], 0.0, "at rest");
}

/// A block on top of another. Up into it nothing happens, and away from it a gap
/// opens with two new faces, so area jumps.
#[test]
fn a_gap_that_opens_has_no_area_rate() {
    let p = Var::parameters(&[5.0, 5.0]);
    let top = block("top", [var(4.0), var(6.0), var(3.0)]).unwrap();
    let m = pair(&p, top, [var(3.0), var(2.0), p[1].clone()]).unwrap();
    let m = m.measure().unwrap();
    both(&m.volume, 0, [100.0, 76.0], "block volume");
    both(&m.volume, 1, [24.0, 0.0], "top volume");
    close(m.area.sides[0][1], 20.0, "block area up");
    assert_eq!(m.area.sides[0][0], None);
    close(m.area.sides[1][0], 20.0, "top area down");
    assert_eq!(m.area.sides[1][1], None);
}

/// A drill that ends exactly at the far side. Any shorter leaves a thin skin.
#[test]
fn a_drill_can_end_at_the_far_side() {
    let p = Var::parameters(&[5.0, 0.0, 2.0]);
    let plate = block("plate", [var(10.0), var(10.0), p[0].clone()]).unwrap();
    let drill = cylinder("drill", p[2].clone(), var(9.0)).unwrap();
    let drill = at(drill, [var(5.0), var(5.0), p[1].clone()]);
    let part = boolean(&plate, &drill, Op::Difference).unwrap();
    let m = part.measure().unwrap();
    let disc = 4.0 * PI;
    both(&m.volume, 1, [0.0, disc], "depth volume");
    close(m.area.sides[1][0], 0.0, "area through");
    assert_eq!(m.area.sides[1][1], None);
    both(&m.volume, 2, [-20.0 * PI; 2], "radius volume");
    both(&m.area, 2, [10.0 * PI - 8.0 * PI; 2], "radius area");
}

/// Two rods of one radius on one axis, end to end.
#[test]
fn equal_rods_have_a_rate_to_each_side() {
    let p = Var::parameters(&[2.0, 2.0]);
    let low = cylinder("low", p[0].clone(), var(6.0)).unwrap();
    let high = cylinder("high", p[1].clone(), var(6.0)).unwrap();
    let high = at(high, [var(0.0), var(0.0), var(4.0)]);
    let m = boolean(&low, &high, Op::Union).unwrap().measure().unwrap();
    // They share two units of length.
    let wall = 4.0 * PI;
    both(&m.volume, 0, [4.0 * wall, 6.0 * wall], "volume");
    // Ends count twice where a step shows: once as a disc, once as a ring.
    let ends = 4.0 * PI;
    both(&m.area, 0, [4.0 * 2.0 * PI, 12.0 * PI + 2.0 * ends], "area");
}

/// A thin rod touches a thick one from inside and ends beyond it. Alone that
/// changes nothing. A block whose face runs along that line makes it matter which
/// of the two rods is wider there.
#[test]
fn a_hidden_contact_matters_once_it_is_cut() {
    let p = Var::parameters(&[1.0]);
    let thick = cylinder("thick", var(3.0), var(6.0)).unwrap();
    let thin = cylinder("thin", p[0].clone(), var(5.0)).unwrap();
    let thin = at(thin, [var(2.0), var(0.0), var(3.0)]);
    let rods = boolean(&thick, &thin, Op::Union).unwrap();
    close(rods.measure().unwrap().area.gradient[0], 4.0 * PI, "rods");
    let side = block("side", [var(9.0), var(9.0), var(4.0)]).unwrap();
    let side = at(side, [var(1.0), var(0.0), var(1.0)]);
    let m = boolean(&rods, &side, Op::Union).unwrap().measure().unwrap();
    assert!(m.volume.gradient[0].is_some());
    assert_eq!(m.area.gradient[0], None);
}

/// Deterministic whole numbers.
struct Dice(u64);

impl Dice {
    fn below(&mut self, n: u64) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        ((z ^ (z >> 31)) >> 8) % n
    }
}

const COUNT: usize = 5;

/// Round parts that touch in a point. Moving them together joins them, and area
/// is lost over an ellipse whose size follows from how both bend.
#[test]
fn touching_in_a_point_has_an_area_rate_to_each_side() {
    let p = Var::parameters(&[5.0]);
    let ball = |x: Var| at(sphere("ball", var(2.0)).unwrap(), [x, var(0.0), var(0.0)]);
    let other = sphere("other", var(3.0)).unwrap();
    let m = boolean(&other, &ball(p[0].clone()), Op::Union).unwrap();
    let m = m.measure().unwrap();
    both(&m.volume, 0, [0.0; 2], "two balls, volume");
    both(&m.area, 0, [24.0 / 5.0 * PI, 0.0], "two balls, area");
    let rod = cylinder("rod", var(3.0), var(20.0)).unwrap();
    let rod = at(rod, [0.0, 0.0, -10.0].map(var));
    let m = boolean(&rod, &ball(p[0].clone()), Op::Union).unwrap();
    let want = 4.0 * PI / (0.5 * (0.5 + 1.0 / 3.0_f64)).sqrt();
    both(&m.measure().unwrap().area, 0, [want, 0.0], "on a rod");
    // From inside, only the way out makes an opening.
    let p = Var::parameters(&[1.0]);
    let m = boolean(&other, &ball(p[0].clone()), Op::Difference).unwrap();
    let m = m.measure().unwrap();
    both(&m.area, 0, [0.0, -24.0 * PI], "a hollow");
}

/// Two equal rods side by side, one shifted sideways, so each gets ahead on
/// one half.
#[test]
fn equal_round_faces_can_shift_sideways() {
    let p = Var::parameters(&[0.0]);
    let rod = |h: f64| cylinder("rod", var(2.0), var(h)).unwrap();
    let upper = at(rod(4.0), [p[0].clone(), var(0.0), var(1.0)]);
    let m = boolean(&rod(3.0), &upper, Op::Union).unwrap();
    let m = m.measure().unwrap();
    both(&m.volume, 0, [-8.0, 8.0], "volume");
    both(&m.area, 0, [-12.0, 12.0], "area");
    let tapered = || cone("cone", var(2.0), var(1.0), var(3.0)).unwrap();
    let shifted = at(tapered(), [p[0].clone(), var(0.0), var(0.0)]);
    let m = boolean(&tapered(), &shifted, Op::Union).unwrap();
    let m = m.measure().unwrap();
    both(&m.volume, 0, [-9.0, 9.0], "cones, volume");
    // The sides grow by twice their slant height, and the ends by their widths.
    let area = 2.0 * 10.0_f64.sqrt() + 6.0;
    both(&m.area, 0, [-area, area], "cones, area");
}

/// A plate with rounded ends, and two bars along its straight side. The ends pass into
/// that side smoothly, so past them a bar and the plate part at no angle, and how
/// long both show depends on where the round part starts.
#[test]
fn a_smooth_edge_can_move_along_a_shared_face() {
    let p = Var::parameters(&[1.0]);
    let k = |v: f64| p[0].clone() * var(v);
    let line = |x: f64, y: f64| Side {
        start: [var(x), k(y)],
        arc: None,
        spline: None,
    };
    let arc = |x: f64, y: f64| Side {
        start: [var(x), k(y)],
        arc: Some(([var(13.0), k(y)], true)),
        spline: None,
    };
    let level = Frame {
        origin: [0.0, 0.0, -6.0].map(var),
        x: [1.0, 0.0, 0.0].map(var),
        y: [0.0, 1.0, 0.0].map(var),
    };
    let outline = vec![
        arc(0.0, -20.0),
        line(26.0, -20.0),
        arc(26.0, 20.0),
        line(0.0, 20.0),
    ];
    let up = [0.0, 0.0, 12.0].map(var);
    let plate = extrude("plate", &level, &[outline], &up).unwrap();
    let short = block("short", [var(4.0), k(40.0), var(3.0)]).unwrap();
    let short = at(short, [var(-4.0), k(-20.0), var(2.0)]);
    let long = block("long", [k(4.0), var(80.0), var(3.0)]).unwrap();
    let long = at(long, [k(-4.0), var(-40.0), var(2.0)]);
    let part = boolean(&plate, &short, Op::Union).unwrap();
    let part = boolean(&part, &long, Op::Union).unwrap();
    let m = part.measure().unwrap();
    both(&m.volume, 0, [12960.0, 13440.0], "volume");
    // Found by rebuilding with steps of 1e-5.
    both(&m.area, 0, [3120.0, 3464.0], "area");
}

/// Equal balls and equal rings in one place, that grow or move apart.
#[test]
fn balls_and_rings_that_coincide_have_a_rate_to_each_side() {
    let p = Var::parameters(&[2.0, 0.0]);
    let ball = |r: Var, y: Var| at(sphere("ball", r).unwrap(), [var(0.0), y, var(0.0)]);
    let two = |op| {
        let moved = ball(p[0].clone(), p[1].clone());
        boolean(&ball(var(2.0), var(0.0)), &moved, op).unwrap()
    };
    let m = two(Op::Union).measure().unwrap();
    both(&m.volume, 0, [0.0, 16.0 * PI], "grown, volume");
    both(&m.area, 0, [0.0, 16.0 * PI], "grown, area");
    both(&m.volume, 1, [-4.0 * PI, 4.0 * PI], "shifted, volume");
    both(&m.area, 1, [-4.0 * PI, 4.0 * PI], "shifted, area");

    // Seven eighths of one of them, so its face has edges.
    let corner = block("corner", [4.0; 3].map(var)).unwrap();
    let rest = boolean(&ball(var(2.0), var(0.0)), &corner, Op::Difference).unwrap();
    let moved = ball(p[0].clone(), p[1].clone());
    let m = boolean(&rest, &moved, Op::Intersection).unwrap();
    let m = m.measure().unwrap();
    both(&m.volume, 0, [14.0 * PI, 0.0], "cut, volume");
    both(&m.area, 0, [17.0 * PI, 0.0], "cut, area");
    both(
        &m.volume,
        1,
        [3.0 * PI, -4.0 * PI],
        "cut and shifted, volume",
    );

    let p = Var::parameters(&[1.0, 0.0]);
    let ring = |r: Var, z: Var| at(torus("ring", var(3.0), r).unwrap(), [var(0.0), var(0.0), z]);
    let moved = ring(p[0].clone(), p[1].clone());
    let m = boolean(&ring(var(1.0), var(0.0)), &moved, Op::Union).unwrap();
    let m = m.measure().unwrap();
    let around = 6.0 * PI;
    both(&m.volume, 0, [0.0, 2.0 * PI * around], "thicker, volume");
    both(&m.area, 0, [0.0, 2.0 * PI * around], "thicker, area");
    both(
        &m.volume,
        1,
        [-2.0 * around, 2.0 * around],
        "raised, volume",
    );
    both(&m.area, 1, [-2.0 * around, 2.0 * around], "raised, area");
}

/// A rod that touches the wall of a wider hole from inside. As it shifts sideways it runs
/// into the wall by the square of the way, in a strip as wide as the way is long.
#[test]
fn a_rod_that_shifts_beside_a_wider_wall_changes_area_at_once() {
    let p = Var::parameters(&[0.0, 0.0]);
    let (wide, thin, tall) = (1.5, 0.5, 2.0);
    let rod = |r: f64, to: [Var; 2]| {
        let [x, y] = to;
        at(
            cylinder("rod", var(r), var(tall)).unwrap(),
            [x, y, var(0.0)],
        )
    };
    let hole = |y: Var| rod(thin, [var(wide - thin), y]);
    // The distance between the axes grows to `sqrt(d^2 + s^2)`, which is more than it is
    // where they touch by `s^2 / 2 d`.
    let d: f64 = wide - thin;
    let bend = 1.0 / thin - 1.0 / wide;
    let strip = 2.0 * (1.0 / (d * bend)).sqrt() * tall;
    let part = |wall: Var, y: Var| {
        let round = rod(wide, [var(0.0), wall]);
        let part = boolean(&round, &hole(y), Op::Difference).unwrap();
        part.measure().unwrap()
    };
    let m = part(var(0.0), p[0].clone());
    both(&m.volume, 0, [0.0, 0.0], "shifted, volume");
    both(&m.area, 0, [2.0 * strip, -2.0 * strip], "shifted, area");
    assert_eq!(m.area.gradient[0], None);
    // Together with the wall, or by a turn of both, nothing changes.
    let m = part(p[0].clone(), p[0].clone());
    both(&m.area, 0, [0.0, 0.0], "both, area");
    let turned = |r: f64, x: f64| {
        let up = [0.0, 0.0, 1.0];
        let rod = cylinder("rod", var(r), var(tall)).unwrap();
        let rod = at(rod, [var(x), var(0.0), var(0.0)]);
        rod.moved(up, p[1].clone(), [0.0; 3].map(var))
    };
    let part = boolean(&turned(wide, 0.0), &turned(thin, d), Op::Difference).unwrap();
    both(&part.measure().unwrap().area, 1, [0.0, 0.0], "turned, area");
    // A turn of the rod alone about the middle of the wall keeps them in touch, too.
    let part = boolean(
        &rod(wide, [0.0, 0.0].map(var)),
        &turned(thin, d),
        Op::Difference,
    );
    let m = part.unwrap().measure().unwrap();
    both(&m.area, 1, [0.0, 0.0], "rolled, area");
}

/// Blocks and rods on a coarse grid, so that many faces line up.
fn random(seed: u64, p: &[Var]) -> Result<Solid> {
    let mut dice = Dice(seed.wrapping_mul(7919));
    let mut part: Option<Solid> = None;
    for i in 0..3 + dice.below(2) {
        // Every length follows one of the parameters, all of which are 1.
        let mut on = |low: u64, n: u64| {
            var((low + dice.below(n)) as f64) * p[dice.below(4) as usize].clone()
        };
        let place = [on(0, 3), on(0, 3), on(0, 3)];
        let size = [on(1, 4), on(1, 4), on(1, 4)];
        let name = format!("s{i}");
        let solid = if dice.below(3) == 0 {
            let [r, h, _] = size;
            let quarter = [0.0, 0.5 * PI][dice.below(2) as usize];
            cylinder(&name, r * var(0.5), h)?.moved([1.0, 0.0, 0.0], var(-quarter), place)
        } else {
            at(block(&name, size)?, place)
        };
        let op = [Op::Union, Op::Union, Op::Difference][dice.below(3) as usize];
        part = Some(match part {
            Some(a) => boolean(&a, &solid, op)?,
            None => solid,
        });
    }
    let turn = p[4].clone() * var(0.4);
    let placed = part
        .unwrap()
        .moved([1.0, 2.0, 2.0], turn, [var(1.0), p[1].clone(), var(0.0)]);
    Ok(placed)
}

fn values(s: &Solid) -> Result<[f64; 11]> {
    let m = s.measure()?;
    let mut all = vec![m.volume.value, m.area.value];
    all.extend(m.centroid.iter().chain(&m.spread).map(|q| q.value));
    Ok(all.try_into().unwrap())
}

/// The slope of rebuilt parts from here on, with an estimate of its error.
fn rebuilt(seed: u64, way: &[f64], base: &[f64; 11]) -> Option<[[f64; 2]; 11]> {
    let slope = |h: f64| -> Option<Vec<f64>> {
        let mut v = vec![*base];
        for k in 1..4 {
            let x: Vec<Var> = way.iter().map(|w| var(1.0 + k as f64 * h * w)).collect();
            v.push(values(&random(seed, &x).ok()?).ok()?);
        }
        let rule = [-11.0, 18.0, -9.0, 2.0];
        let sum = |o: usize| (0..4).map(|k| rule[k] * v[k][o]).sum::<f64>();
        Some((0..11).map(|o| sum(o) / (6.0 * h)).collect())
    };
    let (rough, fine) = (slope(2e-3)?, slope(5e-4)?);
    Some(std::array::from_fn(|o| {
        [fine[o], (fine[o] - rough[o]).abs()]
    }))
}

/// Compare every rate with rebuilt parts, and tell what is wrong. Returns how
/// many rates were right and how many were withheld though they seem to exist.
fn check(seed: u64, wrong: &mut Vec<String>) -> Option<[usize; 2]> {
    let part = random(seed, &Var::parameters(&[1.0; COUNT])).ok()?;
    let m = part.measure().ok()?;
    if part.kinks.is_empty() || part.faces.is_empty() {
        return None;
    }
    let base = values(&part).unwrap();
    let mut count = [0; 2];
    let mut dice = Dice(seed);
    let alone = |k: usize, s: f64| (0..COUNT).map(|i| if i == k { s } else { 0.0 }).collect();
    let mut ways: Vec<Vec<f64>> = (0..COUNT)
        .flat_map(|k| [alone(k, -1.0), alone(k, 1.0)])
        .collect();
    for _ in 0..3 {
        ways.push((0..COUNT).map(|_| dice.below(5) as f64 - 2.0).collect());
    }
    for (w, way) in ways.iter().enumerate() {
        let slope = part.slope(way).unwrap();
        let sides = (w < 2 * COUNT).then(|| {
            // Both ways to ask must give the same answer.
            let all = [&m.volume, &m.area].into_iter().chain(&m.centroid);
            let side = |q: &Quantity| {
                let sides = q.sides.get(w / 2).unwrap_or(&[Some(0.0); 2]);
                sides[w % 2].map(|x| x * way[w / 2])
            };
            all.chain(&m.spread).map(side).collect::<Vec<_>>()
        });
        let want = rebuilt(seed, way, &base);
        for (o, got) in slope.iter().enumerate() {
            let truth = want.map(|w| w[o]);
            let tell = |what: &str| {
                format!("seed {seed}, output {o}, way {way:?}: {what}, rebuilt {truth:?}")
            };
            if let Some(side) = sides.as_ref().map(|s| s[o]) {
                let same = match (side, got) {
                    (Some(a), Some(b)) => (a - b).abs() < 1e-8 * (1.0 + a.abs()),
                    (a, b) => a == *b,
                };
                if !same {
                    wrong.push(tell(&format!("side {side:?} but slope {got:?}")));
                }
            }
            let Some([want, error]) = truth else {
                continue;
            };
            let size = 1.0 + base[o].abs() + want.abs();
            match got {
                Some(got) => {
                    let off = (got - want).abs();
                    // Where a tangent contact opens, rebuilt slopes are off by
                    // the root of the step. Halving that twice halves the error.
                    let slow = (off - error).abs() < 0.1 * error;
                    if off < 1e-4 * size + 2.0 * error && (error < 0.05 * size || slow) {
                        count[0] += 1;
                    } else {
                        wrong.push(tell(&format!("slope {got}")));
                    }
                }
                None if error < 1e-4 * size => count[1] += 1,
                None => {}
            }
        }
    }
    Some(count)
}

/// Rebuilt parts never decide a rate. Here they check all of them.
#[test]
fn random_parts_agree_with_rebuilt_ones() {
    let range = |name: &str, or: u64| std::env::var(name).map_or(or, |s| s.parse().unwrap());
    let (from, to) = (range("FROM", 0), range("TO", 24));
    let (mut total, mut wrong) = ([0; 3], vec![]);
    for seed in from..to {
        if let Some([right, withheld]) = check(seed, &mut wrong) {
            total = [total[0] + 1, total[1] + right, total[2] + withheld];
            if withheld > 0 {
                println!("seed {seed}: {right} right, {withheld} withheld");
            }
        }
    }
    println!("parts, rates checked, withheld though they exist: {total:?}");
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
    assert!(total[0] * 3 > (to - from) as usize && total[1] > 30 * total[2]);
}
