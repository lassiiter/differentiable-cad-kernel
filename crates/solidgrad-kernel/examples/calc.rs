//! Build a part from a postfix program and print its measurements as JSON:
//!
//! ```text
//! calc "p0 30 8 block  p1 20 cylinder 15 12 -5 shift  cut" 40 3 [--step file]
//! ```
//!
//! Numbers and `p0, p1, ...` push values. `+ - * /` combine two values.
//! `block`, `cylinder`, `cone`, `sphere` and `terrain` make solids from their dimensions.
//! `rounded` extrudes a rectangle with round corners: width, depth, radius, height.
//! `polygon` takes the x and y of each corner, the number of corners and a height.
//! `turned` takes corners as `polygon` does, as radius and height, and an angle in degrees.
//! `loft` takes sections, each as x and y of every corner and then z, followed by the
//! number of corners and the number of sections.
//! `sketch` is a `polygon` whose sides bend: each corner is followed by the x and y of a
//! control point. `curved` is a `loft` of such sections, and takes one more number, which
//! is 1 for smooth walls. `duct` runs from a square, by half its width, to a circle, by
//! its radius, over a height.
//! `ellipse` takes its half axes, the turn of the first one in degrees and a height.
//! `helix` takes the radii of the bar and of the helix, its height and its turns.
//! `sweep` carries an outline along a path that sets off upwards from the origin. It takes
//! the corners and their number, or a radius and 0 for a disc. Then x, y, z and a rounding
//! radius for each point of the path, their number, and 1 to join them smoothly, where the
//! last one is the direction at the end. Last come the size at the end and a twist.
//! `stretch` takes a factor for each axis, and `shear` the new direction of the z axis.
//! `round` and `bevel` blend every sharp edge by a size; `roundat` and `bevelat` only the
//! edge nearest to a point, given before the size.
//! `between` and `betweenat` take a radius and a share between `0`, flat, and `1`, round.
//! `shell` takes a point on each face to open, their number and the thickness.
//! `offset` moves every face outwards by a distance.
//! `draft` takes a point on each wall, their number, the height at which they
//! stay and the angle in degrees from the z axis. `move` takes such points, their
//! number and x y z.
//! `shift` takes x y z, and `rotx`, `roty`, `rotz` take degrees. `union`, `cut`
//! and `common` combine two solids.

use solidgrad_kernel::*;
use std::time::Instant;

enum Item {
    Number(Var),
    Solid(Box<Solid>),
}

struct Stack(Vec<Item>);

impl Stack {
    fn number(&mut self) -> Var {
        match self.0.pop() {
            Some(Item::Number(v)) => v,
            _ => panic!("expected a number"),
        }
    }
    fn numbers<const N: usize>(&mut self) -> [Var; N] {
        let mut out: [Var; N] = std::array::from_fn(|_| self.number());
        out.reverse();
        out
    }
    fn solid(&mut self) -> Solid {
        match self.0.pop() {
            Some(Item::Solid(s)) => *s,
            _ => panic!("expected a solid"),
        }
    }
}

fn level(z: Var) -> Frame {
    let mut frame = Frame::ground();
    frame.origin[2] = z;
    frame
}

/// Sides that bend, each given by where it starts and what it bends towards.
fn curved(st: &mut Stack, n: usize) -> Vec<Side> {
    let mut sides: Vec<Side> = (0..n)
        .map(|_| {
            let [x, y, a, b] = st.numbers();
            Side::bezier([x, y], vec![[a, b]])
        })
        .collect();
    sides.reverse();
    sides
}

fn run(program: &str, params: &[Var]) -> Result<Solid> {
    let mut st = Stack(Vec::new());
    for (i, word) in program.split_whitespace().enumerate() {
        let name = format!("{word}{i}");
        let solid = match word {
            "+" | "-" | "*" | "/" => {
                let [a, b] = st.numbers();
                st.0.push(Item::Number(match word {
                    "+" => a + b,
                    "-" => a - b,
                    "*" => a * b,
                    _ => a / b,
                }));
                continue;
            }
            "block" => block(&name, st.numbers())?,
            "cylinder" => {
                let [r, h] = st.numbers();
                cylinder(&name, r, h)?
            }
            "cone" => {
                let [a, b, h] = st.numbers();
                cone(&name, a, b, h)?
            }
            "terrain" => {
                // A wavy top over a 6 by 5 net, `a` high and `h` on average.
                let [w, d, h, a] = st.numbers();
                let wave = |k: usize| {
                    let (i, j) = ((k % 6) as f64, (k / 6) as f64);
                    (1.3 * i + 0.4).sin() * (0.9 * j - 0.3).cos()
                };
                let heights: Vec<Var> = (0..30)
                    .map(|k| h.clone() + a.clone() * Var::from(wave(k)))
                    .collect();
                terrain(&name, [w, d], [3, 3], [6, 5], &heights)?
            }
            "rounded" => {
                let [w, d, r, h] = st.numbers();
                let zero = || Var::from(0.0);
                let mut ring = Vec::new();
                // Each side runs to a corner, then turns around it.
                for (k, far) in [[true, false], [true, true], [false, true], [false, false]]
                    .into_iter()
                    .enumerate()
                {
                    let pick = |far: bool, size: &Var, by: &Var| match far {
                        true => size.clone() - by.clone(),
                        false => by.clone(),
                    };
                    let centre = [pick(far[0], &w, &r), pick(far[1], &d, &r)];
                    // Where the turn starts, and where the one before ended.
                    let (across, along) = (k % 2, 1 - k % 2);
                    let mut start = centre.clone();
                    start[along] = pick(far[along], if along == 0 { &w } else { &d }, &zero());
                    let mut end = centre.clone();
                    end[across] = pick(far[across], if across == 0 { &w } else { &d }, &zero());
                    ring.push(Side {
                        start,
                        arc: Some((centre, true)),
                        spline: None,
                    });
                    ring.push(Side {
                        start: end,
                        arc: None,
                        spline: None,
                    });
                }
                extrude(&name, &Frame::ground(), &[ring], &[zero(), zero(), h])?
            }
            "polygon" => {
                let [n, h] = st.numbers();
                let mut points: Vec<Point2> = (0..n.v as usize).map(|_| st.numbers()).collect();
                points.reverse();
                let along = [0.0.into(), 0.0.into(), h];
                extrude(&name, &Frame::ground(), &[polygon(&points)], &along)?
            }
            "torus" => {
                let [a, b] = st.numbers();
                torus(&name, a, b)?
            }
            "turned" => {
                let [n, angle] = st.numbers();
                let mut points: Vec<Point2> = (0..n.v as usize).map(|_| st.numbers()).collect();
                points.reverse();
                let axis = |k: usize| std::array::from_fn(|i| Var::from((i == k) as u8 as f64));
                let frame = Frame {
                    origin: axis(3),
                    x: axis(0),
                    y: axis(2),
                };
                let angle = angle * Var::from(std::f64::consts::PI / 180.0);
                revolve(&name, &frame, &polygon(&points), &axis(3), &axis(2), &angle)?
            }
            "loft" => {
                let m = st.number().v as usize;
                // From the last section to the first, like the sections themselves.
                let counts: Vec<usize> = (0..m).map(|_| st.number().v as usize).collect();
                let mut sections: Vec<(Frame, Vec<Side>)> = (counts.into_iter())
                    .map(|n| {
                        let mut frame = Frame::ground();
                        frame.origin[2] = st.number();
                        let mut points: Vec<Point2> = (0..n).map(|_| st.numbers()).collect();
                        points.reverse();
                        (frame, polygon(&points))
                    })
                    .collect();
                sections.reverse();
                loft(&name, &sections, false)?
            }
            "sketch" => {
                let [n, h] = st.numbers();
                let sides = curved(&mut st, n.v as usize);
                let along = [0.0.into(), 0.0.into(), h];
                extrude(&name, &Frame::ground(), &[sides], &along)?
            }
            "curved" => {
                let [n, m, smooth] = st.numbers();
                let mut sections: Vec<(Frame, Vec<Side>)> = (0..m.v as usize)
                    .map(|_| {
                        let z = st.number();
                        (level(z), curved(&mut st, n.v as usize))
                    })
                    .collect();
                sections.reverse();
                let join = if smooth.v > 0.0 { smooth_loft } else { loft };
                join(&name, &sections, false)?
            }
            "duct" => {
                let [a, r, h] = st.numbers();
                let corners = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]];
                let square = corners.map(|c| c.map(|k| a.clone() * Var::from(k)));
                let zero = || Var::from(0.0);
                let circle = Side::arc([r, zero()], [zero(), zero()], true);
                let sections = [(level(zero()), polygon(&square)), (level(h), vec![circle])];
                loft(&name, &sections, false)?
            }
            "ellipse" => {
                let [a, b, turn, h] = st.numbers();
                let ellipse = Ellipse {
                    center: [0.0.into(), 0.0.into()],
                    radii: [a, b],
                    turn: turn * Var::from(std::f64::consts::PI / 180.0),
                };
                let along = [0.0.into(), 0.0.into(), h];
                extrude(&name, &Frame::ground(), &[vec![ellipse.whole()?]], &along)?
            }
            "helix" => {
                let [tube, radius, height, turns] = st.numbers();
                helix(&name, tube, radius, height, turns)?
            }
            "sweep" => {
                let [m, smooth, size, twist] = st.numbers();
                let mut stops: Vec<[Var; 4]> = (0..m.v as usize).map(|_| st.numbers()).collect();
                stops.reverse();
                let n = st.number().v as usize;
                let outline = if n == 0 {
                    let (r, zero) = (st.number(), || Var::from(0.0));
                    vec![Side::arc([r, zero()], [zero(), zero()], true)]
                } else {
                    let mut points: Vec<Point2> = (0..n).map(|_| st.numbers()).collect();
                    points.reverse();
                    polygon(&points)
                };
                let rounding = |r: Var| (r.v != 0.0).then_some(r);
                let steps = if smooth.v == 0.0 {
                    stops
                        .into_iter()
                        .map(|[x, y, z, r]| Step::Line {
                            to: [x, y, z],
                            round: rounding(r),
                        })
                        .collect()
                } else {
                    let mut points: Vec<[Var; 3]> =
                        stops.into_iter().map(|[x, y, z, _]| [x, y, z]).collect();
                    vec![Step::Curve {
                        end: points.pop(),
                        start: Some([0.0, 0.0, 1.0].map(Var::from)),
                        points,
                    }]
                };
                let path = SweepPath {
                    start: [0.0; 3].map(Var::from),
                    steps,
                    closed: false,
                };
                let along = Along {
                    twist: twist * Var::from(std::f64::consts::PI / 180.0),
                    sizes: vec![[0.0.into(), 1.0.into()], [1.0.into(), size]],
                };
                sweep(&name, &Frame::ground(), &[outline], &path, &along)?
            }
            "round" | "bevel" | "between" | "roundat" | "bevelat" | "betweenat" => {
                let size = st.number();
                let shape = if word.starts_with("between") {
                    Shape::Between(st.number(), size)
                } else if word.starts_with("round") {
                    Shape::Round(size)
                } else {
                    Shape::Flat(size)
                };
                let at = word.ends_with("at").then(|| st.numbers::<3>().map(|v| v.v));
                let solid = st.solid();
                let edges = match at {
                    Some(p) => vec![solid.edge_near(&p)?],
                    None => solid.sharp_edges()?,
                };
                solid.blended(&name, &edges, &shape)?
            }
            "shell" => {
                let [n, t] = st.numbers();
                let open: Vec<[Var; 3]> = (0..n.v as usize).map(|_| st.numbers()).collect();
                let solid = st.solid();
                let open = open
                    .iter()
                    .map(|p| solid.face_near(&p.clone().map(|v| v.v), None))
                    .collect::<Result<Vec<_>>>()?;
                solid.shelled(&name, &t, &open)?
            }
            "draft" | "move" => {
                let to = if word == "draft" {
                    let [height, angle] = st.numbers();
                    [height, angle, 0.0.into()]
                } else {
                    st.numbers()
                };
                let n = st.number().v as usize;
                let on: Vec<[Var; 3]> = (0..n).map(|_| st.numbers()).collect();
                let solid = st.solid();
                let faces = on
                    .iter()
                    .map(|p| solid.face_near(&p.clone().map(|v| v.v), None))
                    .collect::<Result<Vec<_>>>()?;
                let up = [0.0, 0.0, 1.0].map(Var::from);
                if word == "move" {
                    let to = Placement::rotation(&up, &0.0.into(), to);
                    solid.placed_faces(&name, &faces, &to)?
                } else {
                    let [height, angle, _] = to;
                    let draft = Draft {
                        pull: up,
                        neutral: [0.0.into(), 0.0.into(), height],
                        angle: angle * Var::from(std::f64::consts::PI / 180.0),
                    };
                    solid.drafted(&name, &faces, &draft)?
                }
            }
            "offset" => {
                let by = st.number();
                let solid = st.solid();
                let by = vec![by; solid.faces.len()];
                solid.offset(&name, &by)?
            }
            "sphere" => sphere(&name, st.number())?,
            "shift" => {
                let by = st.numbers();
                st.solid().moved([1.0, 0.0, 0.0], 0.0.into(), by)
            }
            "stretch" | "shear" => {
                // Factors along the axes, or how far x and y move per z.
                let [a, b, c] = st.numbers();
                let (one, zero) = (Var::from(1.0), Var::from(0.0));
                let axes = if word == "stretch" {
                    [
                        [a, zero.clone(), zero.clone()],
                        [zero.clone(), b, zero.clone()],
                        [zero.clone(), zero.clone(), c],
                    ]
                } else {
                    [
                        [one.clone(), zero.clone(), zero.clone()],
                        [zero.clone(), one, zero.clone()],
                        [a, b, c],
                    ]
                };
                let shift = [0.0; 3].map(Var::from);
                st.solid().mapped(&Affine { axes, shift })?
            }
            "rotx" | "roty" | "rotz" => {
                let angle = st.number() * Var::from(std::f64::consts::PI / 180.0);
                let k = word.as_bytes()[3] - b'x';
                let axis = std::array::from_fn(|i| (i == k as usize) as u8 as f64);
                st.solid().moved(axis, angle, [0.0; 3].map(Var::from))
            }
            "union" | "cut" | "common" => {
                let (b, a) = (st.solid(), st.solid());
                let op = match word {
                    "union" => Op::Union,
                    "cut" => Op::Difference,
                    _ => Op::Intersection,
                };
                boolean(&a, &b, op)?
            }
            _ => {
                let value = match word.strip_prefix('p') {
                    Some(k) => params[k.parse::<usize>().expect("parameter")].clone(),
                    None => word.parse::<f64>().expect("number").into(),
                };
                st.0.push(Item::Number(value));
                continue;
            }
        };
        st.0.push(Item::Solid(Box::new(solid)));
    }
    Ok(st.solid())
}

fn nullable<T: std::fmt::Debug>(v: &[Option<T>]) -> String {
    let each = v
        .iter()
        .map(|x| x.as_ref().map_or("null".into(), |x| format!("{x:?}")));
    format!("[{}]", each.collect::<Vec<_>>().join(", "))
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let cut = args
        .iter()
        .position(|a| a == "--step")
        .unwrap_or(args.len());
    let values: Vec<f64> = args[1..cut]
        .iter()
        .map(|a| a.parse().expect("number"))
        .collect();
    let vars = Var::parameters(&values);
    let start = Instant::now();
    let solid = match run(&args[0], &vars) {
        Ok(s) => s,
        Err(e) => {
            println!("{{\"error\": \"{e}\"}}");
            return;
        }
    };
    let built = start.elapsed().as_secs_f64() * 1e3;
    let start = Instant::now();
    let m = solid.measure().expect("measure");
    let measured = start.elapsed().as_secs_f64() * 1e3;
    if let Some(path) = args.get(cut + 1) {
        std::fs::write(path, solid.to_step().expect("step")).expect("write");
    }
    let q = |q: &Quantity| {
        format!(
            "{{\"value\": {:?}, \"gradient\": {}}}",
            q.value,
            nullable(&q.gradient)
        )
    };
    let names: Vec<String> = (0..solid.edges.len()).map(|i| solid.edge_name(i)).collect();
    let spans = solid
        .edges
        .iter()
        .map(|e| Solid::spans(e).len() - 1)
        .max()
        .unwrap_or(0);
    let gap = solid
        .edges
        .iter()
        .map(|e| e.curve.tolerance)
        .fold(0.0, f64::max);
    let sine = solid
        .edges
        .iter()
        .map(|e| e.curve.min_sine)
        .fold(1.0, f64::min);
    let rates: Vec<_> = (0..solid.vertices.len())
        .map(|i| {
            (
                solid.vertices[i].p,
                solid.vertex_rate(i).expect("vertex rate"),
            )
        })
        .collect();
    let points: Vec<_> = rates.iter().map(|r| r.0).collect();
    let speeds: Vec<_> = rates.iter().map(|r| nullable(&r.1)).collect();
    println!(
        "{{\"faces\": {}, \"edges\": {names:?}, \"vertices\": {points:?}, \"vertex_rates\": [{}], \
         \"euler\": {}, \"max_spans\": {spans}, \"curve_gap\": {gap:?}, \"min_sine\": {sine:?}, \
         \"volume\": {}, \"area\": {}, \"centroid\": [{}, {}, {}], \
         \"build_ms\": {built:.3}, \"measure_ms\": {measured:.3}}}",
        solid.faces.len(),
        speeds.join(", "),
        solid.euler(),
        q(&m.volume),
        q(&m.area),
        q(&m.centroid[0]),
        q(&m.centroid[1]),
        q(&m.centroid[2]),
    );
}
