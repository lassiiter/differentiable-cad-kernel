//! Programs evaluated by the geometry core, `solidgrad-kernel`.
//!
//! Construction carries derivatives through every operation, so there is no
//! rule per operation here and no probing.

use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::PI;
use std::panic::{catch_unwind, AssertUnwindSafe};

use solidgrad_kernel::{
    self as kernel, Frame, Kind, Op, Placement, Point2, Real, Shape, Side, Var,
};

use crate::error::CoreError;
use crate::expr::{At, Expr, SOLVED};
use crate::pick::{self, Names, Picker};
use crate::program::{
    EdgeQuerySpec, FaceRefSpec, HoleLoopSpec, NodeOp, PathSpec, PlaneSpec, ProfileSpec, Program,
    SegmentSpec, StepSpec,
};
use crate::second::second;
use crate::solve::{solve, Solved};

type Vec3 = [Var; 3];

/// Evaluates expressions together with their derivatives.
pub(crate) struct Values<'a> {
    theta: At<'a>,
    /// Derivatives of the solved values in every parameter.
    rates: &'a [Vec<f64>],
    /// Parameters at a corner of some expression, where it has no derivative.
    pub kinks: BTreeSet<usize>,
}

impl<'a> Values<'a> {
    pub fn new(theta: &'a [f64], solved: &'a Solved) -> Self {
        Values {
            theta: At {
                params: theta,
                solved: &solved.values,
            },
            rates: &solved.rates,
            kinks: solved.kinks.clone(),
        }
    }

    pub fn get(&mut self, e: &Expr) -> Result<Var, CoreError> {
        let mut used = BTreeSet::new();
        e.collect_params(&mut used);
        let v = e.eval(self.theta)?;
        if used.is_empty() {
            return Ok(v.into());
        }
        let mut d = vec![0.0; self.theta.params.len()];
        let own: Vec<usize> = used.into_iter().collect();
        for &k in &own {
            let slope = e.eval_dual(self.theta, k)?.map(|x| x.dual);
            let slope = slope.filter(|x| x.is_finite());
            if k < SOLVED {
                match slope {
                    Some(x) => d[k] += x,
                    None => {
                        self.kinks.insert(k);
                    }
                }
                continue;
            }
            for (p, rate) in self.rates[k - SOLVED].iter().enumerate() {
                match slope {
                    Some(x) => d[p] += x * rate,
                    None if *rate != 0.0 => {
                        self.kinks.insert(p);
                    }
                    None => {}
                }
            }
        }
        // How the rates change, where that can be told.
        let free = own.iter().all(|k| *k < SOLVED);
        let Some(second) = free.then(|| second(e, self.theta, &own)).flatten() else {
            return Ok(Var::with_rates(v, d));
        };
        let n = own.len();
        let mut bend = Vec::new();
        if second.h.iter().any(|h| *h != 0.0) {
            bend = vec![0.0; d.len()];
            (own.iter().enumerate()).for_each(|(i, &k)| bend[k] = second.h[i * n + i]);
        }
        let mixed = (0..n * n).any(|i| i % n != i / n && second.h[i] != 0.0);
        Ok(Var { v, d, bend, mixed })
    }

    fn all<const N: usize>(&mut self, e: [&Expr; N]) -> Result<[Var; N], CoreError> {
        let mut out: [Var; N] = std::array::from_fn(|_| Var::from(0.0));
        for (o, e) in out.iter_mut().zip(e) {
            *o = self.get(e)?;
        }
        Ok(out)
    }

    /// A point or direction that only selects something.
    fn plain(&self, e: &[Expr; 3]) -> Result<[f64; 3], CoreError> {
        Ok([
            e[0].eval(self.theta)?,
            e[1].eval(self.theta)?,
            e[2].eval(self.theta)?,
        ])
    }

    /// The cross-section of an edge blend on a part.
    fn section(
        &mut self,
        i: usize,
        node: &NodeOp,
        part: &Part,
        names: &BTreeMap<String, String>,
    ) -> Result<Shape, CoreError> {
        let NodeOp::EdgeBlend {
            size,
            shape,
            other,
            face,
            radii,
            start,
            ..
        } = node
        else {
            unreachable!("only edge blends have a section")
        };
        let bad = |what: &str| {
            Err(CoreError::InvalidSpec(format!(
                "node {i} edge_blend: {what}"
            )))
        };
        if !radii.is_empty() {
            let (Some(start), None) = (start, other) else {
                return bad("changing radii need the point where they start, and no second length");
            };
            let radii = radii.iter().map(|[t, r]| Ok((self.get(t)?, self.get(r)?)));
            let radii = radii.collect::<Result<_, CoreError>>()?;
            return Ok(Shape::Varying(radii, part.local(self.plain(start)?)));
        }
        if let Some(other) = other {
            let Some(face) = face else {
                return bad("a chamfer of two lengths needs the face that the first one is on");
            };
            let found = match &face.pick {
                Some(pick) => pick::faces(i, part, pick, self.theta, names)?,
                None => vec![pick_face(i, "edge_blend", part, face, self, names)?],
            };
            let name = |f: &usize| &part.solid.surfaces[part.solid.faces[*f].surface].name;
            let of = name(&found[0]);
            if found.iter().any(|f| name(f) != of) {
                return bad("the first length can only be measured on one face");
            }
            let by = self.all([size, other])?;
            return Ok(Shape::Uneven(by, of.clone()));
        }
        let (size, mut share) = (self.get(size)?, self.get(shape)?);
        let moving = share.d.iter().enumerate().filter(|(_, d)| **d != 0.0);
        if share.v <= 0.0 || share.v >= 1.0 {
            // Beyond either end the shape stays as it is.
            self.kinks.extend(moving.map(|(k, _)| k));
            share = share.v.clamp(0.0, 1.0).into();
        }
        Ok(if share.v == 1.0 {
            Shape::Round(size)
        } else {
            Shape::Between(size, share)
        })
    }

    fn vec3(&mut self, e: &[Expr; 3]) -> Result<Vec3, CoreError> {
        self.all([&e[0], &e[1], &e[2]])
    }

    /// Two values that must stay equal. Parameters that part them are kinks.
    fn tie(&mut self, a: &Var, b: &Var, what: &str) -> Result<(), CoreError> {
        let gap = a.clone() - b.clone();
        if gap.v.abs() > 1e-6 {
            return Err(CoreError::CadBuild(format!("sketch profile: {what}")));
        }
        let parting = gap.d.iter().enumerate().filter(|(_, d)| d.abs() > 1e-9);
        self.kinks.extend(parting.map(|(k, _)| k));
        Ok(())
    }

    fn points(&mut self, points: &[[Expr; 2]]) -> Result<Vec<Point2>, CoreError> {
        let point = |p: &[Expr; 2]| self.all([&p[0], &p[1]]);
        points.iter().map(point).collect()
    }

    fn sides(
        &mut self,
        points: &[[Expr; 2]],
        segments: &[SegmentSpec],
    ) -> Result<Vec<Side>, CoreError> {
        if segments.is_empty() {
            if points.len() < 3 {
                return Err(CoreError::InvalidSpec(
                    "a sketch loop requires segments or at least 3 vertices".into(),
                ));
            }
            return Ok(kernel::polygon(&self.points(points)?));
        }
        let mut sides = Vec::new();
        let mut ends: Vec<Point2> = Vec::new();
        for s in segments {
            let (start, end) = s.ends();
            let start = self.all([&start[0], &start[1]])?;
            let mut end = self.all([&end[0], &end[1]])?;
            let side = match s {
                SegmentSpec::Line { .. } => Side::line(start),
                SegmentSpec::Arc { center, ccw, .. } => {
                    let c = self.all([&center[0], &center[1]])?;
                    let reach = |p: &Point2| {
                        let [x, y] = [0, 1].map(|i| p[i].clone() - c[i].clone());
                        (x.clone() * x + y.clone() * y).sqrt()
                    };
                    self.tie(
                        &reach(&start),
                        &reach(&end),
                        "an arc's ends are not on one circle",
                    )?;
                    Side::arc(start, c, *ccw)
                }
                SegmentSpec::EllipseArc {
                    center,
                    radii,
                    rotation_deg,
                    ccw,
                    ..
                } => {
                    let ellipse = kernel::Ellipse {
                        center: self.all([&center[0], &center[1]])?,
                        radii: self.all([&radii[0], &radii[1]])?,
                        turn: radians(self.get(rotation_deg)?),
                    };
                    let whole =
                        segments.len() == 1 && [0, 1].map(|k| start[k].v == end[k].v) == [true; 2];
                    let made = if whole {
                        ellipse.whole()
                    } else {
                        ellipse.between(&start, &end, *ccw)
                    };
                    let made =
                        made.map_err(|e| CoreError::CadBuild(format!("sketch profile: {e}")))?;
                    if whole {
                        end = made.start.clone();
                    }
                    made
                }
                SegmentSpec::Bezier { controls, .. } => Side::bezier(start, self.points(controls)?),
                SegmentSpec::Spline {
                    points,
                    start_tangent,
                    end_tangent,
                    closed,
                    ..
                } => {
                    let mut way = |w: &Option<[Expr; 2]>| match w {
                        Some([x, y]) => self.all([x, y]).map(Some),
                        None => Ok(None),
                    };
                    let ways = [way(start_tangent)?, way(end_tangent)?];
                    let mut through = vec![start];
                    through.extend(self.points(points)?);
                    if !closed {
                        through.push(end.clone());
                    }
                    let made = if *closed {
                        Side::around(&through)
                    } else {
                        Side::through(&through, ways)
                    };
                    made.map_err(|e| CoreError::CadBuild(format!("sketch profile: {e}")))?
                }
            };
            sides.push(side);
            ends.push(end);
        }
        for (i, end) in ends.iter().enumerate() {
            let next = sides[(i + 1) % sides.len()].start.clone();
            for k in 0..2 {
                self.tie(&end[k], &next[k], "the loop is not closed")?;
            }
        }
        Ok(sides)
    }

    fn profile(
        &mut self,
        p: &ProfileSpec,
        holes: &[HoleLoopSpec],
    ) -> Result<(Frame, Vec<Vec<Side>>), CoreError> {
        let frame = Frame {
            origin: self.vec3(&p.origin)?,
            x: self.vec3(&p.x_dir)?,
            y: self.vec3(&p.y_dir)?,
        };
        let mut rings = vec![self.sides(&p.points, &p.segments)?];
        for h in holes {
            rings.push(self.sides(&h.points, &h.segments)?);
        }
        Ok((frame, rings))
    }
}

impl Values<'_> {
    /// A path seen from its start, and where that is.
    fn path(&mut self, spec: &PathSpec) -> Result<(kernel::SweepPath, Vec3), CoreError> {
        let home = self.vec3(&spec.start)?;
        let mut steps = Vec::new();
        for step in &spec.steps {
            let mut point = |p: &[Expr; 3]| Ok::<_, CoreError>(sum(&self.vec3(p)?, &home, -1.0));
            steps.push(match step {
                StepSpec::Line { to, radius } => kernel::Step::Line {
                    to: point(to)?,
                    round: radius.as_ref().map(|r| self.get(r)).transpose()?,
                },
                StepSpec::Arc { to, through } => kernel::Step::Arc {
                    to: point(to)?,
                    through: through.as_ref().map(point).transpose()?,
                },
                StepSpec::Curve {
                    points,
                    start_dir,
                    end_dir,
                } => kernel::Step::Curve {
                    points: points.iter().map(point).collect::<Result<_, _>>()?,
                    start: start_dir.as_ref().map(|d| self.vec3(d)).transpose()?,
                    end: end_dir.as_ref().map(|d| self.vec3(d)).transpose()?,
                },
            });
        }
        let path = kernel::SweepPath {
            start: none(),
            steps,
            closed: spec.closed,
        };
        Ok((path, home))
    }
}

fn unit(v: &Vec3, what: &str) -> Result<Vec3, CoreError> {
    let [x, y, z] = v.clone().map(|a| a.clone() * a);
    let len = (x + y + z).sqrt();
    if len.v.is_nan() || len.v < 1e-12 {
        return Err(CoreError::CadBuild(format!("{what} is zero")));
    }
    Ok(v.clone().map(|a| a / len.clone()))
}

/// The frame of a plane, and the parameters without a rate.
/// Its first axis is `x` as far as that lies in the plane, or one that changes
/// smoothly with the normal.
pub(crate) fn plane(
    theta: &[f64],
    solved: &Solved,
    spec: &PlaneSpec,
) -> Result<(Frame, BTreeSet<usize>), CoreError> {
    let mut at = Values::new(theta, solved);
    let mut used = BTreeSet::new();
    let ways = [Some(&spec.origin), Some(&spec.normal), spec.x_dir.as_ref()];
    for e in ways.into_iter().flatten().flatten() {
        e.collect_params(&mut used);
    }
    let known = |k: usize| solved.values.get(k).is_some_and(|x| x.is_finite());
    if used.iter().any(|k| *k >= SOLVED && !known(*k - SOLVED)) {
        return Err(CoreError::InvalidSpec(
            "a plane uses a constrained value that the part does not depend on, \
             so it was not solved"
                .into(),
        ));
    }
    let origin = at.vec3(&spec.origin)?;
    let z = unit(&at.vec3(&spec.normal)?, "a plane's normal")?;
    let turn = match &spec.x_dir {
        None => facing(z, none()).turn,
        Some(x) => {
            let x = at.vec3(x)?;
            let [a, b, c]: Vec3 = std::array::from_fn(|k| x[k].clone() * z[k].clone());
            let up = a + b + c;
            let flat = std::array::from_fn(|k| x[k].clone() - z[k].clone() * up.clone());
            let x = unit(&flat, "a plane's first axis, seen along its normal,")?;
            let y = cross(&z, &x);
            std::array::from_fn(|i| [x[i].clone(), y[i].clone(), z[i].clone()])
        }
    };
    let axis = |k: usize| std::array::from_fn(|i| turn[i][k].clone());
    let frame = Frame {
        origin,
        x: axis(0),
        y: axis(1),
    };
    Ok((frame, at.kinks))
}

fn cross(a: &Vec3, b: &Vec3) -> Vec3 {
    std::array::from_fn(|i| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        a[j].clone() * b[k].clone() - a[k].clone() * b[j].clone()
    })
}

fn radians(v: Var) -> Var {
    v * Var::from(PI / 180.0)
}
fn none() -> Vec3 {
    [0.0; 3].map(Var::from)
}
pub(crate) fn shift(by: Vec3) -> Placement {
    Placement::rotation(&[0.0, 0.0, 1.0].map(Var::from), &0.0.into(), by)
}

/// Turn the z axis to a unit normal, then shift.
fn facing(z: Vec3, by: Vec3) -> Placement {
    // The helper axis is fixed, so the frame changes smoothly with `z`.
    let k = (0..3)
        .min_by(|&a, &b| z[a].v.abs().total_cmp(&z[b].v.abs()))
        .unwrap();
    let side: Vec3 = std::array::from_fn(|i| Var::from((i == k) as u8 as f64));
    let x = cross(&side, &z);
    let len = x
        .iter()
        .fold(Var::from(0.0), |s, a| s + a.clone() * a.clone())
        .sqrt();
    let x = x.map(|a| a / len.clone());
    let y = cross(&z, &x);
    Placement {
        turn: std::array::from_fn(|i| [x[i].clone(), y[i].clone(), z[i].clone()]),
        ..shift(by)
    }
}

/// Rotate about an axis through a point.
fn swing(origin: &Vec3, axis: &Vec3, angle: &Var) -> Placement {
    shift(origin.clone().map(|v| -v))
        .then(&Placement::rotation(axis, angle, none()))
        .then(&shift(origin.clone()))
}

pub(crate) fn sum(a: &Vec3, b: &Vec3, sign: f64) -> Vec3 {
    std::array::from_fn(|k| a[k].clone() + b[k].clone() * Var::from(sign))
}

/// A solid kept near the origin, and where that origin is. Numbers far from
/// zero are coarse, so a part far away would lose precision otherwise.
#[derive(Clone)]
pub(crate) struct Part {
    pub solid: kernel::Solid,
    pub at: Vec3,
}

impl Part {
    fn placed(&self, m: &Placement) -> Part {
        let turn = Placement {
            shift: none(),
            ..m.clone()
        };
        Part {
            solid: self.solid.placed(&turn),
            at: m.point(&self.at),
        }
    }

    fn shifted(&self, by: &Vec3) -> Part {
        Part {
            solid: self.solid.clone(),
            at: sum(&self.at, by, 1.0),
        }
    }

    fn combined(&self, other: &Part, op: Op) -> Result<Part, kernel::Error> {
        let tool = other.solid.placed(&shift(sum(&other.at, &self.at, -1.0)));
        Ok(Part {
            solid: kernel::boolean(&self.solid, &tool, op)?,
            at: self.at.clone(),
        })
    }

    pub fn picker<'a>(&'a self, theta: At<'a>, names: &'a Names) -> Result<Picker<'a>, CoreError> {
        Picker::new(&self.solid, self.at.each_ref().map(|x| x.v), theta, names)
    }

    /// A point given in world coordinates.
    pub fn local(&self, p: [f64; 3]) -> [f64; 3] {
        std::array::from_fn(|k| p[k] - self.at[k].v)
    }
}

/// A part with the parameters whose rates do not exist.
pub(crate) struct Built {
    pub part: Part,
    pub kinks: BTreeSet<usize>,
    pub names: Names,
    pub solved: Solved,
}

/// Build a program's part. A failed check inside the core is an error too.
pub(crate) fn build(program: &Program, theta: &[f64]) -> Result<Built, CoreError> {
    let make = || match program.spec().fit {
        Some(fit) => kernel::with_fit(fit, || evaluate(program, theta)),
        None => evaluate(program, theta),
    };
    catch_unwind(AssertUnwindSafe(make)).unwrap_or_else(|cause| {
        let text = cause.downcast_ref::<String>().cloned();
        let text = text.or_else(|| cause.downcast_ref::<&str>().map(|s| s.to_string()));
        Err(CoreError::KernelPanic(text.unwrap_or_default()))
    })
}

fn evaluate(program: &Program, theta: &[f64]) -> Result<Built, CoreError> {
    let spec = program.spec();
    if theta.len() != spec.num_params {
        return Err(CoreError::ParamCountMismatch {
            expected: spec.num_params,
            got: theta.len(),
        });
    }
    let solved = solve(program, theta)?;
    let mut values = Values::new(theta, &solved);
    let mut done: Vec<Option<Part>> = Vec::new();
    let mut names = BTreeMap::new();
    for i in 0..spec.nodes.len() {
        let part = if program.is_reachable(i) {
            let part = operate(i, program, &mut values, &done, &names)?;
            name_faces(i, &part.solid, &mut names);
            Some(part)
        } else {
            None
        };
        done.push(part);
    }
    let part = done
        .swap_remove(spec.output)
        .expect("the output is reachable");
    Ok(Built {
        part,
        kinks: std::mem::take(&mut values.kinks),
        names,
        solved,
    })
}

fn operate(
    i: usize,
    program: &Program,
    at: &mut Values,
    done: &[Option<Part>],
    names: &BTreeMap<String, String>,
) -> Result<Part, CoreError> {
    let nodes = &program.spec().nodes;
    let fail = |e: kernel::Error| CoreError::CadBuild(format!("node {i}: {e}"));
    let get = |k: usize| done[k].as_ref().expect("inputs are built first");
    let name = |op: &str| format!("n{i}.{op}");
    let part = |solid: kernel::Result<kernel::Solid>, at: &Vec3| {
        let at = at.clone();
        solid.map(|solid| Part { solid, at }).map_err(fail)
    };
    let made = |solid: kernel::Result<kernel::Solid>| part(solid, &none());
    let cut = |a: usize, b: usize, op: Op| get(a).combined(get(b), op).map_err(fail);
    let zero = || Var::from(0.0);
    // Copies of a solid joined to it, each with names of its own.
    let repeat = |target: usize, count: u32, place: &dyn Fn(f64) -> Placement| {
        let base = get(target);
        let mut out = base.clone();
        for c in 1..count {
            let copy = base.placed(&place(c as f64));
            let copy = Part {
                solid: copy.solid.renamed(&format!("@{i}.{c}")),
                ..copy
            };
            out = out.combined(&copy, Op::Union).map_err(fail)?;
        }
        if count == 0 {
            return Err(CoreError::CadBuild(format!(
                "node {i}: a pattern requires count >= 1"
            )));
        }
        Ok(out)
    };
    match &nodes[i] {
        NodeOp::Step { .. } => {
            let (solid, at) = program.read(i)?.clone();
            let at = at.map(Var::from);
            Ok(Part { solid, at })
        }
        NodeOp::Place {
            target,
            turn,
            scale,
            shift,
        } => {
            let [a, b, c] = turn;
            let mix = |i: usize, j: usize| b[i] * c[j] - b[j] * c[i];
            let volume = a[0] * mix(1, 2) + a[1] * mix(2, 0) + a[2] * mix(0, 1);
            Ok(get(*target).placed(&Placement {
                turn: turn.map(|r| r.map(Var::from)),
                mirror: volume < 0.0,
                scale: (*scale).into(),
                shift: shift.map(Var::from),
            }))
        }
        NodeOp::Cube { sx, sy, sz } => made(kernel::block(&name("cube"), at.all([sx, sy, sz])?)),
        NodeOp::Cylinder { radius, height, .. } => {
            let [r, h] = at.all([radius, height])?;
            made(kernel::cylinder(&name("cylinder"), r, h))
        }
        NodeOp::Sphere { radius, .. } => made(kernel::sphere(&name("sphere"), at.get(radius)?)),
        NodeOp::Cone {
            radius_bottom,
            radius_top,
            height,
            ..
        } => {
            let [a, b, h] = at.all([radius_bottom, radius_top, height])?;
            made(kernel::cone(&name("cone"), a, b, h))
        }
        NodeOp::BicubicBlock {
            sx,
            sy,
            sz,
            offsets,
        } => {
            let [x, y, z] = at.all([sx, sy, sz])?;
            let mut heights = vec![z.clone(); 16];
            for (k, e) in offsets.iter().enumerate() {
                heights[[5, 6, 9, 10][k]] = z.clone() + at.get(e)?;
            }
            made(kernel::terrain(
                &name("bicubic"),
                [x, y],
                [3, 3],
                [4, 4],
                &heights,
            ))
        }
        NodeOp::Wedge { sx, sy, sz } => {
            let [x, y, z] = at.all([sx, sy, sz])?;
            let frame = Frame {
                origin: none(),
                x: [1.0, 0.0, 0.0].map(Var::from),
                y: [0.0, 0.0, 1.0].map(Var::from),
            };
            let ring = kernel::polygon(&[[zero(), zero()], [x, zero()], [zero(), z]]);
            made(kernel::extrude(
                &name("wedge"),
                &frame,
                &[ring],
                &[zero(), y, zero()],
            ))
        }
        NodeOp::Prism {
            sides,
            radius,
            height,
        } => {
            let [r, h] = at.all([radius, height])?;
            let corner = |k: u32| {
                let (s, c) = (2.0 * PI * k as f64 / *sides as f64).sin_cos();
                [r.clone() * Var::from(c), r.clone() * Var::from(s)]
            };
            let ring = kernel::polygon(&(0..*sides).map(corner).collect::<Vec<_>>());
            let along = [zero(), zero(), h];
            made(kernel::extrude(
                &name("prism"),
                &Frame::ground(),
                &[ring],
                &along,
            ))
        }
        NodeOp::Extrude {
            profile,
            direction,
            holes,
        } => {
            let (mut frame, rings) = at.profile(profile, holes)?;
            let along = at.vec3(direction)?;
            let home = std::mem::replace(&mut frame.origin, none());
            part(
                kernel::extrude(&name("extrude"), &frame, &rings, &along),
                &home,
            )
        }
        NodeOp::Union { a, b } => cut(*a, *b, Op::Union),
        NodeOp::Difference { a, b } => cut(*a, *b, Op::Difference),
        NodeOp::Intersection { a, b } => cut(*a, *b, Op::Intersection),
        NodeOp::Translate { target, x, y, z } => Ok(get(*target).shifted(&at.all([x, y, z])?)),
        NodeOp::Rotate {
            target,
            x_deg,
            y_deg,
            z_deg,
        } => {
            let [x, y, z] = at.all([x_deg, y_deg, z_deg])?;
            let turn = |k: usize, a: Var| {
                let axis = std::array::from_fn(|m| Var::from((m == k) as u8 as f64));
                Placement::rotation(&axis, &radians(a), none())
            };
            let all = turn(2, z).then(&turn(1, y)).then(&turn(0, x));
            Ok(get(*target).placed(&all))
        }
        NodeOp::RotateAxis {
            target,
            axis,
            angle_deg,
            origin,
        } => {
            let axis = unit(&at.vec3(axis)?, "a rotation axis")?;
            let (angle, origin) = (radians(at.get(angle_deg)?), at.vec3(origin)?);
            Ok(get(*target).placed(&swing(&origin, &axis, &angle)))
        }
        NodeOp::Mirror {
            target,
            plane_origin,
            plane_normal,
        } => {
            let normal = unit(&at.vec3(plane_normal)?, "a mirror normal")?;
            Ok(get(*target).placed(&Placement::mirror(&at.vec3(plane_origin)?, &normal)))
        }
        NodeOp::Scale { target, x, y, z } => {
            let [x, y, z] = at.all([x, y, z])?;
            if x.v <= 0.0 || y.v <= 0.0 || z.v <= 0.0 {
                return Err(CoreError::CadBuild(format!(
                    "node {i}: scale factors must be positive"
                )));
            }
            if x != y || y != z {
                let axes = [(x, none()), (y, none()), (z, none())];
                let mut k = 0;
                let axes = axes.map(|(factor, mut axis)| {
                    axis[k] = factor;
                    k += 1;
                    axis
                });
                let base = get(*target);
                let home = std::array::from_fn(|k| base.at[k].clone() * axes[k][k].clone());
                let map = kernel::Affine {
                    axes,
                    shift: none(),
                };
                return part(base.solid.mapped(&map), &home);
            }
            Ok(get(*target).placed(&Placement {
                scale: x,
                ..shift(none())
            }))
        }
        NodeOp::LinearPattern {
            target,
            direction,
            count,
            spacing,
        } => {
            let step = at.get(spacing)?;
            let along = at.vec3(direction)?;
            let way = if *count > 1 {
                unit(&along, "a pattern direction")?
            } else {
                none()
            };
            repeat(*target, *count, &|c| {
                shift(way.clone().map(|w| w * step.clone() * Var::from(c)))
            })
        }
        NodeOp::CircularPattern {
            target,
            axis_origin,
            axis_dir,
            count,
            angle_deg,
        } => {
            let origin = at.vec3(axis_origin)?;
            let axis = at.vec3(axis_dir)?;
            let axis = if *count > 1 {
                unit(&axis, "a pattern axis")?
            } else {
                none()
            };
            let step = radians(at.get(angle_deg)?) * Var::from(1.0 / (*count).max(1) as f64);
            repeat(*target, *count, &|c| {
                swing(&origin, &axis, &(step.clone() * Var::from(c)))
            })
        }
        NodeOp::Torus {
            major_radius,
            minor_radius,
            ..
        } => {
            let [a, b] = at.all([major_radius, minor_radius])?;
            made(kernel::torus(&name("torus"), a, b))
        }
        NodeOp::Sweep {
            profile,
            holes,
            path,
            twist_deg,
            sizes,
        } => {
            let (mut frame, rings) = at.profile(profile, holes)?;
            frame.origin = none();
            let (path, home) = at.path(path)?;
            let change = kernel::Along {
                twist: radians(at.get(twist_deg)?),
                sizes: sizes
                    .iter()
                    .map(|[share, size]| at.all([share, size]))
                    .collect::<Result<_, _>>()?,
            };
            let made = kernel::sweep(&name("sweep"), &frame, &rings, &path, &change);
            part(made, &home)
        }
        NodeOp::SweepCircle {
            profile_radius,
            path_center,
            path_radius,
            path_normal,
            ..
        } => {
            let [r, big] = at.all([profile_radius, path_radius])?;
            let normal = unit(&at.vec3(path_normal)?, "a path normal")?;
            let ring = made(kernel::torus(&name("sweep"), big, r))?;
            Ok(ring.placed(&facing(normal, at.vec3(path_center)?)))
        }
        NodeOp::Revolve {
            profile,
            axis_origin,
            axis_dir,
            angle_deg,
        } => {
            let (mut frame, rings) = at.profile(profile, &[])?;
            let (origin, axis) = (at.vec3(axis_origin)?, at.vec3(axis_dir)?);
            let angle = radians(at.get(angle_deg)?);
            let home = std::mem::replace(&mut frame.origin, none());
            let origin = sum(&origin, &home, -1.0);
            part(
                kernel::revolve(&name("revolve"), &frame, &rings[0], &origin, &axis, &angle),
                &home,
            )
        }
        NodeOp::Loft {
            profiles,
            closed,
            smooth,
        } => {
            let join = if *smooth {
                kernel::smooth_loft
            } else {
                kernel::loft
            };
            let mut sections: Vec<_> = profiles
                .iter()
                .map(|p| {
                    let (frame, mut rings) = at.profile(p, &[])?;
                    Ok((frame, rings.swap_remove(0)))
                })
                .collect::<Result<_, CoreError>>()?;
            let home = sections.first().map_or(none(), |(f, _)| f.origin.clone());
            for (frame, _) in &mut sections {
                frame.origin = sum(&frame.origin, &home, -1.0);
            }
            part(join(&name("loft"), &sections, *closed), &home)
        }
        NodeOp::SweepHelix {
            profile_radius,
            helix_radius,
            height,
            turns,
            ..
        } => {
            let [r, big, h, n] = at.all([profile_radius, helix_radius, height, turns])?;
            made(kernel::helix(&name("helix"), r, big, h, n))
        }
        NodeOp::Fillet { target, radius } => {
            let Part { solid, at: home } = get(*target);
            let edges = solid.sharp_edges().map_err(fail)?;
            let shape = Shape::Round(at.get(radius)?);
            part(solid.blended(&name("fillet"), &edges, &shape), home)
        }
        NodeOp::Chamfer { target, distance } => {
            let Part { solid, at: home } = get(*target);
            let edges = solid.sharp_edges().map_err(fail)?;
            let shape = Shape::Flat(at.get(distance)?);
            part(solid.blended(&name("chamfer"), &edges, &shape), home)
        }
        NodeOp::EdgeBlend { target, query, .. } => {
            let shape = at.section(i, &nodes[i], get(*target), names)?;
            let edges = pick_edges(i, get(*target), query, at, names)?;
            // Blends do not move the part.
            let Part { solid, at: home } = get(*target);
            let error = match solid.blended(&name("blend"), &edges, &shape) {
                Err(error) => error,
                done => return part(done, home),
            };
            // Blends of one size that share corners belong together: the ones
            // made first leave no edge for the next. Make them all at once.
            let (mut base, mut queries) = (*target, vec![query]);
            while let NodeOp::EdgeBlend { target, query, .. } = &nodes[base] {
                if at.section(base, &nodes[base], get(*target), names)? != shape {
                    break;
                }
                queries.push(query);
                base = *target;
            }
            if queries.len() == 1 {
                return Err(fail(error));
            }
            let mut edges = Vec::new();
            for q in queries {
                edges.extend(pick_edges(i, get(base), q, at, names)?);
            }
            part(
                get(base).solid.blended(&name("blend"), &edges, &shape),
                home,
            )
        }
        NodeOp::Shell { target, thickness } => {
            let t = at.get(thickness)?;
            let Part { solid, at: home } = get(*target);
            part(solid.shelled(&name("shell"), &t, &[]), home)
        }
        NodeOp::ShellOpen {
            target,
            thickness,
            open_faces,
        } => {
            let t = at.get(thickness)?;
            let base = get(*target);
            let open = open_faces
                .iter()
                .map(|f| match &f.pick {
                    Some(pick) => pick::faces(i, base, pick, at.theta, names),
                    None => pick_face(i, "shell_open", base, f, at, names).map(|f| vec![f]),
                })
                .collect::<Result<Vec<_>, _>>()?
                .concat();
            part(base.solid.shelled(&name("shell"), &t, &open), &base.at)
        }
        NodeOp::OffsetFaces {
            target,
            distance,
            faces,
        } => {
            let by = at.get(distance)?;
            let base = get(*target);
            let faces = match faces {
                Some(pick) => pick::faces(i, base, pick, at.theta, names)?,
                None => (0..base.solid.faces.len()).collect(),
            };
            let moved = base.solid.offset_faces(&name("offset"), &faces, &by);
            part(moved, &base.at)
        }
        NodeOp::MoveFaces {
            target,
            faces,
            by,
            axis,
            angle_deg,
            origin,
        } => {
            let axis = unit(&at.vec3(axis)?, "a rotation axis")?;
            let (angle, by) = (radians(at.get(angle_deg)?), at.vec3(by)?);
            let base = get(*target);
            let origin = sum(&at.vec3(origin)?, &base.at, -1.0);
            let faces = pick::faces(i, base, faces, at.theta, names)?;
            let to = swing(&origin, &axis, &angle).then(&shift(by));
            part(
                base.solid.placed_faces(&name("move"), &faces, &to),
                &base.at,
            )
        }
        NodeOp::Draft {
            target,
            faces,
            angle_deg,
            pull,
            neutral,
        } => {
            let base = get(*target);
            let draft = kernel::Draft {
                pull: at.vec3(pull)?,
                neutral: sum(&at.vec3(neutral)?, &base.at, -1.0),
                angle: radians(at.get(angle_deg)?),
            };
            let faces = pick::faces(i, base, faces, at.theta, names)?;
            part(base.solid.drafted(&name("draft"), &faces, &draft), &base.at)
        }
    }
}

/// Give the faces of a new solid the names that programs may refer to them by,
/// such as `n0:top`, looked up by the core's own name for the surface.
fn name_faces(i: usize, solid: &kernel::Solid, names: &mut BTreeMap<String, String>) {
    let mut found: BTreeMap<&str, Vec<([i64; 3], &String)>> = BTreeMap::new();
    for f in &solid.faces {
        let surface = &solid.surfaces[f.surface];
        // Pieces of older solids have their names already.
        if !surface.name.starts_with(&format!("n{i}.")) || surface.name.contains("/n") {
            continue;
        }
        let (shape, mut tag) = (&surface.shape, "face");
        match shape.kind {
            Kind::Plane => {
                tag = "plane";
                let sides = [["left", "right"], ["front", "back"], ["bottom", "top"]];
                for (k, side) in sides.iter().enumerate() {
                    let up = shape.z[k] * f.sense;
                    if up.abs() > 1.0 - 1e-9 {
                        tag = side[(up > 0.0) as usize];
                    }
                }
            }
            Kind::Cylinder => tag = "side",
            Kind::Cone => tag = "cone",
            Kind::Sphere => tag = "sphere",
            Kind::Torus => tag = "torus",
            Kind::Helix | Kind::Spline => {}
        }
        let corners: Vec<[f64; 3]> = f
            .loops
            .iter()
            .flatten()
            .map(|c| solid.edges[c.edge].curve.nodes[0].p)
            .collect();
        let mean =
            |k: usize| corners.iter().map(|p| p[k]).sum::<f64>() / corners.len().max(1) as f64;
        let place = [0, 1, 2].map(|k| (mean(k) * 1e6).round() as i64);
        found.entry(tag).or_default().push((place, &surface.name));
    }
    for (tag, mut group) in found {
        group.sort();
        group.dedup_by(|a, b| a.1 == b.1);
        for (k, (_, own)) in group.iter().enumerate() {
            let which = if group.len() > 1 {
                format!(".{k}")
            } else {
                String::new()
            };
            names.insert(format!("n{i}:{tag}{which}"), own.to_string());
        }
    }
}

/// The one face with a name.
fn face_named(
    solid: &kernel::Solid,
    names: &BTreeMap<String, String>,
    name: &str,
) -> Result<usize, String> {
    let own = names
        .get(name)
        .ok_or(format!("there is no face `{name}`"))?;
    let mut hits =
        (0..solid.faces.len()).filter(|f| solid.surfaces[solid.faces[*f].surface].name == *own);
    match (hits.next(), hits.next()) {
        (Some(f), None) => Ok(f),
        _ => Err(format!("face `{name}` is lost or ambiguous")),
    }
}

fn pick_edges(
    i: usize,
    part: &Part,
    query: &EdgeQuerySpec,
    at: &Values,
    names: &BTreeMap<String, String>,
) -> Result<Vec<usize>, CoreError> {
    let fail = |e: String| CoreError::CadBuild(format!("node {i} edge_blend: {e}"));
    let kernel_fail = |e: kernel::Error| fail(e.to_string());
    let solid = &part.solid;
    let edges = match query {
        EdgeQuerySpec::All => solid.sharp_edges(),
        EdgeQuerySpec::Near { point } => {
            let point = part.local(at.plain(point)?);
            solid.edge_near(&point).map(|e| vec![e])
        }
        EdgeQuerySpec::Direction { axis, tol_deg } => {
            let axis = at.plain(axis)?;
            if axis.iter().all(|x| x.abs() < 1e-12) {
                return Err(fail("the direction is zero".into()));
            }
            let angle = tol_deg.eval(at.theta)?.clamp(0.0, 90.0).to_radians();
            solid.edges_along(&axis, angle)
        }
        EdgeQuerySpec::Picked { pick } => {
            return pick::sharp_edges(i, part, pick, at.theta, names);
        }
        EdgeQuerySpec::Named { face_a, face_b } => {
            let face = |n: &String| face_named(solid, names, n).map_err(fail);
            let sides = [face(face_a)?, face(face_b)?].map(|f| solid.faces[f].surface);
            let between = |e: &usize| {
                let [a, b] = solid.edges[*e].between;
                [a, b] == sides || [b, a] == sides
            };
            Ok((0..solid.edges.len()).filter(between).collect())
        }
    }
    .map_err(kernel_fail)?;
    if edges.is_empty() {
        return Err(fail("no edge matches".into()));
    }
    Ok(edges)
}

fn pick_face(
    i: usize,
    op: &str,
    part: &Part,
    face: &FaceRefSpec,
    at: &Values,
    names: &BTreeMap<String, String>,
) -> Result<usize, CoreError> {
    let fail = |e: String| CoreError::CadBuild(format!("node {i} {op}: {e}"));
    let solid = &part.solid;
    let mut lost = None;
    if let Some(name) = &face.name {
        match face_named(solid, names, name) {
            Ok(f) => return Ok(f),
            Err(e) => lost = Some(e),
        }
    }
    let facing = match &face.normal {
        None => None,
        Some(n) => {
            let n = at.plain(n)?;
            let most = n.iter().fold(0.0, |a: f64, x| a.max(x.abs()));
            if !(most > 0.0 && most.is_finite()) {
                return Err(fail("a face normal must be finite and nonzero".into()));
            }
            let n = n.map(|x| x / most);
            let len = n.iter().map(|x| x * x).sum::<f64>().sqrt();
            Some(n.map(|x| x / len))
        }
    };
    if let Some(p) = &face.point {
        let p = part.local(at.plain(p)?);
        return solid
            .face_near(&p, facing.as_ref())
            .map_err(|e| fail(e.to_string()));
    }
    if let Some(e) = lost {
        return Err(fail(e));
    }
    let facing = facing.ok_or_else(|| fail("a face needs a name, a point or a normal".into()))?;
    let turned = |f: &usize| {
        let f = &solid.faces[*f];
        let s = &solid.surfaces[f.surface].shape;
        let off = (0..3)
            .map(|k| (s.z[k] * f.sense - facing[k]).powi(2))
            .sum::<f64>();
        s.kind == Kind::Plane && off.sqrt() <= 1e-8
    };
    let mut hits = (0..solid.faces.len()).filter(turned);
    match (hits.next(), hits.next()) {
        (Some(f), None) => Ok(f),
        (None, _) => Err(fail("no flat face has that outward normal".into())),
        _ => Err(fail(
            "several flat faces have that normal; add a point or a name".into(),
        )),
    }
}
