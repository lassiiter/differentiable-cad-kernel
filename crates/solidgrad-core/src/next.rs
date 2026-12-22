//! Programs evaluated by the new geometry core, `solidgrad-kernel`.
//!
//! Construction carries derivatives through every operation, so there is no
//! rule per operation here and no probing. Operations that the new core does
//! not have yet are refused by name.

use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::PI;
use std::sync::{Arc, OnceLock};
use std::time::Instant;

use solidgrad_kernel::{
    self as kernel, Frame, Kind, Measure, Mesh, Op, Placement, Point2, Quantity, Real, Shape, Side,
    Var,
};
use solidgrad_math::Point3;

use crate::diff::{BackwardTiming, SurfaceCensus};
use crate::error::{CoreError, TopoSig};
use crate::expr::Expr;
use crate::program::{
    EdgeQuerySpec, FaceRefSpec, HoleLoopSpec, NodeOp, ProfileSpec, Program, SegmentSpec,
};
use crate::seed::SeedingStats;

type Vec3 = [Var; 3];

/// Evaluates expressions together with their derivatives.
struct Values<'a> {
    theta: &'a [f64],
    /// Parameters at a corner of some expression, where it has no derivative.
    kinks: BTreeSet<usize>,
}

impl Values<'_> {
    fn get(&mut self, e: &Expr) -> Result<Var, CoreError> {
        let mut used = BTreeSet::new();
        e.collect_params(&mut used);
        let v = e.eval(self.theta)?;
        if used.is_empty() {
            return Ok(v.into());
        }
        let mut d = vec![0.0; self.theta.len()];
        for k in used {
            match e.eval_dual(self.theta, k)? {
                Some(x) if x.dual.is_finite() => d[k] = x.dual,
                _ => {
                    self.kinks.insert(k);
                }
            }
        }
        Ok(Var { v, d })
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

    /// The cross-section of an edge blend.
    fn section(&mut self, node: &NodeOp) -> Result<Shape, CoreError> {
        let NodeOp::EdgeBlend { size, shape, .. } = node else {
            unreachable!("only edge blends have a section")
        };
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
            let points: Vec<Point2> = points
                .iter()
                .map(|p| self.all([&p[0], &p[1]]))
                .collect::<Result<_, _>>()?;
            return Ok(kernel::polygon(&points));
        }
        let mut sides = Vec::new();
        let mut ends: Vec<Point2> = Vec::new();
        for s in segments {
            let (start, end, arc) = match s {
                SegmentSpec::Line { start, end } => (start, end, None),
                SegmentSpec::Arc {
                    start,
                    end,
                    center,
                    ccw,
                } => (start, end, Some((center, *ccw))),
            };
            let start = self.all([&start[0], &start[1]])?;
            let end = self.all([&end[0], &end[1]])?;
            let arc = match arc {
                None => None,
                Some((c, ccw)) => {
                    let c = self.all([&c[0], &c[1]])?;
                    let reach = |p: &Point2| {
                        let [x, y] = [0, 1].map(|i| p[i].clone() - c[i].clone());
                        (x.clone() * x + y.clone() * y).sqrt()
                    };
                    self.tie(
                        &reach(&start),
                        &reach(&end),
                        "an arc's ends are not on one circle",
                    )?;
                    Some((c, ccw))
                }
            };
            sides.push(Side { start, arc });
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

fn unit(v: &Vec3, what: &str) -> Result<Vec3, CoreError> {
    let [x, y, z] = v.clone().map(|a| a.clone() * a);
    let len = (x + y + z).sqrt();
    if len.v.is_nan() || len.v < 1e-12 {
        return Err(CoreError::CadBuild(format!("{what} is zero")));
    }
    Ok(v.clone().map(|a| a / len.clone()))
}

fn radians(v: Var) -> Var {
    v * Var::from(PI / 180.0)
}
fn none() -> Vec3 {
    [0.0; 3].map(Var::from)
}
fn shift(by: Vec3) -> Placement {
    Placement::rotation(&[0.0, 0.0, 1.0].map(Var::from), &0.0.into(), by)
}

/// Turn the z axis to a unit normal, then shift.
fn facing(z: Vec3, by: Vec3) -> Placement {
    // The helper axis is fixed, so the frame changes smoothly with `z`.
    let k = (0..3)
        .min_by(|&a, &b| z[a].v.abs().total_cmp(&z[b].v.abs()))
        .unwrap();
    let cross = |a: &Vec3, b: &Vec3| -> Vec3 {
        std::array::from_fn(|i| {
            let (j, k) = ((i + 1) % 3, (i + 2) % 3);
            a[j].clone() * b[k].clone() - a[k].clone() * b[j].clone()
        })
    };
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

fn sum(a: &Vec3, b: &Vec3, sign: f64) -> Vec3 {
    std::array::from_fn(|k| a[k].clone() + b[k].clone() * Var::from(sign))
}

/// A solid kept near the origin, and where that origin is. Numbers far from
/// zero are coarse, so a part far away would lose precision otherwise.
#[derive(Clone)]
struct Part {
    solid: kernel::Solid,
    at: Vec3,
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

    /// A point given in world coordinates.
    fn local(&self, p: [f64; 3]) -> [f64; 3] {
        std::array::from_fn(|k| p[k] - self.at[k].v)
    }
}

/// A part with the parameters whose rates do not exist.
struct Built {
    part: Part,
    kinks: BTreeSet<usize>,
}

fn build(program: &Program, theta: &[f64]) -> Result<Built, CoreError> {
    let spec = program.spec();
    if theta.len() != spec.num_params {
        return Err(CoreError::ParamCountMismatch {
            expected: spec.num_params,
            got: theta.len(),
        });
    }
    let mut values = Values {
        theta,
        kinks: BTreeSet::new(),
    };
    let mut done: Vec<Option<Part>> = Vec::new();
    let mut names = BTreeMap::new();
    for i in 0..spec.nodes.len() {
        let part = if program.is_reachable(i) {
            let part = operate(i, &spec.nodes, &mut values, &done, &names)?;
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
        kinks: values.kinks,
    })
}

fn operate(
    i: usize,
    nodes: &[NodeOp],
    at: &mut Values,
    done: &[Option<Part>],
    names: &BTreeMap<String, String>,
) -> Result<Part, CoreError> {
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
        NodeOp::Difference { a, b } | NodeOp::BlindDrill { a, b, .. } => {
            cut(*a, *b, Op::Difference)
        }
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
        NodeOp::Loft { profiles, closed } => {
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
            part(kernel::loft(&name("loft"), &sections, *closed), &home)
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
            let shape = at.section(&nodes[i])?;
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
                if at.section(&nodes[base])? != shape {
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
                .map(|f| pick_face(i, base, f, at, names))
                .collect::<Result<Vec<_>, _>>()?;
            part(base.solid.shelled(&name("shell"), &t, &open), &base.at)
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
    part: &Part,
    face: &FaceRefSpec,
    at: &Values,
    names: &BTreeMap<String, String>,
) -> Result<usize, CoreError> {
    let fail = |e: String| CoreError::CadBuild(format!("node {i} shell_open: {e}"));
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

/// STEP text of the solid at `theta`, without a mesh.
pub fn export_step_bytes(program: &Program, theta: &[f64]) -> Result<Vec<u8>, CoreError> {
    step(&build(program, theta)?.part)
}

fn step(part: &Part) -> Result<Vec<u8>, CoreError> {
    let text = part
        .solid
        .placed(&shift(part.at.clone()))
        .to_step()
        .map_err(|e| CoreError::StepExport(e.to_string()))?;
    Ok(text.into_bytes())
}

fn mesh_error(e: kernel::Error) -> CoreError {
    CoreError::CadBuild(format!("mesh: {e}"))
}

/// The solid and mesh of a program at one parameter vector. It answers the
/// same questions as `diff::Capture`.
pub struct Capture {
    program: Arc<Program>,
    theta: Vec<f64>,
    segments: (u32, u32),
    built: Built,
    mesh: Mesh,
    signature: TopoSig,
    measure: OnceLock<Result<Measure, kernel::Error>>,
    build_ms: f64,
    capture_ms: f64,
}

impl Capture {
    pub fn new(
        program: Arc<Program>,
        theta: Vec<f64>,
        segments: (u32, u32),
        expected: Option<TopoSig>,
    ) -> Result<Self, CoreError> {
        let start = Instant::now();
        let built = build(&program, &theta)?;
        let build_ms = start.elapsed().as_secs_f64() * 1e3;
        let s = &built.part.solid;
        let signature = TopoSig {
            vertices: s.vertices.len(),
            edges: s.edges.len(),
            faces: s.faces.len(),
            loops: s.faces.iter().map(|f| f.loops.len()).sum(),
            connectivity_hash: s.signature(),
        };
        check(
            expected,
            signature,
            "forward capture against expected signature",
        )?;
        let start = Instant::now();
        let segments = (segments.0.max(3), segments.1.max(1));
        let mesh = s.mesh(segments.0 as usize).map_err(mesh_error)?;
        let mesh = mesh.shifted(&built.part.at);
        Ok(Self {
            capture_ms: start.elapsed().as_secs_f64() * 1e3,
            program,
            theta,
            segments,
            built,
            mesh,
            signature,
            measure: OnceLock::new(),
            build_ms,
        })
    }

    pub fn validate_reuse(
        &self,
        program: &Arc<Program>,
        theta: &[f64],
        segments: (u32, u32),
        expected: Option<TopoSig>,
    ) -> Result<(), CoreError> {
        let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
        let refuse = |why: &str| Err(CoreError::InvalidSpec(why.into()));
        if !Arc::ptr_eq(&self.program, program) {
            return refuse("capture belongs to a different program");
        }
        if bits(theta) != bits(&self.theta) {
            return refuse("capture theta differs from requested theta");
        }
        if self.segments != (segments.0.max(3), segments.1.max(1)) {
            return refuse("capture tessellation differs from requested tessellation");
        }
        check(
            expected,
            self.signature,
            "reused capture against expected signature",
        )?;
        Ok(())
    }

    pub fn same_mesh_layout(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.program, &other.program)
            && self.segments == other.segments
            && self.signature == other.signature
            && self.mesh.positions.len() == other.mesh.positions.len()
            && self.mesh.triangles == other.mesh.triangles
            && self.mesh.normal_triangles == other.mesh.normal_triangles
            && self.mesh.triangle_faces == other.mesh.triangle_faces
    }

    /// Refuse if any parameter has no mesh rates.
    pub fn check_mesh_motion(&self) -> Result<(), CoreError> {
        self.program
            .used_params()
            .iter()
            .try_for_each(|&k| self.check_param(k))
    }

    fn check_param(&self, k: usize) -> Result<(), CoreError> {
        let corner = self.built.kinks.contains(&k);
        if !corner && !self.mesh.rates.undefined.contains(&k) {
            return Ok(());
        }
        let name = self
            .program
            .param_names()
            .get(k)
            .cloned()
            .unwrap_or(k.to_string());
        let part = self
            .built
            .part
            .solid
            .kinks
            .iter()
            .find(|q| q.parameter == k);
        let why = match part {
            _ if corner => "an expression has a corner here".into(),
            Some(q) => format!("it parts {} and {}", q.between[0], q.between[1]),
            None => "a vertex would split".into(),
        };
        Err(CoreError::Diff(format!(
            "parameter {name} has no derivative at this shape, because {why}"
        )))
    }

    pub fn mesh(&self) -> &Mesh {
        &self.mesh
    }
    pub fn solid(&self) -> &kernel::Solid {
        &self.built.part.solid
    }
    pub fn signature(&self) -> TopoSig {
        self.signature
    }
    pub fn build_ms(&self) -> f64 {
        self.build_ms
    }
    pub fn capture_ms(&self) -> f64 {
        self.capture_ms
    }

    pub fn census(&self) -> SurfaceCensus {
        let mut c = SurfaceCensus::default();
        let s = &self.built.part.solid;
        for f in &s.faces {
            match s.surfaces[f.surface].shape.kind {
                Kind::Plane => c.plane += 1,
                Kind::Cylinder => c.cylinder += 1,
                Kind::Cone => c.cone += 1,
                Kind::Sphere => c.sphere += 1,
                Kind::Torus => c.torus += 1,
                // Written to STEP as a spline surface.
                Kind::Helix => c.bspline += 1,
                Kind::Spline => c.bspline += 1,
            }
        }
        c
    }

    fn points(&self) -> Vec<Point3> {
        let point = |p: &[f64; 3]| Point3::new(p[0], p[1], p[2]);
        self.mesh.positions.iter().map(point).collect()
    }

    pub fn distance_query(&self) -> Option<solidgrad_tessellate::FrozenQuery> {
        solidgrad_tessellate::FrozenQuery::new(&solidgrad_tessellate::frozen::FrozenMesh {
            positions: self.points(),
            triangles: self.mesh.triangles.clone(),
        })
    }

    /// Volume of the mesh.
    pub fn volume(&self) -> f64 {
        solidgrad_diff::mesh_volume(&self.points(), &self.mesh.triangles)
    }

    /// Mass properties of the mesh.
    pub fn mass_properties(&self, density: f64) -> (f64, f64, [f64; 3], [[f64; 3]; 3]) {
        let m = solidgrad_diff::mass_properties(&self.points(), &self.mesh.triangles, density);
        let c = m.centroid;
        (m.volume, m.mass, [c.x, c.y, c.z], m.inertia_centroid)
    }

    fn replay(&self, theta: &[f64]) -> Result<Mesh, CoreError> {
        let Part { solid, at } = build(&self.program, theta)?.part;
        let mesh = solid.mesh_like(&self.mesh);
        mesh.map(|m| m.shifted(&at))
            .map_err(|e| CoreError::Diff(format!("replaying a mesh: {e}")))
    }

    /// This mesh's positions with other parameters.
    pub fn evaluate_frozen_at(&self, theta: &[f64]) -> Result<Vec<[f64; 3]>, CoreError> {
        Ok(self.replay(theta)?.positions)
    }

    pub fn evaluate_frozen_normals_at(&self, theta: &[f64]) -> Result<Vec<[f64; 3]>, CoreError> {
        Ok(self.replay(theta)?.normals)
    }

    pub fn forward_velocities(&self, k: usize) -> Result<Vec<[f64; 3]>, CoreError> {
        if k >= self.theta.len() {
            return Err(CoreError::ParamIndexOutOfBounds {
                index: k,
                len: self.theta.len(),
            });
        }
        self.check_param(k)?;
        Ok(self.mesh.rates.forward(k).0)
    }

    /// Gradient in `theta` from gradients in the positions and normals.
    pub fn backward_with_normals(
        &self,
        positions: &[[f64; 3]],
        normals: Option<&[[f64; 3]]>,
    ) -> Result<(Vec<f64>, BackwardTiming), CoreError> {
        let start = Instant::now();
        let sizes = [
            (positions.len(), self.mesh.positions.len()),
            normals.map_or((0, 0), |n| (n.len(), self.mesh.normals.len())),
        ];
        for (got, expected) in sizes {
            if got != expected {
                return Err(CoreError::GradientLengthMismatch { expected, got });
            }
        }
        self.check_mesh_motion()?;
        let mut out = self.mesh.rates.backward(positions, normals.unwrap_or(&[]));
        out.resize(self.theta.len(), 0.0);
        if out.iter().any(|g| !g.is_finite()) {
            return Err(CoreError::NonFiniteValue("mesh gradient".into()));
        }
        let ms = start.elapsed().as_secs_f64() * 1e3;
        let timing = BackwardTiming {
            pullback_ms: ms,
            total_ms: ms,
            ..Default::default()
        };
        Ok((out, timing))
    }

    fn measure(&self) -> Result<&Measure, CoreError> {
        let m = self.measure.get_or_init(|| {
            let part = &self.built.part;
            Ok(part.solid.measure()?.shifted(&part.at))
        });
        m.as_ref()
            .map_err(|e| CoreError::CadBuild(format!("measure: {e}")))
    }

    /// One row per parameter of the rates of these quantities.
    fn rows<const N: usize>(&self, q: [&Quantity; N]) -> Result<Vec<[f64; N]>, CoreError> {
        let used = self.program.used_params();
        (0..self.theta.len())
            .map(|k| {
                let mut row = [0.0; N];
                if !used.contains(&k) {
                    return Ok(row);
                }
                if self.built.kinks.contains(&k) {
                    self.check_param(k)?;
                }
                for (r, q) in row.iter_mut().zip(q) {
                    match q.gradient.get(k) {
                        Some(Some(g)) => *r = *g,
                        Some(None) => self.check_param(k)?,
                        None => {}
                    }
                }
                Ok(row)
            })
            .collect()
    }

    /// Exact volume and first moments.
    pub fn plate_moments(&self) -> Result<[f64; 4], CoreError> {
        let m = self.measure()?;
        let v = m.volume.value;
        let [x, y, z] = [0, 1, 2].map(|i| v * m.centroid[i].value);
        Ok([v, x, y, z])
    }

    pub fn plate_moments_jacobian(&self) -> Result<Vec<[f64; 4]>, CoreError> {
        let m = self.measure()?;
        let [x, y, z] = &m.centroid;
        let mut rows = self.rows([&m.volume, x, y, z])?;
        for r in &mut rows {
            for i in 0..3 {
                r[1 + i] = m.volume.value * r[1 + i] + r[0] * m.centroid[i].value;
            }
        }
        Ok(rows)
    }

    /// Exact inertia about the centroid: xx, yy, zz, xy, xz, yz.
    pub fn plate_inertia(&self) -> Result<[f64; 6], CoreError> {
        Ok(inertia(self.measure()?.spread.each_ref().map(|q| q.value)))
    }

    pub fn plate_inertia_jacobian(&self) -> Result<Vec<[f64; 6]>, CoreError> {
        let rows = self.rows(self.measure()?.spread.each_ref())?;
        Ok(rows.into_iter().map(inertia).collect())
    }

    pub fn plate_inertia_pullback(&self, weights: [f64; 6]) -> Result<Vec<f64>, CoreError> {
        if !weights.iter().all(|x| x.is_finite()) {
            return Err(CoreError::NonFiniteValue("inertia load".into()));
        }
        let sum = |r: [f64; 6]| r.iter().zip(&weights).map(|(a, b)| a * b).sum();
        Ok(self
            .plate_inertia_jacobian()?
            .into_iter()
            .map(sum)
            .collect())
    }

    /// Every rate is analytic, so nothing is ever probed.
    pub fn analytical_seeding_stats(&self) -> Result<SeedingStats, CoreError> {
        Ok(SeedingStats {
            analytical_steps: self.program.used_params().len(),
            ..Default::default()
        })
    }

    pub fn export_step_bytes(&self) -> Result<Vec<u8>, CoreError> {
        step(&self.built.part)
    }
}

/// Inertia from second moments given as xx, yy, zz, xy, xz, yz.
fn inertia(s: [f64; 6]) -> [f64; 6] {
    [s[1] + s[2], s[0] + s[2], s[0] + s[1], -s[3], -s[4], -s[5]]
}

fn check(expected: Option<TopoSig>, actual: TopoSig, context: &str) -> Result<(), CoreError> {
    match expected {
        Some(expected) if expected != actual => Err(CoreError::TopologyChanged {
            expected,
            actual,
            context: context.into(),
        }),
        _ => Ok(()),
    }
}
