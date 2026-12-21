//! One weighted reverse pass for a normal XY extrusion, a single tangent
//! slot in axis-aligned stock, or a certified drilled and vertically rounded
//! plate. The whole result can be posed. Binding is private to an immutable
//! capture, including any slot record.
mod drilled;
mod profile;

use self::profile::{Profile, Wall};
use super::{
    linear::{Linearization, Value},
    rotation::{euler, Columns},
    traversal::Traversal,
    NodeOp, Program,
};
use crate::seed::plate::trimmed::{
    inertia::{Boundary, Load},
    Trim,
};
use solidgrad::solidgrad_booleans::history::{SlotHistory, Space};
use solidgrad::Solid;
use solidgrad_brep::BRepSolid;
use solidgrad_geom::{CylinderSurface, Plane};
use solidgrad_math::Vec3;

type Triple = [Value; 3];

#[derive(Clone, Copy)]
enum Op {
    Extrude,
    Box(Triple),
    Cut,
    Shift(Triple),
    StockShift(Triple),
    Turn(Triple, Columns, Columns),
}

// Native surface slots on the two sides of the Boolean. Tool lines
// run backwards around the hole. Arc centers have no traversal sign.
struct ToolWall {
    output: usize,
    source: usize,
    line_interval: Option<[f64; 2]>,
}

struct Cut {
    tool: Vec<ToolWall>,
    discarded: usize,
    size: [usize; 2],
}

impl Cut {
    fn bind(
        solids: &[Solid],
        output: &BRepSolid,
        a: usize,
        b: usize,
        history: &SlotHistory,
    ) -> Option<Self> {
        let stock = solids[a].as_brep()?;
        let cutter = solids[b].as_brep()?;
        let mut tool = Vec::new();
        let mut size = [None; 2];
        let mut seen = vec![false; output.geometry.surfaces.len()];
        for f in history.faces() {
            let dst = output.topology.faces[f.output.key()].surface_index;
            // The boundary transpose already combined loads on the two
            // strips of a split stock plane or sketch cylinder.
            if std::mem::replace(&mut seen[dst], true) {
                continue;
            }
            match f.source.space() {
                Space::Tool => {
                    let src = &cutter.topology.faces[f.source.key()];
                    let line = if src.sketch_arc_steps.is_some() {
                        None
                    } else if history.trims().is_empty() {
                        Some([1., 0.])
                    } else {
                        let trim = history.trims().iter().find(|t| t.face.output == f.output)?;
                        Some(trim.interval)
                    };
                    tool.push(ToolWall {
                        output: dst,
                        source: src.surface_index,
                        line_interval: line,
                    });
                }
                Space::Stock => {
                    let src = &stock.topology.faces[f.source.key()];
                    let p = stock.geometry.surfaces[src.surface_index]
                        .as_any()
                        .downcast_ref::<Plane>()?;
                    for (j, axis) in [Vec3::x(), Vec3::y()].into_iter().enumerate() {
                        if *p.normal_dir.as_ref() == axis && size[j].replace(dst).is_some() {
                            return None;
                        }
                    }
                }
                _ => return None,
            }
        }
        Some(Self {
            tool,
            discarded: history.discarded_walls().len(),
            size: [size[0]?, size[1]?],
        })
    }

    fn split(&self, loads: &[Load], count: usize, height: f64) -> (Vec<Load>, Vec3) {
        let mut tool = vec![Load::default(); count];
        for wall in &self.tool {
            let mut f = loads[wall.output];
            if let Some([a, b]) = wall.line_interval {
                // The endpoint loads are normal to the line. Sliding the
                // trim along it contributes no flux. Transpose interpolation
                // to the authored endpoints before computing tool torque.
                let (u, v) = (f.first, f.last);
                f.first = u * (1. - a) + v * (1. - b);
                f.last = u * a + v * b;
            }
            tool[wall.source] = f;
        }
        let [x, y] = self.size.map(|i| loads[i].first + loads[i].last);
        (tool, Vec3::new(x.x, y.y, height))
    }
}

struct TrimmedGraph {
    path: Traversal<Op>,
    profile: Profile,
    cut: Option<Cut>,
    boundary: Boundary,
}

pub(crate) struct Graph(GraphKind);

enum GraphKind {
    Trimmed(TrimmedGraph),
    Drilled(drilled::DrilledGraph),
}

fn push(seeds: &mut Vec<(Value, f64)>, slots: Triple, g: Vec3) {
    seeds.extend(slots.into_iter().zip([g.x, g.y, g.z]));
}

impl Graph {
    pub(crate) fn bind(
        program: &Program,
        theta: &[f64],
        solids: &[Solid],
        section: &BRepSolid,
        trim: Trim,
        history: Option<(usize, &BRepSolid, &SlotHistory)>,
    ) -> Option<Self> {
        TrimmedGraph::bind(program, theta, solids, section, trim, history)
            .map(|g| Self(GraphKind::Trimmed(g)))
    }

    pub(crate) fn bind_drilled(
        program: &Program,
        theta: &[f64],
        solids: &[Solid],
        section: &BRepSolid,
        obs_node: usize,
        centered: Option<&crate::diff::inertia_frame::CenteredSection>,
    ) -> Option<Self> {
        drilled::DrilledGraph::bind(program, theta, solids, section, obs_node, centered)
            .map(|g| Self(GraphKind::Drilled(g)))
    }

    pub(crate) fn reverse(&self, solids: &[Solid], weights: [f64; 6]) -> Option<Vec<f64>> {
        match &self.0 {
            GraphKind::Trimmed(g) => g.reverse(solids, weights),
            GraphKind::Drilled(g) => g.reverse(weights),
        }
    }
}

impl TrimmedGraph {
    fn bind(
        program: &Program,
        theta: &[f64],
        solids: &[Solid],
        section: &BRepSolid,
        trim: Trim,
        history: Option<(usize, &BRepSolid, &SlotHistory)>,
    ) -> Option<Self> {
        if (trim == Trim::Cut) != history.is_some() {
            return None;
        }
        let spec = program.spec();
        // The two operands may be interleaved in topological order. Walk
        // the recorded stock input, accepting only translations of a box.
        // This chain is collected from tip to base, then consumed in
        // dependency order. A plain box requires no extra allocation.
        let mut stock_shifts = Vec::new();
        if let Some((node, _, _)) = history {
            let NodeOp::Difference { mut a, .. } = spec.nodes[node] else {
                return None;
            };
            while let NodeOp::Translate { target, .. } = spec.nodes[a] {
                stock_shifts.push(a);
                a = target;
            }
            if !matches!(spec.nodes[a], NodeOp::Cube { .. }) {
                return None;
            }
        }
        let mut scalars = Linearization::shared(theta.len());
        let mut nodes = Vec::new();
        let mut profile = None;
        let mut cut = None;
        for (i, op) in spec
            .nodes
            .iter()
            .enumerate()
            .filter(|(i, _)| program.is_reachable(*i))
        {
            let mut triple = |a, b, c| {
                Some([
                    scalars.expr(a, theta)?,
                    scalars.expr(b, theta)?,
                    scalars.expr(c, theta)?,
                ])
            };
            let bound = match op {
                NodeOp::Extrude {
                    profile: s,
                    holes,
                    direction,
                } if holes.is_empty() && profile.is_none() => {
                    profile = Some(Profile::bind(
                        &mut scalars,
                        theta,
                        s,
                        direction,
                        solids[i].as_brep()?,
                    )?);
                    Op::Extrude
                }
                NodeOp::Cube { sx, sy, sz } => Op::Box(triple(sx, sy, sz)?),
                NodeOp::Difference { a, b } => {
                    let (node, cut_output, h) = history?;
                    if node != i {
                        return None;
                    }
                    if let Some(pair) = h.joined_arcs() {
                        let t = &solids[*b].as_brep()?.topology;
                        let ids = pair.map(|f| t.faces[f.key()].surface_index);
                        profile.as_ref()?.check_join(&scalars, ids)?;
                    }
                    cut = Some(Cut::bind(solids, cut_output, *a, *b, h)?);
                    Op::Cut
                }
                NodeOp::Translate { x, y, z, .. } if stock_shifts.last() == Some(&i) => {
                    stock_shifts.pop();
                    Op::StockShift(triple(x, y, z)?)
                }
                NodeOp::Translate { x, y, z, .. } => Op::Shift(triple(x, y, z)?),
                NodeOp::Rotate {
                    x_deg,
                    y_deg,
                    z_deg,
                    ..
                } => {
                    let angles = triple(x_deg, y_deg, z_deg)?;
                    // A cutter must stay normal to the stock. A later
                    // placement rotates both sides of the cut together.
                    if history.is_some_and(|(node, _, _)| i < node)
                        && angles[..2].iter().any(|v| v.slot != 0 || v.value != 0.)
                    {
                        return None;
                    }
                    let (rotation, axes) = euler(angles.map(|v| v.value));
                    Op::Turn(angles, rotation, axes)
                }
                _ => return None,
            };
            nodes.push((i, bound));
        }
        let profile = profile?;
        if let Some(ref cut) = cut {
            if profile.depth.value <= 0.
                || cut.tool.len() + cut.discarded != profile.walls.len()
                || cut
                    .tool
                    .iter()
                    .any(|wall| wall.source >= profile.walls.len())
            {
                return None;
            }
        }
        if !scalars.finite() {
            return None;
        }
        scalars.finish();
        let boundary = Boundary::bind(section, trim)?;
        Some(Self {
            path: Traversal {
                nodes,
                params: theta.len(),
                scalars,
            },
            profile,
            cut,
            boundary,
        })
    }

    fn reverse(&self, solids: &[Solid], weights: [f64; 6]) -> Option<Vec<f64>> {
        let (mut loads, height, mut torque) = self.boundary.transpose(weights);
        let mut box_load = Vec3::default();
        let mut stock_force = Vec3::default();
        let mut tool = false;
        let mut seeds = Vec::new();
        for (idx, op) in self.path.reverse_ops() {
            match op {
                Op::Turn(angles, rotation, axes) => {
                    if tool {
                        // Sum moments at the actual placed cutter points,
                        // before returning the loads to the previous frame.
                        torque = tool_torque(&solids[self.path.nodes[idx].0], &loads)?;
                    }
                    push(&mut seeds, angles, axes.transpose(torque));
                    torque = rotation.transpose(torque);
                    for f in &mut loads {
                        f.first = rotation.transpose(f.first);
                        f.last = rotation.transpose(f.last);
                    }
                }
                Op::StockShift(offset) => push(&mut seeds, offset, stock_force),
                Op::Shift(offset) => {
                    // Global translations vanish about the centroid.
                    if tool {
                        let mut force = resultant(&loads);
                        force.z = 0.;
                        push(&mut seeds, offset, force);
                    }
                }
                Op::Cut => {
                    (loads, box_load) =
                        self.cut
                            .as_ref()?
                            .split(&loads, self.profile.walls.len(), height);
                    // Centroidal inertia sees only relative displacement.
                    // Save this before any earlier tool rotation changes
                    // frames. A through cutter can slide freely along Z.
                    stock_force = -resultant(&loads);
                    stock_force.z = 0.;
                    tool = true;
                }
                Op::Box(size) => push(&mut seeds, size, box_load),
                Op::Extrude => {
                    let mut point =
                        |p: [Value; 2], v: Vec3| seeds.extend(p.into_iter().zip([v.x, v.y]));
                    for (wall, f) in self.profile.walls.iter().zip(&loads) {
                        match wall {
                            Wall::Line(a, b) => {
                                point(*a, f.first);
                                point(*b, f.last);
                            }
                            Wall::Circle {
                                start,
                                center,
                                radial,
                            } => {
                                let radial_load = *radial * f.radius;
                                point(*start, radial_load);
                                point(*center, f.first - radial_load);
                            }
                        }
                    }
                    if tool {
                        point(self.profile.origin, resultant(&loads));
                    } else {
                        let d = self.profile.depth;
                        seeds.push((d, height * d.value.signum()));
                    }
                }
            }
        }
        if seeds.iter().any(|(_, v)| !v.is_finite()) {
            return None;
        }
        let grad = self.path.scalars.reverse(&seeds);
        grad.iter().all(|g| g.is_finite()).then_some(grad)
    }
}

fn resultant(loads: &[Load]) -> Vec3 {
    loads
        .iter()
        .fold(Vec3::default(), |s, f| s + f.first + f.last)
}

fn tool_torque(s: &Solid, loads: &[Load]) -> Option<Vec3> {
    let b = s.as_brep()?;
    let t = &b.topology;
    let mut torque = Vec3::default();
    for face in t.faces.values().take(loads.len()) {
        let i = face.surface_index;
        let f = loads.get(i)?;
        if let Some(c) = b.geometry.surfaces[i]
            .as_any()
            .downcast_ref::<CylinderSurface>()
        {
            torque += c.center.coords().cross(f.first);
        } else {
            let mut points = t
                .loop_half_edges(face.outer_loop)
                .map(|h| t.vertices[t.half_edges[h].origin].point.coords());
            torque += points.next()?.cross(f.first) + points.next()?.cross(f.last);
        }
    }
    Some(torque)
}
