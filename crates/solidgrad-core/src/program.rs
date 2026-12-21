pub(crate) mod bicubic;
pub mod fillet_motion;
pub mod history;
mod linear;
mod rotation;
pub(crate) mod inertia;
pub mod rim_motion;
mod traversal;
use history::{RecordedBuild, Records};

use std::collections::BTreeSet;
use std::panic::{catch_unwind, AssertUnwindSafe};

use serde::{Deserialize, Serialize};
use solidgrad::solidgrad_booleans::history::HistoryError;
use solidgrad::{BooleanOp, FaceRef, Solid};
use solidgrad_fillet::{
    fillet_plane_chain_edges, is_plane_plane_chain_set, resolve_edge_query, BlendKey, BlendSection,
    EdgeQuery, FilletResult,
};
use solidgrad_math::{Dir3, Point2, Point3, Transform, Vec3};
use solidgrad_brep::BRepSolid;
use solidgrad_sketch::{SketchProfile, SketchSegment};
use solidgrad_sweep::{helical_tube, LoftMode, LoftOptions};

use crate::error::CoreError;
use crate::expr::{collect_vec3, eval_vec3, Expr};

/// For a nonuniform diagonal map, a right circular cone or cylinder
/// stays circular only when its axis is principal and the transverse
/// scales agree. Return (axial, radial, other radial) component indices.
pub(crate) fn circular_axes(axis: Vec3, scale: [f64; 3]) -> Option<(usize, usize, usize)> {
    let axes = if axis.x.hypot(axis.y) <= 1e-12 {
        (2, 0, 1)
    } else if axis.y.hypot(axis.z) <= 1e-12 {
        (0, 1, 2)
    } else if axis.x.hypot(axis.z) <= 1e-12 {
        (1, 2, 0)
    } else {
        return None;
    };
    let (_, i, j) = axes;
    ((scale[i] - scale[j]).abs() <= 1e-12 * scale[i].max(scale[j])).then_some(axes)
}

/// One 2D segment in a sketch profile (`line` or circular `arc`).
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum SegmentSpec {
    Line {
        start: [Expr; 2],
        end: [Expr; 2],
    },
    Arc {
        start: [Expr; 2],
        end: [Expr; 2],
        center: [Expr; 2],
        #[serde(default = "default_true")]
        ccw: bool,
    },
}

fn default_true() -> bool {
    true
}

impl SegmentSpec {
    pub fn collect_params(&self, used: &mut BTreeSet<usize>) {
        match self {
            SegmentSpec::Line { start, end } => {
                start[0].collect_params(used);
                start[1].collect_params(used);
                end[0].collect_params(used);
                end[1].collect_params(used);
            }
            SegmentSpec::Arc {
                start,
                end,
                center,
                ..
            } => {
                start[0].collect_params(used);
                start[1].collect_params(used);
                end[0].collect_params(used);
                end[1].collect_params(used);
                center[0].collect_params(used);
                center[1].collect_params(used);
            }
        }
    }

    pub fn eval(&self, theta: &[f64]) -> Result<SketchSegment, CoreError> {
        match self {
            SegmentSpec::Line { start, end } => Ok(SketchSegment::Line {
                start: Point2::new(start[0].eval(theta)?, start[1].eval(theta)?),
                end: Point2::new(end[0].eval(theta)?, end[1].eval(theta)?),
            }),
            SegmentSpec::Arc {
                start,
                end,
                center,
                ccw,
            } => Ok(SketchSegment::Arc {
                start: Point2::new(start[0].eval(theta)?, start[1].eval(theta)?),
                end: Point2::new(end[0].eval(theta)?, end[1].eval(theta)?),
                center: Point2::new(center[0].eval(theta)?, center[1].eval(theta)?),
                ccw: *ccw,
            }),
        }
    }
}

/// A 2D interior hole loop in the parent `ProfileSpec`'s sketch plane.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct HoleLoopSpec {
    #[serde(default)]
    pub points: Vec<[Expr; 2]>,
    #[serde(default)]
    pub segments: Vec<SegmentSpec>,
}

impl HoleLoopSpec {
    pub fn collect_params(&self, used: &mut BTreeSet<usize>) {
        for pt in &self.points {
            pt[0].collect_params(used);
            pt[1].collect_params(used);
        }
        for seg in &self.segments {
            seg.collect_params(used);
        }
    }

    pub fn build(&self, theta: &[f64]) -> Result<Vec<SketchSegment>, CoreError> {
        if !self.segments.is_empty() {
            return self.segments.iter().map(|s| s.eval(theta)).collect();
        }
        if self.points.len() < 3 {
            return Err(CoreError::InvalidSpec(
                "sketch hole loop requires segments or at least 3 vertices".into(),
            ));
        }
        let mut pts = Vec::with_capacity(self.points.len());
        for pt in &self.points {
            pts.push(Point2::new(pt[0].eval(theta)?, pt[1].eval(theta)?));
        }
        let mut segments = Vec::with_capacity(pts.len());
        for i in 0..pts.len() {
            segments.push(SketchSegment::Line {
                start: pts[i],
                end: pts[(i + 1) % pts.len()],
            });
        }
        Ok(segments)
    }
}

/// A closed 2D profile (polygon `points` or explicit mixed `Line`/`Arc` `segments`)
/// placed on a 3D sketch plane.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ProfileSpec {
    pub origin: [Expr; 3],
    pub x_dir: [Expr; 3],
    pub y_dir: [Expr; 3],
    /// Ordered 2D polygon vertices (automatically closed from last to first).
    #[serde(default)]
    pub points: Vec<[Expr; 2]>,
    /// Optional explicit 2D segment loop (`Line` and `Arc`); takes precedence over `points`.
    #[serde(default)]
    pub segments: Vec<SegmentSpec>,
}

impl ProfileSpec {
    // A local derivative cannot decide which surface family to build:
    // a displacement such as t*t is stationary at zero, even though
    // nearby shapes need ruled panels. Only use the ordinary prism
    // dispatch when the in-plane components are known to be constant.
    fn variable_shear(&self, direction: &[Expr; 3]) -> bool {
        // Scalar depth in the sketch API expands to (x_dir × y_dir)*d.
        // Recognize that identity even when the sketch frame moves.
        if let Expr::Mul { b: depth, .. } = &direction[0] {
            let normal_depth = (0..3).all(|i| {
                let j = (i + 1) % 3;
                let k = (i + 2) % 3;
                let Expr::Mul { a, b } = &direction[i] else {
                    return false;
                };
                let Expr::Sub { a: pos, b: neg } = a.as_ref() else {
                    return false;
                };
                let product = |e: &Expr, u: usize, v: usize| {
                    matches!(
                        e, Expr::Mul {a,b} if **a == self.x_dir[u] && **b == self.y_dir[v]
                    )
                };
                b == depth && product(pos, j, k) && product(neg, k, j)
            });
            if normal_depth {
                return false;
            }
        }
        fn constant(e: &Expr) -> Option<f64> {
            match e {
                Expr::Mul { a, b } => match (constant(a), constant(b)) {
                    (Some(0.), _) | (_, Some(0.)) => Some(0.),
                    (Some(x), Some(y)) => Some(x * y),
                    _ => None,
                },
                Expr::Sub { a, b } if a == b => Some(0.),
                _ => e.eval(&[]).ok(),
            }
        }
        [&self.x_dir, &self.y_dir].iter().any(|axis| {
            direction.iter().zip(axis.iter()).any(|(d, a)| {
                !matches!(
                    (constant(d), constant(a)),
                    (Some(0.), _) | (_, Some(0.)) | (Some(_), Some(_))
                )
            })
        })
    }

    pub fn collect_params(&self, used: &mut BTreeSet<usize>) {
        collect_vec3(&self.origin, used);
        collect_vec3(&self.x_dir, used);
        collect_vec3(&self.y_dir, used);
        for pt in &self.points {
            pt[0].collect_params(used);
            pt[1].collect_params(used);
        }
        for seg in &self.segments {
            seg.collect_params(used);
        }
    }

    pub fn build(&self, theta: &[f64]) -> Result<SketchProfile, CoreError> {
        let origin = eval_vec3(&self.origin, theta)?;
        let x_dir = eval_vec3(&self.x_dir, theta)?;
        let y_dir = eval_vec3(&self.y_dir, theta)?;
        let segments: Vec<SketchSegment> = if !self.segments.is_empty() {
            self.segments
                .iter()
                .map(|s| s.eval(theta))
                .collect::<Result<_, _>>()?
        } else {
            if self.points.len() < 3 {
                return Err(CoreError::InvalidSpec(
                    "sketch profile requires segments or at least 3 vertices".into(),
                ));
            }
            let mut pts = Vec::with_capacity(self.points.len());
            for pt in &self.points {
                pts.push(Point2::new(pt[0].eval(theta)?, pt[1].eval(theta)?));
            }
            let mut segs = Vec::with_capacity(pts.len());
            for i in 0..pts.len() {
                segs.push(SketchSegment::Line {
                    start: pts[i],
                    end: pts[(i + 1) % pts.len()],
                });
            }
            segs
        };
        SketchProfile::new(
            Point3::new(origin[0], origin[1], origin[2]),
            Vec3::new(x_dir[0], x_dir[1], x_dir[2]),
            Vec3::new(y_dir[0], y_dir[1], y_dir[2]),
            segments,
        )
        .map_err(|e| CoreError::CadBuild(format!("sketch profile: {e}")))
    }
}

/// Edge selector query for selective `EdgeBlend` (fillets / chamfers on edge subsets).
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum EdgeQuerySpec {
    All,
    Near {
        point: [Expr; 3],
    },
    Direction {
        axis: [Expr; 3],
        #[serde(default = "default_tol_deg")]
        tol_deg: Expr,
    },
    Named {
        face_a: String,
        face_b: String,
    },
}

fn default_tol_deg() -> Expr {
    Expr::constant(5.0)
}

impl EdgeQuerySpec {
    pub fn collect_params(&self, used: &mut BTreeSet<usize>) {
        match self {
            EdgeQuerySpec::All | EdgeQuerySpec::Named { .. } => {}
            EdgeQuerySpec::Near { point } => collect_vec3(point, used),
            EdgeQuerySpec::Direction { axis, tol_deg } => {
                collect_vec3(axis, used);
                tol_deg.collect_params(used);
            }
        }
    }
}

/// Face selector hint for `ShellOpen`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct FaceRefSpec {
    #[serde(default)]
    pub name: Option<String>,
    #[serde(default)]
    pub point: Option<[Expr; 3]>,
    #[serde(default)]
    pub normal: Option<[Expr; 3]>,
}

impl FaceRefSpec {
    pub fn collect_params(&self, used: &mut BTreeSet<usize>) {
        if let Some(p) = &self.point {
            collect_vec3(p, used);
        }
        if let Some(n) = &self.normal {
            collect_vec3(n, used);
        }
    }

    pub fn eval(&self, theta: &[f64]) -> Result<FaceRef, CoreError> {
        let point = match &self.point {
            Some(p) => {
                let v = eval_vec3(p, theta)?;
                Some(Point3::new(v[0], v[1], v[2]))
            }
            None => None,
        };
        let normal = match &self.normal {
            Some(n) => {
                let v = eval_vec3(n, theta)?;
                Some(Vec3::new(v[0], v[1], v[2]))
            }
            None => None,
        };
        Ok(FaceRef {
            name: self.name.clone(),
            point,
            normal,
        })
    }
}

/// One node in a parametric CAD DAG.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(tag = "op", rename_all = "snake_case")]
pub enum NodeOp {
    /// Bicubic graph with interior height offsets in increasing u, then v.
    BicubicBlock {
        sx: Expr,
        sy: Expr,
        sz: Expr,
        offsets: [Expr; 4],
    },
    Cube {
        sx: Expr,
        sy: Expr,
        sz: Expr,
    },
    Cylinder {
        radius: Expr,
        height: Expr,
        #[serde(default = "default_segments")]
        segments: u32,
    },
    Sphere {
        radius: Expr,
        #[serde(default = "default_segments")]
        segments: u32,
    },
    Cone {
        radius_bottom: Expr,
        radius_top: Expr,
        height: Expr,
        #[serde(default = "default_segments")]
        segments: u32,
    },
    Torus {
        major_radius: Expr,
        minor_radius: Expr,
        #[serde(default = "default_segments")]
        segments: u32,
    },
    Wedge {
        sx: Expr,
        sy: Expr,
        sz: Expr,
    },
    Prism {
        sides: u32,
        radius: Expr,
        height: Expr,
    },
    Extrude {
        profile: ProfileSpec,
        direction: [Expr; 3],
        #[serde(default)]
        holes: Vec<HoleLoopSpec>,
    },
    Revolve {
        profile: ProfileSpec,
        axis_origin: [Expr; 3],
        axis_dir: [Expr; 3],
        angle_deg: Expr,
    },
    Loft {
        profiles: Vec<ProfileSpec>,
        #[serde(default)]
        closed: bool,
    },
    SweepCircle {
        profile_radius: Expr,
        #[serde(default = "default_profile_segments")]
        profile_segments: u32,
        path_center: [Expr; 3],
        path_radius: Expr,
        path_normal: [Expr; 3],
        #[serde(default = "default_segments")]
        path_segments: u32,
    },
    SweepHelix {
        profile_radius: Expr,
        #[serde(default = "default_profile_segments")]
        profile_segments: u32,
        helix_radius: Expr,
        pitch: Expr,
        height: Expr,
        turns: Expr,
        #[serde(default = "default_segments")]
        path_segments: u32,
    },
    Union {
        a: usize,
        b: usize,
    },
    /// Single blind transverse difference with fixed entrance sampling.
    BlindDrill {
        a: usize,
        b: usize,
        /// Initial dimensions used only to choose cap partition stations.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        reference: Option<Vec<f64>>,
    },
    Difference {
        a: usize,
        b: usize,
    },
    Intersection {
        a: usize,
        b: usize,
    },
    Fillet {
        target: usize,
        radius: Expr,
    },
    Chamfer {
        target: usize,
        distance: Expr,
    },
    Shell {
        target: usize,
        thickness: Expr,
    },
    ShellOpen {
        target: usize,
        thickness: Expr,
        open_faces: Vec<FaceRefSpec>,
    },
    Translate {
        target: usize,
        x: Expr,
        y: Expr,
        z: Expr,
    },
    Rotate {
        target: usize,
        x_deg: Expr,
        y_deg: Expr,
        z_deg: Expr,
    },
    Scale {
        target: usize,
        x: Expr,
        y: Expr,
        z: Expr,
    },
    Mirror {
        target: usize,
        plane_origin: [Expr; 3],
        plane_normal: [Expr; 3],
    },
    EdgeBlend {
        target: usize,
        query: EdgeQuerySpec,
        size: Expr,
        /// `1.0` = circular fillet, `0.0` = flat chamfer, `(0, 1)` = blended loft.
        #[serde(default = "default_blend_shape")]
        shape: Expr,
    },
    LinearPattern {
        target: usize,
        direction: [Expr; 3],
        count: u32,
        spacing: Expr,
    },
    CircularPattern {
        target: usize,
        axis_origin: [Expr; 3],
        axis_dir: [Expr; 3],
        count: u32,
        angle_deg: Expr,
    },
    RotateAxis {
        target: usize,
        axis: [Expr; 3],
        angle_deg: Expr,
        #[serde(default = "default_origin")]
        origin: [Expr; 3],
    },
}

fn default_blend_shape() -> Expr {
    Expr::constant(1.0)
}

fn default_origin() -> [Expr; 3] {
    [
        Expr::constant(0.0),
        Expr::constant(0.0),
        Expr::constant(0.0),
    ]
}

fn default_segments() -> u32 {
    32
}

fn default_profile_segments() -> u32 {
    12
}

impl NodeOp {
    pub fn collect_params(&self, used: &mut BTreeSet<usize>) {
        match self {
            NodeOp::BicubicBlock { sx, sy, sz, offsets } => {
                for e in [sx, sy, sz].into_iter().chain(offsets) {
                    e.collect_params(used);
                }
            }
            NodeOp::Cube { sx, sy, sz } | NodeOp::Wedge { sx, sy, sz } => {
                sx.collect_params(used);
                sy.collect_params(used);
                sz.collect_params(used);
            }
            NodeOp::Cylinder { radius, height, .. } | NodeOp::Prism { radius, height, .. } => {
                radius.collect_params(used);
                height.collect_params(used);
            }
            NodeOp::Sphere { radius, .. } => radius.collect_params(used),
            NodeOp::Cone {
                radius_bottom,
                radius_top,
                height,
                ..
            } => {
                radius_bottom.collect_params(used);
                radius_top.collect_params(used);
                height.collect_params(used);
            }
            NodeOp::Torus {
                major_radius,
                minor_radius,
                ..
            } => {
                major_radius.collect_params(used);
                minor_radius.collect_params(used);
            }
            NodeOp::Extrude {
                profile,
                direction,
                holes,
            } => {
                profile.collect_params(used);
                collect_vec3(direction, used);
                for h in holes {
                    h.collect_params(used);
                }
            }
            NodeOp::Revolve {
                profile,
                axis_origin,
                axis_dir,
                angle_deg,
            } => {
                profile.collect_params(used);
                collect_vec3(axis_origin, used);
                collect_vec3(axis_dir, used);
                angle_deg.collect_params(used);
            }
            NodeOp::Loft { profiles, .. } => {
                for p in profiles {
                    p.collect_params(used);
                }
            }
            NodeOp::SweepCircle {
                profile_radius,
                path_center,
                path_radius,
                path_normal,
                ..
            } => {
                profile_radius.collect_params(used);
                collect_vec3(path_center, used);
                path_radius.collect_params(used);
                collect_vec3(path_normal, used);
            }
            NodeOp::SweepHelix {
                profile_radius,
                helix_radius,
                pitch,
                height,
                turns,
                ..
            } => {
                profile_radius.collect_params(used);
                helix_radius.collect_params(used);
                pitch.collect_params(used);
                height.collect_params(used);
                turns.collect_params(used);
            }
            NodeOp::Union { .. } | NodeOp::BlindDrill { .. } | NodeOp::Difference { .. } | NodeOp::Intersection { .. } => {}
            NodeOp::Fillet { radius, .. } => radius.collect_params(used),
            NodeOp::Chamfer { distance, .. } => distance.collect_params(used),
            NodeOp::Shell { thickness, .. } => thickness.collect_params(used),
            NodeOp::ShellOpen {
                thickness,
                open_faces,
                ..
            } => {
                thickness.collect_params(used);
                for f in open_faces {
                    f.collect_params(used);
                }
            }
            NodeOp::Translate { x, y, z, .. } | NodeOp::Scale { x, y, z, .. } => {
                x.collect_params(used);
                y.collect_params(used);
                z.collect_params(used);
            }
            NodeOp::Rotate {
                x_deg,
                y_deg,
                z_deg,
                ..
            } => {
                x_deg.collect_params(used);
                y_deg.collect_params(used);
                z_deg.collect_params(used);
            }
            NodeOp::Mirror {
                plane_origin,
                plane_normal,
                ..
            } => {
                collect_vec3(plane_origin, used);
                collect_vec3(plane_normal, used);
            }
            NodeOp::EdgeBlend {
                query, size, shape, ..
            } => {
                query.collect_params(used);
                size.collect_params(used);
                shape.collect_params(used);
            }
            NodeOp::LinearPattern {
                direction, spacing, ..
            } => {
                collect_vec3(direction, used);
                spacing.collect_params(used);
            }
            NodeOp::CircularPattern {
                axis_origin,
                axis_dir,
                angle_deg,
                ..
            } => {
                collect_vec3(axis_origin, used);
                collect_vec3(axis_dir, used);
                angle_deg.collect_params(used);
            }
            NodeOp::RotateAxis {
                axis,
                angle_deg,
                origin,
                ..
            } => {
                collect_vec3(axis, used);
                angle_deg.collect_params(used);
                collect_vec3(origin, used);
            }
        }
    }
}

/// JSON-serializable parametric CAD program specification.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ProgramSpec {
    pub num_params: usize,
    #[serde(default)]
    pub param_names: Vec<String>,
    pub nodes: Vec<NodeOp>,
    pub output: usize,
}

/// Validated, compiled parametric CAD program ready for native Rust evaluation.
#[derive(Debug, Clone)]
pub struct Program {
    spec: ProgramSpec,
    used_params: BTreeSet<usize>,
    /// Transitive parameter dependencies for each node in the DAG (enables subtree caching).
    node_deps: Vec<BTreeSet<usize>>,
    /// Direct parent (input) node indices for each node.
    parents: Vec<Vec<usize>>,
    /// Nodes reachable from `spec.output` (dead branches are skipped at evaluation).
    reachable: Vec<bool>,
    blind_guides: std::collections::BTreeMap<usize, solidgrad_geom::TransverseGuide>,
}

impl Program {
    pub fn from_spec(spec: ProgramSpec) -> Result<Self, CoreError> {
        if spec.nodes.is_empty() {
            return Err(CoreError::InvalidSpec("program has no nodes".into()));
        }
        if !spec.param_names.is_empty() && spec.param_names.len() != spec.num_params {
            return Err(CoreError::InvalidSpec(format!(
                "param_names length {} does not match num_params {}",
                spec.param_names.len(),
                spec.num_params
            )));
        }
        if spec.output >= spec.nodes.len() {
            return Err(CoreError::InvalidSpec(format!(
                "output node {} out of bounds for {} nodes",
                spec.output,
                spec.nodes.len()
            )));
        }
        // Validate DAG topological ordering and compute transitive parameter dependencies per node.
        let mut node_deps: Vec<BTreeSet<usize>> = Vec::with_capacity(spec.nodes.len());
        let mut parents: Vec<Vec<usize>> = Vec::with_capacity(spec.nodes.len());
        for (i, node) in spec.nodes.iter().enumerate() {
            let check_ref = |r: usize| -> Result<(), CoreError> {
                if r >= i {
                    return Err(CoreError::InvalidSpec(format!(
                        "node {i} references non-preceding node {r}"
                    )));
                }
                Ok(())
            };
            let mut deps = BTreeSet::new();
            let mut node_parents = Vec::new();
            node.collect_params(&mut deps);
            match node {
                NodeOp::Union { a, b }
                | NodeOp::BlindDrill { a, b, .. }
                | NodeOp::Difference { a, b }
                | NodeOp::Intersection { a, b } => {
                    check_ref(*a)?;
                    check_ref(*b)?;
                    deps.extend(node_deps[*a].iter().copied());
                    deps.extend(node_deps[*b].iter().copied());
                    node_parents.push(*a);
                    node_parents.push(*b);
                }
                NodeOp::Fillet { target, .. }
                | NodeOp::Chamfer { target, .. }
                | NodeOp::EdgeBlend { target, .. }
                | NodeOp::Shell { target, .. }
                | NodeOp::ShellOpen { target, .. }
                | NodeOp::LinearPattern { target, .. }
                | NodeOp::CircularPattern { target, .. }
                | NodeOp::Translate { target, .. }
                | NodeOp::Rotate { target, .. }
                | NodeOp::RotateAxis { target, .. }
                | NodeOp::Scale { target, .. }
                | NodeOp::Mirror { target, .. } => {
                    check_ref(*target)?;
                    deps.extend(node_deps[*target].iter().copied());
                    node_parents.push(*target);
                }
                _ => {}
            }
            node_deps.push(deps);
            parents.push(node_parents);
        }
        let mut reachable = vec![false; spec.nodes.len()];
        let mut stack = vec![spec.output];
        while let Some(u) = stack.pop() {
            if !reachable[u] {
                reachable[u] = true;
                for &p in &parents[u] {
                    if !reachable[p] {
                        stack.push(p);
                    }
                }
            }
        }
        let used_params = node_deps[spec.output].clone();
        for &idx in &used_params {
            if idx >= spec.num_params {
                return Err(CoreError::ParamIndexOutOfBounds {
                    index: idx,
                    len: spec.num_params,
                });
            }
        }
        let mut program = Self {
            spec,
            used_params,
            node_deps,
            parents,
            reachable,
            blind_guides: Default::default(),
        };
        for (i, node) in program.spec.nodes.iter().enumerate() {
            if let NodeOp::BlindDrill { a, b, reference: Some(theta) } = node {
                if theta.len() != program.num_params() || !theta.iter().all(|v| v.is_finite()) {
                    return Err(CoreError::InvalidSpec(format!("invalid reference for blind_drill node {i}")));
                }
                if program.reachable[i] {
                    if let Some(guide) = program.blind_guide(*a, *b, theta) {
                        program.blind_guides.insert(i, guide);
                    }
                }
            }
        }
        Ok(program)
    }

    /// Capture only the initial cylinder axes and dimensions. Avoid running
    /// Boolean history at compile time. An unavailable reference must not
    /// prevent evaluating valid parameters later with a fresh partition.
    fn blind_guide(&self, a: usize, b: usize, theta: &[f64]) -> Option<solidgrad_geom::TransverseGuide> {
        use solidgrad::solidgrad_booleans::cyl_cyl::detect_simple_cylinder;
        let limit = a.max(b) + 1;
        let mut active = vec![false; limit];
        for mut index in [a, b] {
            loop {
                active[index] = true;
                match &self.spec.nodes[index] {
                    NodeOp::Cylinder { .. } => break,
                    NodeOp::Translate { target, .. } | NodeOp::Rotate { target, .. }
                    | NodeOp::RotateAxis { target, .. } | NodeOp::Scale { target, .. }
                    | NodeOp::Mirror { target, .. } => index = *target,
                    _ => return None,
                }
            }
        }
        catch_unwind(AssertUnwindSafe(|| {
            let solids = self.build_solids_inner(theta, None, &active, limit, None).ok()?;
            let stock = detect_simple_cylinder(solids[a].as_brep()?)?.0;
            let tool = detect_simple_cylinder(solids[b].as_brep()?)?.0;
            solidgrad_geom::TransverseGuide::new(&stock, &tool)
        })).ok().flatten()
    }

    pub fn from_json(json: &str) -> Result<Self, CoreError> {
        let spec: ProgramSpec =
            serde_json::from_str(json).map_err(|e| CoreError::InvalidSpec(e.to_string()))?;
        Self::from_spec(spec)
    }

    pub fn num_params(&self) -> usize {
        self.spec.num_params
    }

    pub fn param_names(&self) -> &[String] {
        &self.spec.param_names
    }

    pub fn used_params(&self) -> &BTreeSet<usize> {
        &self.used_params
    }

    pub fn spec(&self) -> &ProgramSpec {
        &self.spec
    }

    pub fn is_reachable(&self, node: usize) -> bool {
        self.reachable.get(node).copied().unwrap_or(false)
    }

    pub fn node_depends_on(&self, node: usize, param: usize) -> bool {
        self.node_deps
            .get(node)
            .is_some_and(|deps| deps.contains(&param))
    }

    /// Build all intermediate solids and the final output `Solid` at `theta`.
    pub fn build_all_solids(&self, theta: &[f64]) -> Result<Vec<Solid>, CoreError> {
        self.build_full(theta, None)
    }

    /// Evaluate the same DAG once, keeping operation-local cut and fillet records.
    /// Each evaluation has a fresh scope, even for identical parameters.
    pub fn build_with_history(&self, theta: &[f64]) -> Result<RecordedBuild<'_>, CoreError> {
        let mut records = Records::default();
        let solids = self.build_full(theta, Some(&mut records))?;
        Ok(RecordedBuild {
            program: self,
            theta: theta.into(),
            solids,
            records,
        })
    }

    fn build_full(
        &self,
        theta: &[f64],
        records: Option<&mut Records>,
    ) -> Result<Vec<Solid>, CoreError> {
        #[cfg(feature = "architecture-trace")]
        crate::trace::FULL_BUILDS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        if theta.len() != self.spec.num_params {
            return Err(CoreError::ParamCountMismatch {
                expected: self.spec.num_params,
                got: theta.len(),
            });
        }
        let result = catch_unwind(AssertUnwindSafe(|| {
            self.build_solids_inner(theta, None, &self.reachable, self.spec.nodes.len(), records)
        }));
        match result {
            Ok(res) => res,
            Err(payload) => Err(CoreError::KernelPanic(panic_message(payload))),
        }
    }

    /// Build ONLY the ancestor subgraph of `target_node` (reusing cached `base_solids`
    /// for every node that does not depend on `changed_param`), returning `target_node`'s
    /// exact `BRepSolid`. Used by provenance-tracked local-node probes so downstream
    /// Booleans and unrelated branches are never rebuilt.
    pub fn build_node_incremental(
        &self,
        theta: &[f64],
        target_node: usize,
        changed_param: usize,
        base_solids: &[Solid],
    ) -> Result<BRepSolid, CoreError> {
        if theta.len() != self.spec.num_params {
            return Err(CoreError::ParamCountMismatch {
                expected: self.spec.num_params,
                got: theta.len(),
            });
        }
        if target_node >= self.spec.nodes.len() {
            return Err(CoreError::InvalidSpec(format!(
                "target_node {target_node} out of bounds for {} nodes",
                self.spec.nodes.len()
            )));
        }
        if base_solids.len() != self.spec.nodes.len() {
            return Err(CoreError::InvalidSpec(format!(
                "base_solids length {} does not match node count {}",
                base_solids.len(),
                self.spec.nodes.len()
            )));
        }
        let mut active = vec![false; target_node + 1];
        let mut stack = vec![target_node];
        while let Some(u) = stack.pop() {
            if !active[u] {
                active[u] = true;
                for &p in &self.parents[u] {
                    if !active[p] {
                        stack.push(p);
                    }
                }
            }
        }
        let result = catch_unwind(AssertUnwindSafe(|| {
            self.build_solids_inner(
                theta,
                Some((changed_param, base_solids)),
                &active,
                target_node + 1,
                None,
            )
        }));
        let solids = match result {
            Ok(res) => res?,
            Err(payload) => return Err(CoreError::KernelPanic(panic_message(payload))),
        };
        let solid = &solids[target_node];
        if let Some(why) = solid.why_not_brep() {
            return Err(CoreError::DegradedToMesh(why));
        }
        solid
            .as_brep()
            .cloned()
            .ok_or_else(|| CoreError::DegradedToMesh("solid has no B-rep payload".into()))
    }

    /// Build the exact `BRepSolid` at `theta`, reusing cached intermediate solids from
    /// `base_solids` for every DAG node that does NOT transitively depend on `changed_param`.
    pub fn build_brep_incremental(
        &self,
        theta: &[f64],
        changed_param: usize,
        base_solids: &[Solid],
    ) -> Result<BRepSolid, CoreError> {
        self.build_node_incremental(theta, self.spec.output, changed_param, base_solids)
    }

    /// Build the exact `Solid` at parameter vector `theta` (catching kernel panics).
    pub fn build_solid(&self, theta: &[f64]) -> Result<Solid, CoreError> {
        let mut solids = self.build_all_solids(theta)?;
        Ok(solids.swap_remove(self.spec.output))
    }

    /// Build the exact `BRepSolid` at `theta`, failing closed if any operation degraded to mesh.
    pub fn build_brep(&self, theta: &[f64]) -> Result<BRepSolid, CoreError> {
        let solid = self.build_solid(theta)?;
        if let Some(why) = solid.why_not_brep() {
            return Err(CoreError::DegradedToMesh(why));
        }
        solid
            .as_brep()
            .cloned()
            .ok_or_else(|| CoreError::DegradedToMesh("solid has no B-rep payload".into()))
    }

    /// Export the exact B-rep solid at `theta` directly to ISO 10303-21 STEP bytes
    /// without paying for tessellation or frozen-plan capture.
    pub fn export_step_bytes(&self, theta: &[f64]) -> Result<Vec<u8>, CoreError> {
        let brep = self.build_brep(theta)?;
        let res = catch_unwind(AssertUnwindSafe(|| {
            solidgrad::solidgrad_step::write_step_to_buffer_checked(&brep)
        }));
        match res {
            Ok(Ok(bytes)) => Ok(bytes),
            Ok(Err(e)) => Err(CoreError::StepExport(e.to_string())),
            Err(payload) => Err(CoreError::KernelPanic(panic_message(payload))),
        }
    }

    fn build_solids_inner(
        &self,
        theta: &[f64],
        cache: Option<(usize, &[Solid])>,
        active: &[bool],
        limit: usize,
        mut records: Option<&mut Records>,
    ) -> Result<Vec<Solid>, CoreError> {
        let mut solids: Vec<Solid> = Vec::with_capacity(limit);

        for (i, node) in self.spec.nodes.iter().take(limit).enumerate() {
            if !active[i] {
                solids.push(Solid::empty());
                continue;
            }
            if let Some((changed_param, base_solids)) = cache {
                if !self.node_deps[i].contains(&changed_param) {
                    solids.push(base_solids[i].clone());
                    continue;
                }
            }
            #[cfg(feature = "architecture-trace")]
            crate::trace::BUILT_NODES.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            let solid = match node {
                NodeOp::BicubicBlock { sx, sy, sz, offsets } => {
                    let size = [sx.eval(theta)?, sy.eval(theta)?, sz.eval(theta)?];
                    let [a, b, c, d] = offsets;
                    let lifts = [a.eval(theta)?, b.eval(theta)?, c.eval(theta)?, d.eval(theta)?];
                    bicubic::build(i, size, lifts)?
                }
                NodeOp::Cube { sx, sy, sz } => {
                    let (vx, vy, vz) = (sx.eval(theta)?, sy.eval(theta)?, sz.eval(theta)?);
                    if vx <= 0.0 || vy <= 0.0 || vz <= 0.0 {
                        return Err(CoreError::CadBuild(format!(
                            "node {i} cube requires positive dimensions, got ({vx}, {vy}, {vz})"
                        )));
                    }
                    Solid::cube(vx, vy, vz)
                }
                NodeOp::Cylinder {
                    radius,
                    height,
                    segments,
                } => {
                    let (r, h) = (radius.eval(theta)?, height.eval(theta)?);
                    if r <= 0.0 || h <= 0.0 {
                        return Err(CoreError::CadBuild(format!(
                            "node {i} cylinder requires positive radius/height, got ({r}, {h})"
                        )));
                    }
                    Solid::cylinder(r, h, *segments)
                }
                NodeOp::Sphere { radius, segments } => {
                    let r = radius.eval(theta)?;
                    if r <= 0.0 {
                        return Err(CoreError::CadBuild(format!(
                            "node {i} sphere requires positive radius, got {r}"
                        )));
                    }
                    Solid::sphere(r, *segments)
                }
                NodeOp::Cone {
                    radius_bottom,
                    radius_top,
                    height,
                    segments,
                } => {
                    let (rb, rt, h) = (
                        radius_bottom.eval(theta)?,
                        radius_top.eval(theta)?,
                        height.eval(theta)?,
                    );
                    if rb < 0.0 || rt < 0.0 || (rb == 0.0 && rt == 0.0) || h <= 0.0 {
                        return Err(CoreError::CadBuild(format!(
                            "node {i} cone invalid dimensions ({rb}, {rt}, {h})"
                        )));
                    }
                    Solid::cone(rb, rt, h, *segments)
                }
                NodeOp::Torus {
                    major_radius,
                    minor_radius,
                    segments,
                } => {
                    let (big_r, small_r) = (major_radius.eval(theta)?, minor_radius.eval(theta)?);
                    if big_r <= 0.0 || small_r <= 0.0 || small_r >= big_r {
                        return Err(CoreError::CadBuild(format!(
                            "node {i} torus requires 0 < minor < major, got ({big_r}, {small_r})"
                        )));
                    }
                    Solid::torus(big_r, small_r, *segments)
                }
                NodeOp::Wedge { sx, sy, sz } => {
                    let (vx, vy, vz) = (sx.eval(theta)?, sy.eval(theta)?, sz.eval(theta)?);
                    if vx <= 0.0 || vy <= 0.0 || vz <= 0.0 {
                        return Err(CoreError::CadBuild(format!(
                            "node {i} wedge requires positive dimensions, got ({vx}, {vy}, {vz})"
                        )));
                    }
                    Solid::wedge(vx, vy, vz)
                }
                NodeOp::Prism {
                    sides,
                    radius,
                    height,
                } => {
                    let (r, h) = (radius.eval(theta)?, height.eval(theta)?);
                    if *sides < 3 || r <= 0.0 || h <= 0.0 {
                        return Err(CoreError::CadBuild(format!(
                            "node {i} prism invalid args (sides={sides}, r={r}, h={h})"
                        )));
                    }
                    Solid::prism(*sides, r, h)
                }
                NodeOp::Extrude {
                    profile,
                    direction,
                    holes,
                } => {
                    let prof = profile.build(theta)?;
                    let d = eval_vec3(direction, theta)?;
                    let dir = Vec3::new(d[0], d[1], d[2]);
                    let curved = !prof.is_line_only() || holes.iter().any(|h| {
                        h.segments.iter().any(|s| matches!(s, SegmentSpec::Arc { .. }))
                    });
                    if curved && profile.variable_shear(direction) {
                        let loops = holes
                            .iter()
                            .map(|h| h.build(theta))
                            .collect::<Result<Vec<_>, _>>()?;
                        let brep = solidgrad_sketch::extrude_arc_panels(&prof, &loops, dir)
                            .map_err(|e| CoreError::CadBuild(format!("node {i} extrude: {e}")))?;
                        Solid::from_brep(brep)
                    } else if holes.is_empty() {
                        Solid::extrude(prof, dir)
                            .map_err(|e| CoreError::CadBuild(format!("node {i} extrude: {e}")))?
                    } else {
                        let hole_loops: Vec<Vec<SketchSegment>> = holes
                            .iter()
                            .map(|h| h.build(theta))
                            .collect::<Result<_, _>>()?;
                        Solid::extrude_with_holes(prof, &hole_loops, dir).map_err(|e| {
                            CoreError::CadBuild(format!("node {i} extrude_with_holes: {e}"))
                        })?
                    }
                }
                NodeOp::Revolve {
                    profile,
                    axis_origin,
                    axis_dir,
                    angle_deg,
                } => {
                    let prof = profile.build(theta)?;
                    let ao = eval_vec3(axis_origin, theta)?;
                    let ad = eval_vec3(axis_dir, theta)?;
                    let ang = angle_deg.eval(theta)?;
                    Solid::revolve(
                        prof,
                        Point3::new(ao[0], ao[1], ao[2]),
                        Vec3::new(ad[0], ad[1], ad[2]),
                        ang,
                    )
                    .map_err(|e| CoreError::CadBuild(format!("node {i} revolve: {e}")))?
                }
                NodeOp::Loft { profiles, closed } => {
                    let built: Vec<SketchProfile> = profiles
                        .iter()
                        .map(|p| p.build(theta))
                        .collect::<Result<_, _>>()?;
                    Solid::loft(
                        &built,
                        LoftOptions {
                            mode: LoftMode::Ruled,
                            closed: *closed,
                        },
                    )
                    .map_err(|e| CoreError::CadBuild(format!("node {i} loft: {e}")))?
                }
                NodeOp::SweepCircle {
                    profile_radius,
                    profile_segments,
                    path_center,
                    path_radius,
                    path_normal,
                    path_segments,
                } => {
                    let pr = profile_radius.eval(theta)?;
                    let pc = eval_vec3(path_center, theta)?;
                    let rr = path_radius.eval(theta)?;
                    let pn = eval_vec3(path_normal, theta)?;
                    if !pr.is_finite() || !rr.is_finite() || pr <= 0.0 || rr <= pr {
                        return Err(CoreError::CadBuild(format!(
                            "node {i} sweep_circle requires 0 < profile radius < path radius"
                        )));
                    }
                    // The swept circle is exactly a ring torus. Capping
                    // both ends of the periodic path creates overlapping
                    // faces at the seam and a non-manifold shell.
                    let normal = Vec3::new(pn[0], pn[1], pn[2]);
                    if !normal.norm().is_finite() || normal.norm() < 1e-12 {
                        return Err(CoreError::CadBuild(format!(
                            "node {i} sweep_circle requires a finite nonzero path normal"
                        )));
                    }
                    let n = normal.normalize();
                    // The ring plane is unoriented. Use the opposite normal
                    // near -Z to avoid a discontinuous half-turn of the seam
                    // under arbitrarily small perturbations at the south pole.
                    let n = if n.z < -0.5 { -n } else { n };
                    let cross = Vec3::z().cross(n);
                    let tilt = if cross.norm() > 1e-14 {
                        Transform::rotation_about_axis(
                            &Dir3::new_normalize(cross),
                            cross.norm().atan2(n.z),
                        )
                    } else {
                        Transform::rotation_x(0.0)
                    };
                    Solid::torus(rr, pr, (*profile_segments).max(*path_segments).max(4))
                        .apply_transform(&tilt)
                        .translate(pc[0], pc[1], pc[2])
                }
                NodeOp::SweepHelix {
                    profile_radius,
                    profile_segments,
                    helix_radius,
                    pitch,
                    height,
                    turns,
                    path_segments,
                } => {
                    let pr = profile_radius.eval(theta)?;
                    let hr = helix_radius.eval(theta)?;
                    // Explicit height and turns determine the pitch.
                    pitch.eval(theta)?;
                    let h = height.eval(theta)?;
                    let t = turns.eval(theta)?;
                    let tube = helical_tube(pr, hr, h, t, *profile_segments, *path_segments)
                        .map_err(|e| CoreError::CadBuild(format!("node {i} sweep_helix: {e}")))?;
                    Solid::from_brep(tube)
                }
                NodeOp::Union { a, b } => run_boolean(i, &solids[*a], &solids[*b], BooleanOp::Union)?,
                NodeOp::BlindDrill { a, b, .. } => {
                    let (part, loss) = solids[*a].try_blind_drill_at(&solids[*b], self.blind_guides.get(&i).copied()).map_err(|e| {
                        CoreError::CadBuild(format!("node {i} blind_drill requires a certified transverse blind cut with stock clearance: {e}"))
                    })?;
                    if loss.is_some() || part.as_brep().is_none() {
                        return Err(CoreError::DegradedToMesh(format!("node {i} blind_drill lost the analytic cut")));
                    }
                    part
                }
                NodeOp::Difference { a, b } => {
                    let op = BooleanOp::Difference;
                    if let Some(records) = records.as_deref_mut() {
                        let value = solids[*a].try_difference_with_slot(&solids[*b], |history, slot| {
                            records.cuts.insert(i, history);
                            if !matches!(slot, Err(HistoryError::UnsupportedCut)) {
                                records.slots.insert(i, slot);
                            }
                        });
                        check_boolean(i, op, value)?
                    } else {
                        run_boolean(i, &solids[*a], &solids[*b], op)?
                    }
                }
                NodeOp::Intersection { a, b } => {
                    run_boolean(i, &solids[*a], &solids[*b], BooleanOp::Intersection)?
                }
                NodeOp::Fillet { target, radius } => {
                    let r = radius.eval(theta)?;
                    let value = if let Some(records) = records.as_deref_mut() {
                        solids[*target].fillet_recorded(r).map(|(solid, history)| {
                            records.fillets.insert(i, history);
                            solid
                        })
                    } else {
                        solids[*target].fillet(r)
                    };
                    value.map_err(|e| CoreError::CadBuild(format!("node {i} fillet: {e}")))?
                }
                NodeOp::Chamfer { target, distance } => {
                    let d = distance.eval(theta)?;
                    solids[*target]
                        .chamfer(d)
                        .map_err(|e| CoreError::CadBuild(format!("node {i} chamfer: {e}")))?
                }
                NodeOp::Shell { target, thickness } => {
                    let t = thickness.eval(theta)?;
                    let (res, degraded) = solids[*target].shell_reported(t);
                    if let Some(reason) = degraded {
                        return Err(CoreError::DegradedToMesh(format!(
                            "node {i} shell degraded to mesh approximation: {reason}"
                        )));
                    }
                    res.map_err(|e| CoreError::CadBuild(format!("node {i} shell: {e}")))?
                }
                NodeOp::ShellOpen {
                    target,
                    thickness,
                    open_faces,
                } => {
                    let t = thickness.eval(theta)?;
                    let refs: Vec<FaceRef> = open_faces
                        .iter()
                        .map(|f| f.eval(theta))
                        .collect::<Result<_, _>>()?;
                    solids[*target]
                        .shell_open_refs(t, &refs)
                        .map_err(|e| CoreError::CadBuild(format!("node {i} shell_open: {e}")))?
                }
                NodeOp::Translate { target, x, y, z } => {
                    solids[*target].translate(x.eval(theta)?, y.eval(theta)?, z.eval(theta)?)
                }
                NodeOp::Rotate {
                    target,
                    x_deg,
                    y_deg,
                    z_deg,
                } => solids[*target].rotate(
                    x_deg.eval(theta)?,
                    y_deg.eval(theta)?,
                    z_deg.eval(theta)?,
                ),
                NodeOp::Scale { target, x, y, z } => {
                    let (sx, sy, sz) = (x.eval(theta)?, y.eval(theta)?, z.eval(theta)?);
                    if sx <= 0.0 || sy <= 0.0 || sz <= 0.0 {
                        return Err(CoreError::CadBuild(format!(
                            "node {i} scale requires strictly positive factors, got ({sx}, {sy}, {sz})"
                        )));
                    }
                    let is_uniform = (sx - sy).abs() <= 1e-12 * sx.max(sy).max(1.0)
                        && (sy - sz).abs() <= 1e-12 * sy.max(sz).max(1.0);
                    if !is_uniform {
                        if let Some(brep) = solids[*target].as_brep() {
                            use solidgrad_geom::{
                                BilinearSurface, ConeSurface, CylinderSurface, SurfaceKind,
                            };
                            // Polynomials are closed under affine maps. Restrict
                            // spline support to complete control-net patches with
                            // known trims. Keep circular quadrics only if the
                            // stretch preserves their circular cross sections.
                            let loses_circle = |axis| circular_axes(axis, [sx, sy, sz]).is_none();
                            let unsupported = brep.topology.faces.values().any(|f| {
                                let s = &brep.geometry.surfaces[f.surface_index];
                                match s.surface_type() {
                                    SurfaceKind::Plane => false,
                                    SurfaceKind::Cylinder => s
                                        .as_any()
                                        .downcast_ref::<CylinderSurface>()
                                        .is_none_or(|c| loses_circle(*c.axis.as_ref())),
                                    SurfaceKind::Cone => s
                                        .as_any()
                                        .downcast_ref::<ConeSurface>()
                                        .is_none_or(|c| loses_circle(*c.axis.as_ref())),
                                    SurfaceKind::Bilinear => s
                                        .as_any()
                                        .downcast_ref::<BilinearSurface>()
                                        .is_none_or(|b| b.corner_normals.is_some()),
                                    SurfaceKind::BSpline => f.bezier_grid.is_none(),
                                    _ => true,
                                }
                            });
                            if unsupported {
                                return Err(CoreError::CadBuild(format!(
                                    "node {i} non-uniform scale ({sx}, {sy}, {sz}) is unsupported on curved analytic B-rep surfaces; use uniform scale or parameterize dimensions directly"
                                )));
                            }
                        }
                    }
                    solids[*target].scale(sx, sy, sz)
                }
                NodeOp::Mirror {
                    target,
                    plane_origin,
                    plane_normal,
                } => {
                    let po = eval_vec3(plane_origin, theta)?;
                    let pn = eval_vec3(plane_normal, theta)?;
                    solids[*target].mirror(po, pn)
                }
                NodeOp::EdgeBlend {
                    target,
                    query,
                    size,
                    shape,
                } => {
                    let sz = size.eval(theta)?;
                    let sh = shape.eval(theta)?;
                    if !sz.is_finite() || sz <= 0.0 {
                        return Err(CoreError::CadBuild(format!(
                            "node {i} edge_blend requires positive size, got {sz}"
                        )));
                    }
                    let target_solid = &solids[*target];
                    let edge_query = match query {
                        EdgeQuerySpec::All => EdgeQuery::All,
                        EdgeQuerySpec::Near { point } => {
                            let p_arr = eval_vec3(point, theta)?;
                            let pt = Point3::new(p_arr[0], p_arr[1], p_arr[2]);
                            EdgeQuery::Near { point: pt }
                        }
                        EdgeQuerySpec::Direction { axis, tol_deg } => {
                            let a = eval_vec3(axis, theta)?;
                            let tdeg = tol_deg.eval(theta)?;
                            EdgeQuery::Direction {
                                axis: Vec3::new(a[0], a[1], a[2]),
                                tol_deg: tdeg,
                            }
                        }
                        EdgeQuerySpec::Named { face_a, face_b } => {
                            let (a, b) = target_solid
                                .resolve_named_edge(face_a, face_b)
                                .map_err(|e| {
                                    CoreError::CadBuild(format!(
                                        "node {i} edge_blend named ({face_a}, {face_b}): {e}"
                                    ))
                                })?;
                            EdgeQuery::Endpoints { a, b }
                        }
                    };
                    let keys = [BlendKey {
                        t: 0.0,
                        section: BlendSection {
                            size: sz,
                            shape: sh.clamp(0.0, 1.0),
                        },
                    }];
                    // Prefer analytic cylinder blends (`fillet_plane_chain_edges`) when
                    // doing a pure selective fillet on a plane-plane subset/miter chain
                    // without inner loops; otherwise delegate to `Solid::edge_blend`
                    // (which supports chamfers, variable shapes, holes, and revolved rims).
                    let mut analytic_out: Option<Solid> = None;
                    if sh >= 1.0 - 1e-12 && !matches!(edge_query, EdgeQuery::All) {
                        if let Some(brep) = target_solid.as_brep() {
                            let has_inner = brep
                                .topology
                                .faces
                                .values()
                                .any(|f| !f.inner_loops.is_empty());
                            if !has_inner {
                                let resolved = resolve_edge_query(brep, &edge_query);
                                let edge_ids: Vec<_> =
                                    resolved.iter().map(|r| r.edge_id).collect();
                                // The checked builder retains exact box arcs and
                                // rejects collapsed setbacks before sampling.
                                if !edge_ids.is_empty()
                                    && !(keys[0].section.shape == 1.
                                        && solidgrad_fillet::uses_box_fillet(brep, &resolved))
                                    && is_plane_plane_chain_set(brep, &edge_ids, sz)
                                {
                                    let (out_brep, results) =
                                        fillet_plane_chain_edges(brep, &edge_ids, sz);
                                    if !results.is_empty()
                                        && results
                                            .iter()
                                            .all(|r| matches!(r, FilletResult::Success { .. }))
                                    {
                                        analytic_out = Some(Solid::from_brep(out_brep));
                                    }
                                }
                            }
                        }
                    }
                    match analytic_out {
                        Some(s) => s,
                        None => target_solid
                            .edge_blend(&edge_query, &keys)
                            .map_err(|e| CoreError::CadBuild(format!("node {i} edge_blend: {e}")))?,
                    }
                }
                NodeOp::LinearPattern {
                    target,
                    direction,
                    count,
                    spacing,
                } => {
                    if *count == 0 {
                        return Err(CoreError::CadBuild(format!(
                            "node {i} linear_pattern requires count >= 1"
                        )));
                    }
                    let d = eval_vec3(direction, theta)?;
                    let sp = spacing.eval(theta)?;
                    let dv = Vec3::new(d[0], d[1], d[2]);
                    let dnorm = dv.norm();
                    if *count > 1 && dnorm < 1e-12 {
                        return Err(CoreError::CadBuild(format!(
                            "node {i} linear_pattern direction vector is zero"
                        )));
                    }
                    let base = &solids[*target];
                    if *count == 1 {
                        base.clone()
                    } else {
                        let unit = dv / dnorm;
                        let mut acc = base.clone();
                        for c in 1..*count {
                            let off = unit * (sp * (c as f64));
                            let copy = base.translate(off.x, off.y, off.z);
                            acc = run_boolean(i, &acc, &copy, BooleanOp::Union)?;
                        }
                        acc
                    }
                }
                NodeOp::CircularPattern {
                    target,
                    axis_origin,
                    axis_dir,
                    count,
                    angle_deg,
                } => {
                    if *count == 0 {
                        return Err(CoreError::CadBuild(format!(
                            "node {i} circular_pattern requires count >= 1"
                        )));
                    }
                    let ao = eval_vec3(axis_origin, theta)?;
                    let ad = eval_vec3(axis_dir, theta)?;
                    let ang_deg = angle_deg.eval(theta)?;
                    let av = Vec3::new(ad[0], ad[1], ad[2]);
                    let anorm = av.norm();
                    if *count > 1 && anorm < 1e-12 {
                        return Err(CoreError::CadBuild(format!(
                            "node {i} circular_pattern axis_dir is zero"
                        )));
                    }
                    let base = &solids[*target];
                    if *count == 1 {
                        base.clone()
                    } else {
                        let dir = Dir3::new_normalize(av);
                        let step = ang_deg.to_radians() / (*count as f64);
                        let t_to = Transform::translation(-ao[0], -ao[1], -ao[2]);
                        let t_back = Transform::translation(ao[0], ao[1], ao[2]);
                        let mut acc = base.clone();
                        for c in 1..*count {
                            let rot = Transform::rotation_about_axis(&dir, step * (c as f64));
                            let composed = t_back.then(&rot).then(&t_to);
                            let copy = base.apply_transform(&composed);
                            acc = run_boolean(i, &acc, &copy, BooleanOp::Union)?;
                        }
                        acc
                    }
                }
                NodeOp::RotateAxis {
                    target,
                    axis,
                    angle_deg,
                    origin,
                } => {
                    let av_arr = eval_vec3(axis, theta)?;
                    let orig = eval_vec3(origin, theta)?;
                    let ang = angle_deg.eval(theta)?.to_radians();
                    let av = Vec3::new(av_arr[0], av_arr[1], av_arr[2]);
                    if av.norm() < 1e-12 {
                        return Err(CoreError::CadBuild(format!(
                            "node {i} rotate_axis axis vector is zero"
                        )));
                    }
                    let dir = Dir3::new_normalize(av);
                    let t_to = Transform::translation(-orig[0], -orig[1], -orig[2]);
                    let rot = Transform::rotation_about_axis(&dir, ang);
                    let t_back = Transform::translation(orig[0], orig[1], orig[2]);
                    let composed = t_back.then(&rot).then(&t_to);
                    solids[*target].apply_transform(&composed)
                }
            };
            // Scope leaf/sketch face names by node index so face names remain unique
            // across Booleans and multi-part DAGs (enables `EdgeQuerySpec::Named`).
            let mut solid = solid;
            // A fresh DAG capture rotates the discrete rim even when the
            // infinite support is invariant under the rotation.
            if matches!(node, NodeOp::Cylinder { .. } | NodeOp::Cone { .. } | NodeOp::Revolve { .. }) {
                solid.track_material_rims();
            }
            if matches!(
                node,
                NodeOp::Cube { .. }
                    | NodeOp::Cylinder { .. }
                    | NodeOp::Sphere { .. }
                    | NodeOp::Cone { .. }
                    | NodeOp::Torus { .. }
                    | NodeOp::Wedge { .. }
                    | NodeOp::Prism { .. }
                    | NodeOp::Extrude { .. }
                    | NodeOp::Revolve { .. }
            ) {
                solid.set_name_scope(&format!("n{i}"));
            }
            solids.push(solid);
        }

        Ok(solids)
    }
}

pub(crate) fn panic_message(payload: Box<dyn std::any::Any + Send>) -> String {
    if let Some(s) = payload.downcast_ref::<&str>() {
        (*s).to_string()
    } else if let Some(s) = payload.downcast_ref::<String>() {
        s.clone()
    } else {
        "unknown panic in solidgrad".into()
    }
}

fn run_boolean(
    node_idx: usize,
    a: &Solid,
    b: &Solid,
    op: BooleanOp,
) -> Result<Solid, CoreError> {
    check_boolean(node_idx, op, a.try_boolean_reported_exact(b, op))
}

fn check_boolean(
    node_idx: usize,
    op: BooleanOp,
    value: Result<(Solid, Option<solidgrad::DegradeEvent>), solidgrad::BooleanError>,
) -> Result<Solid, CoreError> {
    let (res, degraded) = value
        .map_err(|e| CoreError::CadBuild(format!("node {node_idx} boolean {op:?}: {e}")))?;
    if let Some(ev) = degraded {
        return Err(CoreError::DegradedToMesh(format!(
            "node {node_idx} boolean {op:?} degraded: {ev:?}"
        )));
    }
    if res.as_brep().is_none() {
        return Err(CoreError::DegradedToMesh(format!(
            "node {node_idx} boolean {op:?} produced non-BRep solid"
        )));
    }
    Ok(res)
}
