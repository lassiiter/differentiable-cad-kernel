//! Programs: parametric CAD models as a list of operations.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::OnceLock;

use serde::{Deserialize, Serialize};
use solidgrad_kernel::{read_solid, ReadError, Solid};

use crate::error::CoreError;
use crate::expr::{collect_vec3, Expr, SOLVED};
use crate::pick::{EdgePick, FacePick};

/// One 2D segment in a sketch profile.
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
    /// An arc of an ellipse, or all of it if it ends where it starts. The first radius
    /// lies at `rotation_deg` from the sketch's x axis.
    EllipseArc {
        start: [Expr; 2],
        end: [Expr; 2],
        center: [Expr; 2],
        radii: [Expr; 2],
        rotation_deg: Expr,
        #[serde(default = "default_true")]
        ccw: bool,
    },
    /// A Bézier curve with control points between its ends.
    Bezier {
        start: [Expr; 2],
        end: [Expr; 2],
        controls: Vec<[Expr; 2]>,
    },
    /// A smooth curve through points. It does not bend at an end without a tangent.
    /// If it is `closed`, it is a whole loop and leads smoothly on into its start.
    Spline {
        start: [Expr; 2],
        end: [Expr; 2],
        #[serde(default)]
        points: Vec<[Expr; 2]>,
        #[serde(default)]
        start_tangent: Option<[Expr; 2]>,
        #[serde(default)]
        end_tangent: Option<[Expr; 2]>,
        #[serde(default)]
        closed: bool,
    },
}

fn default_true() -> bool {
    true
}

impl SegmentSpec {
    pub fn collect_params(&self, used: &mut BTreeSet<usize>) {
        let (start, end) = self.ends();
        let others: Vec<&[Expr; 2]> = match self {
            SegmentSpec::Line { .. } => vec![],
            SegmentSpec::Arc { center, .. } => vec![center],
            SegmentSpec::EllipseArc { center, radii, .. } => vec![center, radii],
            SegmentSpec::Bezier { controls, .. } => controls.iter().collect(),
            SegmentSpec::Spline {
                points,
                start_tangent,
                end_tangent,
                ..
            } => points
                .iter()
                .chain(start_tangent)
                .chain(end_tangent)
                .collect(),
        };
        for e in [start, end].into_iter().chain(others).flatten() {
            e.collect_params(used);
        }
        if let SegmentSpec::EllipseArc { rotation_deg, .. } = self {
            rotation_deg.collect_params(used);
        }
    }

    pub fn ends(&self) -> (&[Expr; 2], &[Expr; 2]) {
        match self {
            SegmentSpec::Line { start, end }
            | SegmentSpec::Arc { start, end, .. }
            | SegmentSpec::EllipseArc { start, end, .. }
            | SegmentSpec::Bezier { start, end, .. }
            | SegmentSpec::Spline { start, end, .. } => (start, end),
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
}

/// One step of a `PathSpec`, from where the last one ended.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum StepSpec {
    Line {
        to: [Expr; 3],
        /// Rounds the corner to the line that follows.
        #[serde(default)]
        radius: Option<Expr>,
    },
    /// Without a middle point the arc goes straight on from the step before.
    Arc {
        to: [Expr; 3],
        #[serde(default)]
        through: Option<[Expr; 3]>,
    },
    Curve {
        points: Vec<[Expr; 3]>,
        #[serde(default)]
        start_dir: Option<[Expr; 3]>,
        #[serde(default)]
        end_dir: Option<[Expr; 3]>,
    },
}

/// A path in space for `NodeOp::Sweep`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PathSpec {
    pub start: [Expr; 3],
    pub steps: Vec<StepSpec>,
    #[serde(default)]
    pub closed: bool,
}

impl PathSpec {
    pub fn collect_params(&self, used: &mut BTreeSet<usize>) {
        collect_vec3(&self.start, used);
        for step in &self.steps {
            match step {
                StepSpec::Line { to, radius } => {
                    collect_vec3(to, used);
                    radius.iter().for_each(|r| r.collect_params(used));
                }
                StepSpec::Arc { to, through } => {
                    collect_vec3(to, used);
                    through.iter().for_each(|p| collect_vec3(p, used));
                }
                StepSpec::Curve {
                    points,
                    start_dir,
                    end_dir,
                } => {
                    let all = points.iter().chain(start_dir).chain(end_dir);
                    all.for_each(|p| collect_vec3(p, used));
                }
            }
        }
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
    /// Sharp edges among these.
    Picked {
        pick: EdgePick,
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
            EdgeQuerySpec::Picked { pick } => pick.collect_params(used),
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
    /// All faces that this finds. The other fields then count for nothing.
    #[serde(default)]
    pub pick: Option<FacePick>,
}

impl FaceRefSpec {
    pub fn collect_params(&self, used: &mut BTreeSet<usize>) {
        if let Some(pick) = &self.pick {
            pick.collect_params(used);
        }
        if let Some(p) = &self.point {
            collect_vec3(p, used);
        }
        if let Some(n) = &self.normal {
            collect_vec3(n, used);
        }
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
    /// A solid of a STEP file, close to where the file has it.
    Step {
        /// A file with the solid and its units, which have these numbers in it.
        text: String,
        solid: u64,
        #[serde(default)]
        units: Option<u64>,
    },
    /// Turned, scaled and shifted by fixed numbers.
    Place {
        target: usize,
        /// Rows of a rotation or a mirror image.
        turn: [[f64; 3]; 3],
        scale: f64,
        shift: [f64; 3],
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
        /// Run through all sections smoothly instead of straight from one to the next.
        #[serde(default)]
        smooth: bool,
    },
    /// Any outline along any path. `sizes` are shares of the path's length, each with
    /// the size of the outline there.
    Sweep {
        profile: ProfileSpec,
        #[serde(default)]
        holes: Vec<HoleLoopSpec>,
        path: PathSpec,
        twist_deg: Expr,
        #[serde(default)]
        sizes: Vec<[Expr; 2]>,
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
    /// Older programs may call a blind cut `blind_drill`.
    #[serde(alias = "blind_drill")]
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
    /// Move faces along their outward normals. Without a pick, all of them.
    OffsetFaces {
        target: usize,
        distance: Expr,
        #[serde(default)]
        faces: Option<FacePick>,
    },
    /// Turn faces about an axis through `origin`, then shift them.
    MoveFaces {
        target: usize,
        faces: FacePick,
        by: [Expr; 3],
        #[serde(default = "default_axis")]
        axis: [Expr; 3],
        #[serde(default = "default_angle")]
        angle_deg: Expr,
        #[serde(default = "default_origin")]
        origin: [Expr; 3],
    },
    /// Lean walls by an angle from `pull`, about the plane square to it through
    /// `neutral`.
    Draft {
        target: usize,
        faces: FacePick,
        angle_deg: Expr,
        pull: [Expr; 3],
        neutral: [Expr; 3],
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
        /// The length of a chamfer beside `face`, if it is not `size` as on it.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        other: Option<Expr>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        face: Option<FaceRefSpec>,
        /// Radii of a fillet at shares of the edge's length, from the end nearest
        /// to `start`. If there are any, `size` is not used.
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        radii: Vec<[Expr; 2]>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        start: Option<[Expr; 3]>,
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

fn default_axis() -> [Expr; 3] {
    [0.0, 0.0, 1.0].map(Expr::constant)
}

fn default_angle() -> Expr {
    Expr::constant(0.0)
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
            NodeOp::BicubicBlock {
                sx,
                sy,
                sz,
                offsets,
            } => {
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
            NodeOp::Sweep {
                profile,
                holes,
                path,
                twist_deg,
                sizes,
            } => {
                profile.collect_params(used);
                holes.iter().for_each(|h| h.collect_params(used));
                path.collect_params(used);
                twist_deg.collect_params(used);
                sizes.iter().flatten().for_each(|e| e.collect_params(used));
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
            NodeOp::Union { .. } | NodeOp::Difference { .. } | NodeOp::Intersection { .. } => {}
            NodeOp::Step { .. } | NodeOp::Place { .. } => {}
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
            NodeOp::OffsetFaces {
                distance, faces, ..
            } => {
                distance.collect_params(used);
                if let Some(faces) = faces {
                    faces.collect_params(used);
                }
            }
            NodeOp::MoveFaces {
                faces,
                by,
                axis,
                angle_deg,
                origin,
                ..
            } => {
                faces.collect_params(used);
                angle_deg.collect_params(used);
                for v in [by, axis, origin] {
                    collect_vec3(v, used);
                }
            }
            NodeOp::Draft {
                faces,
                angle_deg,
                pull,
                neutral,
                ..
            } => {
                faces.collect_params(used);
                angle_deg.collect_params(used);
                collect_vec3(pull, used);
                collect_vec3(neutral, used);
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
                target: _,
                query,
                size,
                shape,
                other,
                face,
                radii,
                start,
            } => {
                query.collect_params(used);
                size.collect_params(used);
                shape.collect_params(used);
                for e in other.iter().chain(radii.iter().flatten()) {
                    e.collect_params(used);
                }
                if let Some(f) = face {
                    f.collect_params(used);
                }
                if let Some(p) = start {
                    collect_vec3(p, used);
                }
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

/// A plane through a point, which may depend on a program's parameters.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PlaneSpec {
    pub origin: [Expr; 3],
    pub normal: [Expr; 3],
    /// The first direction along the plane, if it matters.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub x_dir: Option<[Expr; 3]>,
}

impl PlaneSpec {
    pub fn from_json(json: &str) -> Result<Self, CoreError> {
        serde_json::from_str(json).map_err(|e| CoreError::InvalidSpec(e.to_string()))
    }
}

/// A value that a constraint system finds, and the value it was drawn with.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct UnknownSpec {
    /// Its number among the solved values of the whole program.
    pub index: usize,
    pub guess: Expr,
}

/// An expression that must be zero.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct EquationSpec {
    pub name: String,
    pub zero: Expr,
}

/// Equations solved together before any node is built. Of all solutions near
/// the drawn values it takes the closest. A system may read solved values of
/// systems before it, which it does not change.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SystemSpec {
    pub unknowns: Vec<UnknownSpec>,
    pub equations: Vec<EquationSpec>,
}

/// JSON-serializable parametric CAD program specification.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ProgramSpec {
    pub num_params: usize,
    #[serde(default)]
    pub param_names: Vec<String>,
    /// Constraint systems, whose solved values the nodes can read.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub systems: Vec<SystemSpec>,
    pub nodes: Vec<NodeOp>,
    pub output: usize,
    /// How loosely parts may fit together, as a share of their size, if that is
    /// more than the kernel takes for rounding.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fit: Option<f64>,
}

/// Validated, compiled parametric CAD program ready for native Rust evaluation.
#[derive(Debug, Clone)]
pub struct Program {
    spec: ProgramSpec,
    used_params: BTreeSet<usize>,
    /// Nodes reachable from `spec.output` (dead branches are skipped at evaluation).
    reachable: Vec<bool>,
    /// Constraint systems that the output depends on.
    solved: Vec<bool>,
    /// The solids of STEP files, by node, once they have been read.
    read: Vec<OnceLock<Result<ReadSolid, ReadError>>>,
}

/// A solid close to the origin, and where that origin is.
type ReadSolid = (Solid, [f64; 3]);

/// The slots that each constraint system reads from outside itself, by system,
/// and the system that finds each solved value.
type SystemInputs = (Vec<BTreeSet<usize>>, BTreeMap<usize, usize>);

fn system_inputs(systems: &[SystemSpec]) -> Result<SystemInputs, CoreError> {
    let invalid = |k: usize, what: &str| {
        Err(CoreError::InvalidSpec(format!(
            "constraint system {k}: {what}"
        )))
    };
    let count: usize = systems.iter().map(|s| s.unknowns.len()).sum();
    let (mut inputs, mut finds) = (Vec::new(), BTreeMap::new());
    for (k, system) in systems.iter().enumerate() {
        let mut used = BTreeSet::new();
        for u in &system.unknowns {
            u.guess.collect_params(&mut used);
        }
        if used.iter().any(|s| *s >= SOLVED && !finds.contains_key(s)) {
            return invalid(
                k,
                "a value is drawn from one that is not solved before the system",
            );
        }
        for u in &system.unknowns {
            // Without gaps, every value has a place in one list.
            if u.index >= count || finds.insert(SOLVED + u.index, k).is_some() {
                return invalid(k, "its values are not numbered in one sequence");
            }
        }
        for e in &system.equations {
            e.zero.collect_params(&mut used);
        }
        if used.iter().any(|s| *s >= SOLVED && !finds.contains_key(s)) {
            return invalid(k, "it reads values of a later system");
        }
        used.retain(|s| finds.get(s) != Some(&k));
        inputs.push(used);
    }
    Ok((inputs, finds))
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
        if spec.fit.is_some_and(|f| !(f > 0.0 && f <= 5e-6)) {
            return Err(CoreError::InvalidSpec(
                "fit must be above 0 and at most 5e-6".into(),
            ));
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
                | NodeOp::OffsetFaces { target, .. }
                | NodeOp::MoveFaces { target, .. }
                | NodeOp::Draft { target, .. }
                | NodeOp::LinearPattern { target, .. }
                | NodeOp::CircularPattern { target, .. }
                | NodeOp::Place { target, .. }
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
        // Solved values stand for whatever their systems read.
        let (inputs, finds) = system_inputs(&spec.systems)?;
        let mut solved = vec![false; spec.systems.len()];
        let mut used_params = node_deps[spec.output].clone();
        while let Some(slot) = used_params.last().copied().filter(|s| *s >= SOLVED) {
            used_params.remove(&slot);
            let k = *finds.get(&slot).ok_or_else(|| {
                CoreError::InvalidSpec(format!("no system finds value {}", slot - SOLVED))
            })?;
            if !std::mem::replace(&mut solved[k], true) {
                used_params.extend(&inputs[k]);
            }
        }
        for &idx in &used_params {
            if idx >= spec.num_params {
                return Err(CoreError::ParamIndexOutOfBounds {
                    index: idx,
                    len: spec.num_params,
                });
            }
        }
        for node in &spec.nodes {
            if let NodeOp::Place { turn, scale, .. } = node {
                let dot = |i: usize, j: usize| (0..3).map(|k| turn[i][k] * turn[j][k]).sum::<f64>();
                let off = |i: usize, j: usize| (dot(i, j) - (i == j) as u8 as f64).abs();
                let square = (0..9).all(|k| off(k / 3, k % 3) < 1e-6);
                if !square || !(*scale > 0.0 && scale.is_finite()) {
                    return Err(CoreError::InvalidSpec("a part is placed stretched".into()));
                }
            }
        }
        Ok(Self {
            read: spec.nodes.iter().map(|_| OnceLock::new()).collect(),
            spec,
            used_params,
            reachable,
            solved,
        })
    }

    pub fn from_json(json: &str) -> Result<Self, CoreError> {
        let spec: ProgramSpec =
            serde_json::from_str(json).map_err(|e| CoreError::InvalidSpec(e.to_string()))?;
        Self::from_spec(spec)
    }

    /// The solid of a STEP node.
    pub(crate) fn read(&self, node: usize) -> Result<&ReadSolid, CoreError> {
        let NodeOp::Step { text, solid, units } = &self.spec.nodes[node] else {
            unreachable!("only STEP nodes are read")
        };
        let read = || {
            read_solid(text, *solid, *units).map(|(mut made, at)| {
                for s in &mut made.surfaces {
                    s.name = format!("n{node}.{}", s.name.replace('/', ":"));
                }
                (made, at)
            })
        };
        let made = self.read[node].get_or_init(read).as_ref();
        made.map_err(|e| CoreError::CadBuild(format!("node {node}: {e}")))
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

    /// Whether the output depends on a constraint system.
    pub(crate) fn needs_system(&self, k: usize) -> bool {
        self.solved[k]
    }

    pub fn is_reachable(&self, node: usize) -> bool {
        self.reachable.get(node).copied().unwrap_or(false)
    }
}
