//! A program's solid and mesh at one parameter vector.

use std::sync::{Arc, OnceLock};
use std::time::Instant;

use serde::{Deserialize, Serialize};
use solidgrad_kernel::{self as kernel, Gap, Kind, Measure, Mesh, Quantity};

use crate::error::{CoreError, TopoSig};
use crate::evaluate::{build, plane, sum, Built, Part};
use crate::expr::At;
use crate::mass::{mass_properties, MassProperties};
use crate::pick::Picker;
use crate::program::{PlaneSpec, Program};

/// How many faces lie on each kind of surface.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct SurfaceCensus {
    pub plane: usize,
    pub cylinder: usize,
    pub sphere: usize,
    pub cone: usize,
    pub torus: usize,
    /// Helical tubes and freeform surfaces, which STEP stores as splines.
    pub spline: usize,
}

/// STEP text of the solid at `theta`, without a mesh.
pub fn export_step_bytes(program: &Program, theta: &[f64]) -> Result<Vec<u8>, CoreError> {
    step(&build(program, theta)?.part)
}

fn step(part: &Part) -> Result<Vec<u8>, CoreError> {
    let text = part
        .solid
        .to_step_at(part.at.each_ref().map(|x| x.v))
        .map_err(|e| CoreError::StepExport(e.to_string()))?;
    Ok(text.into_bytes())
}

fn mesh_error(e: kernel::Error) -> CoreError {
    CoreError::CadBuild(format!("mesh: {e}"))
}

/// The solid and mesh of a program at one parameter vector.
pub struct Capture {
    program: Arc<Program>,
    pub(crate) theta: Vec<f64>,
    segments: (u32, u32),
    pub(crate) built: Built,
    mesh: Mesh,
    signature: TopoSig,
    measure: OnceLock<Result<Measure, kernel::Error>>,
    build_ms: f64,
    capture_ms: f64,
}

/// Numbers of a `Cut`: its area, centroid, and the integrals of `xx`, `yy` and
/// `xy` about the centroid in the plane's own directions.
pub const CUT: usize = 7;

/// Where a plane cuts the part.
pub struct Cut {
    pub values: [f64; CUT],
    /// Their derivatives, a row for each parameter, or the reason for having none.
    pub rates: Vec<Result<[f64; CUT], CoreError>>,
    /// Closed lines around the area.
    pub loops: Vec<Vec<[f64; 3]>>,
    /// A point of the plane, its two directions and its normal.
    pub frame: [[f64; 3]; 4],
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
        let signature = signature(&built);
        check(
            expected.unwrap_or(signature),
            signature,
            "forward capture against expected signature",
        )?;
        let start = Instant::now();
        let segments = (segments.0.max(3), segments.1.max(1));
        let mesh = built
            .part
            .solid
            .mesh(segments.0 as usize)
            .map_err(mesh_error)?;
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

    /// A capture at other parameters that keeps this one's triangles.
    pub fn trial(&self, theta: Vec<f64>) -> Result<Self, CoreError> {
        let start = Instant::now();
        let (built, mesh) = self.replay(&theta)?;
        let ms = start.elapsed().as_secs_f64() * 1e3;
        Ok(Self {
            program: Arc::clone(&self.program),
            theta,
            segments: self.segments,
            signature: signature(&built),
            built,
            mesh,
            measure: OnceLock::new(),
            build_ms: ms,
            capture_ms: 0.0,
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
            expected.unwrap_or(self.signature),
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
        if self.corner(k) {
            return Err(self.no_rate(k));
        }
        Ok(())
    }

    fn corner(&self, k: usize) -> bool {
        self.built.kinks.contains(&k) || self.mesh.rates.undefined.contains(&k)
    }

    /// The parameters that move the mesh at two rates, or none.
    pub fn corners(&self) -> Vec<usize> {
        let used = self.program.used_params().iter().copied();
        used.filter(|&k| self.corner(k)).collect()
    }

    fn no_rate(&self, k: usize) -> CoreError {
        let kinks = &self.built.part.solid.kinks;
        let part = kinks.iter().find(|q| q.parameter == k);
        let why = match part {
            _ if self.built.kinks.contains(&k) => "an expression has a corner here".into(),
            Some(q) => format!("it parts {} and {}", q.between[0], q.between[1]),
            None => "a vertex would split".into(),
        };
        let name = self.name(k);
        CoreError::Diff(format!(
            "parameter {name} has no derivative at this shape, because {why}"
        ))
    }

    fn name(&self, k: usize) -> String {
        let names = self.program.param_names();
        names.get(k).cloned().unwrap_or(k.to_string())
    }

    pub fn mesh(&self) -> &Mesh {
        &self.mesh
    }
    /// How many parameters the program uses.
    pub fn used_params(&self) -> usize {
        self.program.used_params().len()
    }
    pub fn signature(&self) -> TopoSig {
        self.signature
    }
    /// How closely the parts of the solid had to fit, as a share of its size.
    pub fn fit(&self) -> f64 {
        self.built.part.solid.fit
    }
    /// Whether faces that almost touch were left apart, as drawn.
    pub fn near_misses(&self) -> bool {
        self.built.part.solid.near_misses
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
                Kind::Helix | Kind::Spline => c.spline += 1,
            }
        }
        c
    }

    /// Mass properties of the mesh.
    pub fn mass_properties(&self, density: f64) -> MassProperties {
        mass_properties(&self.mesh.positions, &self.mesh.triangles, density)
    }

    /// Volume of the mesh.
    pub fn volume(&self) -> f64 {
        self.mass_properties(1.0).volume
    }

    fn replay(&self, theta: &[f64]) -> Result<(Built, Mesh), CoreError> {
        let built = build(&self.program, theta)?;
        check(self.signature, signature(&built), "replaying a mesh")?;
        let mesh = built.part.solid.mesh_like(&self.mesh);
        let mesh = mesh.map(|m| m.shifted(&built.part.at));
        let mesh = mesh.map_err(|e| CoreError::Diff(format!("replaying a mesh: {e}")))?;
        Ok((built, mesh))
    }

    /// This mesh's positions with other parameters.
    pub fn evaluate_frozen_at(&self, theta: &[f64]) -> Result<Vec<[f64; 3]>, CoreError> {
        Ok(self.replay(theta)?.1.positions)
    }

    pub fn evaluate_frozen_normals_at(&self, theta: &[f64]) -> Result<Vec<[f64; 3]>, CoreError> {
        Ok(self.replay(theta)?.1.normals)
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
    ) -> Result<Vec<f64>, CoreError> {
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
        Ok(out)
    }

    fn measure(&self) -> Result<&Measure, CoreError> {
        let m = self.measure.get_or_init(|| {
            let part = &self.built.part;
            Ok(part.solid.measure()?.shifted(&part.at))
        });
        m.as_ref()
            .map_err(|e| CoreError::CadBuild(format!("measure: {e}")))
    }

    /// Cut the part by a plane.
    pub fn section(&self, at: &PlaneSpec, segments: usize) -> Result<Cut, CoreError> {
        let (mut frame, kinks) = plane(&self.theta, &self.built.solved, at)?;
        let part = &self.built.part;
        frame.origin = sum(&frame.origin, &part.at, -1.0);
        let cut = part.solid.section(&frame, segments);
        let cut = cut.map_err(|e| CoreError::CadBuild(format!("section: {e}")))?;
        let home = part.at.each_ref().map(|x| x.v);
        let world = |p: [f64; 3]| -> [f64; 3] { std::array::from_fn(|i| p[i] + home[i]) };
        let [cx, cy, cz] = &cut.centroid;
        let [a, b, c] = &cut.spread;
        let all = [&cut.area, cx, cy, cz, a, b, c];
        let mut values = all.map(|q| q.value);
        (0..3).for_each(|i| values[1 + i] += home[i]);
        let row = |k: usize| {
            let mut row = [0.0; CUT];
            // Where nothing is cut there is no centroid.
            let known = all.iter().enumerate().filter(|(_, q)| !q.value.is_nan());
            for (o, q) in known {
                let rate = q.gradient.get(k).copied().unwrap_or(Some(0.0));
                match rate.filter(|_| !kinks.contains(&k) && !self.built.kinks.contains(&k)) {
                    Some(r) => row[o] = r,
                    None if part.solid.kinks.iter().any(|q| q.parameter == k) => {
                        return Err(self.no_rate(k))
                    }
                    None => {
                        let why = "the plane runs along an edge or touches a wall, \
                                   or an expression has a corner here";
                        return Err(CoreError::Diff(format!(
                            "a section has no derivative in {}, because {why}",
                            self.name(k)
                        )));
                    }
                }
            }
            for i in 0..3 {
                row[1 + i] += part.at[i].d.get(k).copied().unwrap_or(0.0);
            }
            Ok(row)
        };
        let lines = cut.loops.iter();
        Ok(Cut {
            values,
            rates: (0..self.theta.len()).map(row).collect(),
            loops: lines
                .map(|l| l.iter().map(|p| world(*p)).collect())
                .collect(),
            frame: [world(cut.origin), cut.x, cut.y, cut.normal],
        })
    }

    /// Exact volume and first moments.
    pub fn plate_moments(&self) -> Result<[f64; 4], CoreError> {
        let m = self.measure()?;
        let v = m.volume.value;
        let [x, y, z] = [0, 1, 2].map(|i| v * m.centroid[i].value);
        Ok([v, x, y, z])
    }

    pub fn plate_moments_jacobian(&self) -> Result<Vec<Vec<f64>>, CoreError> {
        self.integral_jacobian(&[0, 2, 3, 4])
    }

    /// Exact inertia about the centroid: xx, yy, zz, xy, xz, yz.
    pub fn plate_inertia(&self) -> Result<[f64; 6], CoreError> {
        Ok(inertia(self.measure()?.spread.each_ref().map(|q| q.value)))
    }

    pub fn plate_inertia_jacobian(&self) -> Result<Vec<Vec<f64>>, CoreError> {
        self.integral_jacobian(&[5, 6, 7, 8, 9, 10])
    }

    pub fn plate_inertia_pullback(&self, weights: [f64; 6]) -> Result<Vec<f64>, CoreError> {
        if !weights.iter().all(|x| x.is_finite()) {
            return Err(CoreError::NonFiniteValue("inertia load".into()));
        }
        let sum = |r: Vec<f64>| r.iter().zip(&weights).map(|(a, b)| a * b).sum();
        Ok(self
            .plate_inertia_jacobian()?
            .into_iter()
            .map(sum)
            .collect())
    }

    /// Volume, area, first moments, then inertia about the centroid.
    pub fn integrals(&self) -> Result<Row, CoreError> {
        let m = self.measure()?;
        let [v, x, y, z] = self.plate_moments()?;
        let i = self.plate_inertia()?;
        let head = [v, m.area.value, x, y, z];
        Ok(std::array::from_fn(
            |o| {
                if o < 5 {
                    head[o]
                } else {
                    i[o - 5]
                }
            },
        ))
    }

    /// The rate of each of the `integrals` while each parameter shrinks, and
    /// while it grows. Both are its derivative where it has one. `None` where
    /// there is no such rate, or the core cannot tell.
    pub fn integral_sides(&self) -> Result<Vec<[Slopes; 2]>, CoreError> {
        let m = self.measure()?;
        let all = outputs(m);
        let used = self.program.used_params();
        let row = |k: usize, side: usize| {
            if !used.contains(&k) {
                return [Some(0.0); INTEGRALS];
            }
            if self.built.kinks.contains(&k) {
                return [None; INTEGRALS];
            }
            let rate = |q: &Quantity| q.sides.get(k).map_or(Some(0.0), |s| s[side]);
            chained(m, all.map(rate))
        };
        Ok((0..self.theta.len())
            .map(|k| [row(k, 0), row(k, 1)])
            .collect())
    }

    /// One row per parameter of the derivatives of these `integrals`. Refused
    /// where one has none.
    pub fn integral_jacobian(&self, wanted: &[usize]) -> Result<Vec<Vec<f64>>, CoreError> {
        let one = |k: usize, [down, up]: &[Slopes; 2], o: usize| match (down[o], up[o]) {
            (Some(a), Some(b)) if a == b => Ok(a),
            _ => Err(self.no_rate(k)),
        };
        let sides = self.integral_sides()?;
        let row = |(k, s)| wanted.iter().map(|&o| one(k, s, o)).collect();
        sides.iter().enumerate().map(row).collect()
    }

    /// How fast each of the `integrals` starts to change when all parameters
    /// move at once at the rates `way`. Where faces line up this differs from
    /// the sum of what each does alone.
    pub fn integral_slope(&self, way: &[f64]) -> Result<Slopes, CoreError> {
        if way.len() != self.theta.len() {
            return Err(CoreError::ParamCountMismatch {
                expected: self.theta.len(),
                got: way.len(),
            });
        }
        if !way.iter().all(|w| w.is_finite()) {
            return Err(CoreError::NonFiniteValue("direction".into()));
        }
        if self.built.kinks.iter().any(|&k| way[k] != 0.0) {
            return Ok([None; INTEGRALS]);
        }
        let part = &self.built.part;
        let mut slope = part
            .solid
            .slope(way)
            .map_err(|e| CoreError::CadBuild(format!("measure: {e}")))?;
        for (s, x) in slope[2..5].iter_mut().zip(&part.at) {
            let drift: f64 = x.d.iter().zip(way).map(|(d, w)| d * w).sum();
            *s = s.map(|s| s + drift);
        }
        Ok(chained(self.measure()?, slope))
    }

    /// The nearest change of shape when each parameter shrinks or grows alone,
    /// as far as faces of this part come together or edges run out. Distances
    /// are estimated from rates here. `located` looks for the exact place by
    /// building the part on the way.
    pub fn shape_changes(&self, located: bool) -> Result<Vec<ShapeChange>, CoreError> {
        let solid = &self.built.part.solid;
        let gaps = self.gaps()?;
        let mut out = Vec::new();
        for &k in self.program.used_params() {
            if let Some(q) = solid.kinks.iter().find(|q| q.parameter == k) {
                out.push(ShapeChange {
                    parameter: k,
                    by: 0.0,
                    between: q.between.clone(),
                });
                continue;
            }
            for way in [-1.0, 1.0] {
                let Some(mut next) = nearest(&gaps, k, way) else {
                    continue;
                };
                if located {
                    match self.locate_change(next) {
                        Some(found) => next = found,
                        None => continue,
                    }
                }
                out.push(next);
            }
        }
        Ok(out)
    }

    /// Finds and describes faces and edges.
    pub fn picker(&self) -> Result<Picker<'_>, CoreError> {
        let theta = At {
            params: &self.theta,
            solved: &self.built.solved.values,
        };
        self.built.part.picker(theta, &self.built.names)
    }

    fn gaps(&self) -> Result<Vec<Gap>, CoreError> {
        let gaps = self.built.part.solid.gaps();
        gaps.map_err(|e| CoreError::CadBuild(format!("gaps: {e}")))
    }

    /// Close in on a change of shape. `None` if the shape stays the same as far
    /// as the search goes.
    fn locate_change(&self, first: ShapeChange) -> Option<ShapeChange> {
        let (k, way) = (first.parameter, first.by.signum());
        let unit = self.built.part.solid.bounds.diagonal();
        // The part at a distance, unless its shape is another or it cannot be
        // built, as when two faces almost touch.
        let same = |x: f64| {
            let mut theta = self.theta.clone();
            theta[k] += way * x;
            let there = build(&self.program, &theta).ok()?;
            (signature(&there) == self.signature).then_some(there)
        };
        let (mut near, mut far) = (0.0, f64::INFINITY);
        let (mut goal, mut between) = (first.by.abs(), first.between);
        for _ in 0..30 {
            // Look again from most of the way there.
            let x = near + 0.9 * (goal.min(far) - near);
            let Some(there) = same(x) else {
                far = x;
                goal = goal.min(x);
                if far - near < 1e-6 * unit {
                    break;
                }
                continue;
            };
            near = x;
            let gaps = there.part.solid.gaps().ok()?;
            let next = nearest(&gaps, k, way)?;
            let moved = near + next.by.abs() - goal;
            goal = near + next.by.abs();
            between = next.between;
            if moved.abs() < 1e-9 * unit || goal - near < 1e-6 * unit {
                let past = goal + 1e-4 * unit;
                if same(past).is_none() {
                    break;
                }
                // It passed without a change, so look for the one after it.
                near = past;
            }
        }
        Some(ShapeChange {
            parameter: k,
            by: way * goal,
            between,
        })
    }

    pub fn export_step_bytes(&self) -> Result<Vec<u8>, CoreError> {
        step(&self.built.part)
    }
}

/// Where moving one parameter alone changes which faces and edges a part has.
#[derive(Debug, Clone, PartialEq)]
pub struct ShapeChange {
    pub parameter: usize,
    /// How far the parameter can move until then, with its sign. Zero if any
    /// move changes the shape.
    pub by: f64,
    /// The faces that meet there.
    pub between: [String; 2],
}

/// The gap that a parameter closes first when it moves one way.
fn nearest(gaps: &[Gap], k: usize, way: f64) -> Option<ShapeChange> {
    let left = gaps.iter().filter_map(|g| {
        let rate = way * g.rates.get(k)?;
        // Slower than this is rounding.
        (rate < -1e-9).then(|| (g.size / -rate, g))
    });
    let (by, gap) = left.min_by(|a, b| a.0.total_cmp(&b.0))?;
    Some(ShapeChange {
        parameter: k,
        by: way * by,
        between: gap.between.clone(),
    })
}

/// How many quantities `integrals` has.
pub const INTEGRALS: usize = 11;
pub type Row = [f64; INTEGRALS];
pub type Slopes = [Option<f64>; INTEGRALS];

/// The kernel's quantities: volume, area, centroid and second moments.
fn outputs(m: &Measure) -> [&Quantity; INTEGRALS] {
    let [x, y, z] = &m.centroid;
    let [a, b, c, d, e, f] = &m.spread;
    [&m.volume, &m.area, x, y, z, a, b, c, d, e, f]
}

/// Rates of the `integrals` from rates of the kernel's quantities.
fn chained(m: &Measure, r: Slopes) -> Slopes {
    let moment = |i: usize| Some(m.volume.value * r[2 + i]? + r[0]? * m.centroid[i].value);
    let spread: Option<Vec<f64>> = r[5..].iter().copied().collect();
    let turned = spread.map(|s| inertia(std::array::from_fn(|i| s[i])));
    std::array::from_fn(|o| match o {
        0 | 1 => r[o],
        2..=4 => moment(o - 2),
        _ => turned.map(|t| t[o - 5]),
    })
}

/// Inertia from second moments given as xx, yy, zz, xy, xz, yz.
fn inertia(s: [f64; 6]) -> [f64; 6] {
    [s[1] + s[2], s[0] + s[2], s[0] + s[1], -s[3], -s[4], -s[5]]
}

fn signature(built: &Built) -> TopoSig {
    let s = &built.part.solid;
    TopoSig {
        vertices: s.vertices.len(),
        edges: s.edges.len(),
        faces: s.faces.len(),
        loops: s.faces.iter().map(|f| f.loops.len()).sum(),
        connectivity_hash: s.signature(),
    }
}

fn check(expected: TopoSig, actual: TopoSig, context: &str) -> Result<(), CoreError> {
    if expected == actual {
        return Ok(());
    }
    Err(CoreError::TopologyChanged {
        expected,
        actual,
        context: context.into(),
    })
}
