//! A program's solid and mesh at one parameter vector.

use std::sync::{Arc, OnceLock};
use std::time::Instant;

use serde::{Deserialize, Serialize};
use solidgrad_kernel::{self as kernel, Kind, Measure, Mesh, Quantity};

use crate::error::{CoreError, TopoSig};
use crate::evaluate::{build, Built, Part};
use crate::mass::{mass_properties, MassProperties};
use crate::program::Program;
use crate::query::MeshQuery;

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
    /// How many parameters the program uses.
    pub fn used_params(&self) -> usize {
        self.program.used_params().len()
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
                Kind::Helix | Kind::Spline => c.spline += 1,
            }
        }
        c
    }

    /// `None` if a triangle has no area.
    pub fn distance_query(&self) -> Option<MeshQuery> {
        MeshQuery::new(&self.mesh.positions, &self.mesh.triangles)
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

    pub fn export_step_bytes(&self) -> Result<Vec<u8>, CoreError> {
        step(&self.built.part)
    }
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
