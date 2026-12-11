use std::sync::Arc;
use std::time::Instant;

use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use vcad_kernel::Solid;
use vcad_kernel_diff::{
    evaluate_with_pullback, evaluate_with_sensitivity, mesh_volume, synthesize_seeding,
    ParamSeeding,
};
use vcad_kernel_geom::SurfaceKind;
use vcad_kernel_math::Vec3;
use vcad_kernel_primitives::BRepSolid;
use vcad_kernel_tessellate::frozen::{capture_plan, evaluate_plan, topology_signature, FrozenPlan};
use vcad_kernel_tessellate::TessellationParams;

use crate::error::{CoreError, TopoSig};
use crate::program::Program;

/// Count of each geometric surface kind present in a captured B-rep.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct SurfaceCensus {
    pub plane: usize,
    pub cylinder: usize,
    pub sphere: usize,
    pub cone: usize,
    pub torus: usize,
    pub bilinear: usize,
    pub bspline: usize,
}

impl SurfaceCensus {
    pub fn from_brep(brep: &BRepSolid) -> Self {
        let mut c = Self::default();
        for s in &brep.geometry.surfaces {
            match s.surface_type() {
                SurfaceKind::Plane => c.plane += 1,
                SurfaceKind::Cylinder => c.cylinder += 1,
                SurfaceKind::Sphere => c.sphere += 1,
                SurfaceKind::Cone => c.cone += 1,
                SurfaceKind::Torus => c.torus += 1,
                SurfaceKind::Bilinear => c.bilinear += 1,
                SurfaceKind::BSpline => c.bspline += 1,
            }
        }
        c
    }

    /// True if every surface in the B-rep belongs to the analytic quadric/torus family
    /// supported by `vcad-kernel-diff` seeding synthesis + implicit constraints.
    pub fn all_analytic(&self) -> bool {
        self.bilinear == 0 && self.bspline == 0
    }
}

/// Timing breakdown (milliseconds) for a forward capture or backward VJP pass.
#[derive(Debug, Clone, Copy, Default, Serialize, Deserialize)]
pub struct BackwardTiming {
    pub pullback_ms: f64,
    pub synthesis_ms: f64,
    pub contract_ms: f64,
    pub total_ms: f64,
}

/// A frozen-topology B-rep capture at a concrete parameter vector `theta`.
///
/// Holds the exact capture-time `BRepSolid` and `FrozenPlan` so that PyTorch's
/// `backward()` can run a single reverse-mode pullback (`evaluate_with_pullback`)
/// followed by per-parameter seeding synthesis and contraction without ever
/// permuting geometry-store indices.
pub struct Capture {
    program: Arc<Program>,
    theta: Vec<f64>,
    base_solids: Vec<Solid>,
    canonical: BRepSolid,
    plan: FrozenPlan,
    positions: Vec<[f64; 3]>,
    triangles: Vec<[u32; 3]>,
    signature: TopoSig,
    census: SurfaceCensus,
    build_ms: f64,
    capture_ms: f64,
}

impl Capture {
    pub fn new(
        program: Arc<Program>,
        theta: Vec<f64>,
        circle_segments: u32,
        height_segments: u32,
        expected_signature: Option<TopoSig>,
    ) -> Result<Self, CoreError> {
        let t0 = Instant::now();
        let base_solids = program.build_all_solids(&theta)?;
        let out_solid = &base_solids[program.spec().output];
        if let Some(why) = out_solid.why_not_brep() {
            return Err(CoreError::DegradedToMesh(why));
        }
        let canonical = out_solid
            .as_brep()
            .cloned()
            .ok_or_else(|| CoreError::DegradedToMesh("solid has no B-rep payload".into()))?;
        let build_ms = t0.elapsed().as_secs_f64() * 1e3;

        let sig: TopoSig = topology_signature(&canonical).into();
        if let Some(expected) = expected_signature {
            if sig != expected {
                return Err(CoreError::TopologyChanged {
                    expected,
                    actual: sig,
                    context: "forward capture against expected signature".into(),
                });
            }
        }

        let t1 = Instant::now();
        let tess = TessellationParams {
            circle_segments: circle_segments.max(3),
            height_segments: height_segments.max(1),
            ..Default::default()
        };
        let plan = capture_plan(&canonical, &tess)
            .map_err(|e| CoreError::from_diff(e.into(), "capture_plan"))?;
        let seam0 = evaluate_with_sensitivity(&canonical, &plan, &ParamSeeding::new())
            .map_err(|e| CoreError::from_diff(e, "evaluate_with_sensitivity (primal)"))?;
        let capture_ms = t1.elapsed().as_secs_f64() * 1e3;

        let positions: Vec<[f64; 3]> = seam0.positions.iter().map(|p| [p.x, p.y, p.z]).collect();
        let triangles = seam0.triangles;
        let census = SurfaceCensus::from_brep(&canonical);

        Ok(Self {
            program,
            theta,
            base_solids,
            canonical,
            plan,
            positions,
            triangles,
            signature: sig,
            census,
            build_ms,
            capture_ms,
        })
    }

    pub fn theta(&self) -> &[f64] {
        &self.theta
    }

    pub fn positions(&self) -> &[[f64; 3]] {
        &self.positions
    }

    pub fn triangles(&self) -> &[[u32; 3]] {
        &self.triangles
    }

    pub fn signature(&self) -> TopoSig {
        self.signature
    }

    pub fn census(&self) -> SurfaceCensus {
        self.census
    }

    pub fn build_ms(&self) -> f64 {
        self.build_ms
    }

    pub fn capture_ms(&self) -> f64 {
        self.capture_ms
    }

    pub fn volume(&self) -> f64 {
        let pts: Vec<vcad_kernel_math::Point3> = self
            .positions
            .iter()
            .map(|p| vcad_kernel_math::Point3::new(p[0], p[1], p[2]))
            .collect();
        mesh_volume(&pts, &self.triangles)
    }

    /// Mass properties of the captured solid's frozen mesh via the kernel's
    /// divergence-theorem integrator (`vcad_kernel_diff::mass_properties`).
    ///
    /// `density` is in mass per cubic model unit (e.g. kg/mm^3 for mm models).
    /// Returns `(volume, mass, centroid, inertia_about_centroid)`.
    pub fn mass_properties(&self, density: f64) -> (f64, f64, [f64; 3], [[f64; 3]; 3]) {
        let pts: Vec<vcad_kernel_math::Point3> = self
            .positions
            .iter()
            .map(|p| vcad_kernel_math::Point3::new(p[0], p[1], p[2]))
            .collect();
        let mp = vcad_kernel_diff::mass_properties(&pts, &self.triangles, density);
        (
            mp.volume,
            mp.mass,
            [mp.centroid.x, mp.centroid.y, mp.centroid.z],
            mp.inertia_centroid,
        )
    }

    /// Evaluate a perturbed `theta` under this capture's frozen plan (same-plan FD oracle).
    pub fn evaluate_frozen_at(&self, theta: &[f64]) -> Result<Vec<[f64; 3]>, CoreError> {
        let brep = self.program.build_brep(theta)?;
        let mesh = evaluate_plan(&brep, &self.plan)
            .map_err(|e| CoreError::from_diff(e.into(), "evaluate_plan"))?;
        Ok(mesh.positions.iter().map(|p| [p.x, p.y, p.z]).collect())
    }

    /// Synthesize the surface seeding for parameter `k` using fail-closed pre-built
    /// incremental `±h` probes and the canonical capture-time B-rep.
    fn synthesize_param(&self, k: usize, probe_h: f64) -> Result<ParamSeeding, CoreError> {
        let mut theta_plus = self.theta.clone();
        theta_plus[k] += probe_h;
        let mut theta_minus = self.theta.clone();
        theta_minus[k] -= probe_h;

        // Run +h and -h incremental probes in parallel via rayon::join.
        let (plus_res, minus_res) = rayon::join(
            || {
                self.program
                    .build_brep_incremental(&theta_plus, k, &self.base_solids)
            },
            || {
                self.program
                    .build_brep_incremental(&theta_minus, k, &self.base_solids)
            },
        );
        let plus = plus_res?;
        let minus = minus_res?;

        let base_bits = self.theta[k].to_bits();
        let base_val = self.theta[k];
        let probe = |t: &[f64]| -> BRepSolid {
            if t[k].to_bits() == base_bits {
                self.canonical.clone()
            } else if t[k] > base_val {
                plus.clone()
            } else {
                minus.clone()
            }
        };

        synthesize_seeding(&probe, &self.theta, k, probe_h)
            .map_err(|e| CoreError::from_diff(e, format!("synthesize_seeding param[{k}]")))
    }

    /// Compute exact reverse-mode parameter gradients `dL/dtheta` from per-vertex
    /// cotangents `dL/dx` (`grad_vertices`, length == `positions().len()`).
    pub fn backward(
        &self,
        grad_vertices: &[[f64; 3]],
        probe_h: f64,
    ) -> Result<(Vec<f64>, BackwardTiming), CoreError> {
        if grad_vertices.len() != self.positions.len() {
            return Err(CoreError::GradientLengthMismatch {
                expected: self.positions.len(),
                got: grad_vertices.len(),
            });
        }
        if !probe_h.is_finite() || probe_h <= 0.0 {
            return Err(CoreError::InvalidSpec(format!(
                "probe_h must be positive and finite, got {probe_h}"
            )));
        }

        let t_total = Instant::now();
        let mesh_grad: Vec<Vec3> = grad_vertices
            .iter()
            .map(|g| Vec3::new(g[0], g[1], g[2]))
            .collect();

        // 1. Single reverse-mode pullback through the frozen seam: O(N_nodes), independent of K.
        let t_pb = Instant::now();
        let cots = evaluate_with_pullback(&self.canonical, &self.plan, &mesh_grad)
            .map_err(|e| CoreError::from_diff(e, "evaluate_with_pullback"))?;
        let pullback_ms = t_pb.elapsed().as_secs_f64() * 1e3;

        // 2. Synthesize parameter-to-surface seedings in parallel across used parameters.
        let t_syn = Instant::now();
        let used: Vec<usize> = self.program.used_params().iter().copied().collect();
        let seedings: Vec<(usize, ParamSeeding)> = used
            .into_par_iter()
            .map(|k| Ok((k, self.synthesize_param(k, probe_h)?)))
            .collect::<Result<Vec<_>, CoreError>>()?;
        let synthesis_ms = t_syn.elapsed().as_secs_f64() * 1e3;

        // 3. Contract per-surface cotangents against each parameter's seeding.
        let t_con = Instant::now();
        let mut grad_theta = vec![0.0_f64; self.theta.len()];
        for (k, seeding) in &seedings {
            grad_theta[*k] = cots.contract(seeding);
        }
        let contract_ms = t_con.elapsed().as_secs_f64() * 1e3;
        let total_ms = t_total.elapsed().as_secs_f64() * 1e3;

        Ok((
            grad_theta,
            BackwardTiming {
                pullback_ms,
                synthesis_ms,
                contract_ms,
                total_ms,
            },
        ))
    }

    /// Compute forward-mode per-vertex velocities `dx/dtheta_k` (for diagnostics / gradchecks).
    pub fn forward_velocities(
        &self,
        param_idx: usize,
        probe_h: f64,
    ) -> Result<Vec<[f64; 3]>, CoreError> {
        if param_idx >= self.theta.len() {
            return Err(CoreError::ParamIndexOutOfBounds {
                index: param_idx,
                len: self.theta.len(),
            });
        }
        if !self.program.used_params().contains(&param_idx) {
            return Ok(vec![[0.0, 0.0, 0.0]; self.positions.len()]);
        }
        let seeding = self.synthesize_param(param_idx, probe_h)?;
        let seam = evaluate_with_sensitivity(&self.canonical, &self.plan, &seeding)
            .map_err(|e| CoreError::from_diff(e, format!("forward_velocities param[{param_idx}]")))?;
        Ok(seam.velocities.iter().map(|v| [v.x, v.y, v.z]).collect())
    }

    /// Export the exact captured B-rep solid to an ISO 10303-21 STEP buffer.
    pub fn export_step_bytes(&self) -> Result<Vec<u8>, CoreError> {
        let solid = Solid::from_brep(self.canonical.clone());
        solid
            .to_step_buffer()
            .map_err(|e| CoreError::StepExport(e.to_string()))
    }
}
