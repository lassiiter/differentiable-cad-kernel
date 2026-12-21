pub(crate) mod inertia_frame;
mod slot_replay;

use std::panic::{catch_unwind, AssertUnwindSafe};
use std::sync::{Arc, Mutex};
use std::time::Instant;

use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use solidgrad::solidgrad_booleans::history::{SlotHistory, SlotRecord};
use solidgrad::Solid;
use solidgrad_diff::{
    evaluate_corner_normals, evaluate_corner_normals_at, evaluate_with_normals_pullback,
    evaluate_with_pullback, evaluate_with_sensitivity, mesh_volume, prepare_synthesis,
    synthesize_from_builds, DiffError, ParamSeeding, PreparedSynthesis,
};
use solidgrad_geom::SurfaceKind;
use solidgrad_math::Vec3;
use solidgrad_brep::BRepSolid;
use solidgrad_tessellate::frozen::{capture_plan, evaluate_plan, topology_signature, FrozenPlan};
use solidgrad_tessellate::TessellationParams;

use crate::error::{CoreError, TopoSig};
use crate::program::history::slot_motion_issue;
use crate::program::{panic_message, Program};
use crate::seed::{synthesize_single_with_probe_policy, synthesize_with_probe_policy, SeedingStats};

// A transverse notch needs certified support motion. Preserve the
// existing mesh probe policy on the other construction families.
fn mesh_probe(slot: Option<(usize, &SlotHistory)>, h: f64) -> Option<f64> {
    (!slot.is_some_and(|(_, record)| !record.trims().is_empty())).then_some(h)
}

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
    /// supported by `solidgrad-diff` seeding synthesis + implicit constraints.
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

use self::inertia_frame::InertiaFrame;

/// A frozen-topology B-rep capture at a concrete parameter vector `theta`.
///
/// Holds the exact capture-time `BRepSolid` and `FrozenPlan` so that PyTorch's
/// `backward()` can run a single reverse-mode pullback (`evaluate_with_pullback`)
/// followed by per-parameter seeding synthesis and contraction without ever
/// permuting geometry-store indices.
pub struct Capture {
    program: Arc<Program>,
    theta: Vec<f64>,
    tessellation_segments: (u32, u32),
    /// Intermediate DAG solids retained only when gradients may be requested
    /// (`None` for no-grad inference captures, saving RAM).
    base_solids: Option<Vec<Solid>>,
    bore_restrictions: Vec<crate::program::rim_motion::BoreRestriction>,
    slot: Option<(usize, SlotRecord)>,
    inertia_frame: InertiaFrame,
    inertia_graph: std::sync::OnceLock<Option<Box<crate::program::inertia::Graph>>>,
    trimmed_plate: Option<crate::seed::plate::trimmed::Trim>,
    canonical: BRepSolid,
    plan: FrozenPlan,
    positions: Vec<[f64; 3]>,
    triangles: Vec<[u32; 3]>,
    corner_normals: Vec<[f64; 3]>,
    attr_triangles: Vec<[u32; 3]>,
    triangle_faces: Vec<u32>,
    signature: TopoSig,
    census: SurfaceCensus,
    build_ms: f64,
    capture_ms: f64,
    /// Lazily cached per-parameter seedings keyed by `probe_h.to_bits()` so
    /// `retain_graph=True` multi-backward passes reuse seedings in O(1).
    seeding_cache: Mutex<Option<(u64, Vec<(usize, ParamSeeding)>)>>,
}

impl Capture {
    pub fn new(
        program: Arc<Program>,
        theta: Vec<f64>,
        circle_segments: u32,
        height_segments: u32,
        expected_signature: Option<TopoSig>,
    ) -> Result<Self, CoreError> {
        Self::new_with_options(
            program,
            theta,
            circle_segments,
            height_segments,
            expected_signature,
            true,
        )
    }

    pub fn new_with_options(
        program: Arc<Program>,
        theta: Vec<f64>,
        circle_segments: u32,
        height_segments: u32,
        expected_signature: Option<TopoSig>,
        retain_for_grad: bool,
    ) -> Result<Self, CoreError> {
        let t0 = Instant::now();
        let build = program.build_for_capture(&theta, retain_for_grad)?;
        let base_solids = build.solids;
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
        let mut plan = match catch_unwind(AssertUnwindSafe(|| capture_plan(&canonical, &tess))) {
            Ok(res) => res.map_err(|e| CoreError::from_diff(e.into(), "capture_plan"))?,
            Err(payload) => return Err(CoreError::KernelPanic(panic_message(payload))),
        };
        plan.line_prism = crate::seed::extrude::line_prism(&program, program.spec().output);
        let normals_vec = match catch_unwind(AssertUnwindSafe(|| {
            evaluate_corner_normals(&canonical, &plan)
        })) {
            Ok(res) => res.map_err(|e| CoreError::from_diff(e, "evaluate_corner_normals"))?,
            Err(payload) => return Err(CoreError::KernelPanic(panic_message(payload))),
        };
        let capture_ms = t1.elapsed().as_secs_f64() * 1e3;

        // `plan.base_positions` already holds exact f64 primal positions
        // (topology vertices, exact surface.evaluate(uv), and Newton-refined
        // boundary points), so we skip a redundant zero-seed seam pass.
        let positions: Vec<[f64; 3]> = plan
            .base_positions
            .iter()
            .map(|p| [p.x, p.y, p.z])
            .collect();
        let triangles = plan.triangles.clone();
        let corner_normals: Vec<[f64; 3]> = normals_vec.iter().map(|n| [n.x, n.y, n.z]).collect();
        let attr_triangles = plan.attr_triangles.clone();
        let triangle_faces = plan.triangle_faces.clone();
        let census = SurfaceCensus::from_brep(&canonical);

        let trimmed_plate = crate::seed::plate::trimmed::classify(&program, &base_solids, &canonical);
        let inertia_frame = InertiaFrame::select(
            &program,
            &theta,
            &base_solids,
            &canonical,
            build.slot.as_ref(),
            &triangles,
            trimmed_plate,
            retain_for_grad,
        );
        let slot = build.slot.filter(|(_, h)| {
            retain_for_grad || slot_motion_issue(h.as_ref().map_err(|e| *e)).is_some()
        });
        Ok(Self {
            trimmed_plate,
            bore_restrictions: build.bore_restrictions,
            slot,
            inertia_frame,
            inertia_graph: Default::default(),
            program,
            theta,
            tessellation_segments: (tess.circle_segments, tess.height_segments),
            base_solids: retain_for_grad.then_some(base_solids),
            canonical,
            plan,
            positions,
            triangles,
            corner_normals,
            attr_triangles,
            triangle_faces,
            signature: sig,
            census,
            build_ms,
            capture_ms,
            seeding_cache: Mutex::new(None),
        })
    }

    /// Check known through-cut seam restrictions before requesting all
    /// mesh partials. Other motion checks still run during differentiation.
    pub fn check_bore_seam_motion(&self) -> Result<(), CoreError> {
        for restriction in &self.bore_restrictions {
            restriction.check(None)?;
        }
        Ok(())
    }

    /// Check all known restrictions before using a mesh loss, including
    /// constraints that a zero or canceling cotangent could conceal.
    pub fn check_mesh_motion(&self) -> Result<(), CoreError> {
        self.check_bore_seam_motion()?;
        self.check_slot_motion(None)
    }

    // The affected cut has no two-sided sampling correspondence. Be
    // conservative about every input to it. A pose applied only after
    // the difference still has an independent directional derivative.
    fn slot_restriction(&self) -> Option<(usize, &'static str)> {
        let (cut, record) = self.slot.as_ref()?;
        let reason = slot_motion_issue(record.as_ref().map_err(|e| *e))?;
        Some((*cut, reason))
    }

    fn check_slot_motion(&self, param: Option<usize>) -> Result<(), CoreError> {
        let Some((cut, reason)) = self.slot_restriction() else {
            return Ok(());
        };
        let depends = |k| self.program.node_depends_on(cut, k);
        let affected = match param {
            Some(k) => depends(k),
            None => self.program.used_params().iter().copied().any(depends),
        };
        if affected {
            return Err(CoreError::Diff(format!("{reason} at difference {cut}, cannot differentiate this mesh")));
        }
        Ok(())
    }

    /// Compare the ordered mesh connectivity of two evaluations of one program.
    ///
    /// Parameters, positions and normal values may differ. Matching indices
    /// alone cannot certify material correspondence or permit handle reuse.
    /// Use [Self::validate_reuse] before reusing a capture for a forward pass.
    pub fn same_mesh_layout(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.program, &other.program)
            && self.tessellation_segments == other.tessellation_segments
            && self.signature == other.signature
            && self.positions.len() == other.positions.len()
            && self.corner_normals.len() == other.corner_normals.len()
            && self.triangles == other.triangles
            && self.attr_triangles == other.attr_triangles
            && self.triangle_faces == other.triangle_faces
    }

    /// Check that a handle represents the requested forward evaluation.
    pub fn validate_reuse(
        &self,
        program: &Arc<Program>,
        theta: &[f64],
        tessellation_segments: (u32, u32),
        expected_signature: Option<TopoSig>,
        retain_for_grad: bool,
    ) -> Result<(), CoreError> {
        if !Arc::ptr_eq(&self.program, program) {
            return Err(CoreError::InvalidSpec(
                "capture belongs to a different program".into(),
            ));
        }
        if theta.len() != self.theta.len()
            || theta
                .iter()
                .zip(&self.theta)
                .any(|(a, b)| a.to_bits() != b.to_bits())
        {
            return Err(CoreError::InvalidSpec(
                "capture theta differs from requested theta".into(),
            ));
        }
        let (circle, height) = tessellation_segments;
        if self.tessellation_segments != (circle.max(3), height.max(1)) {
            return Err(CoreError::InvalidSpec(
                "capture tessellation differs from requested tessellation".into(),
            ));
        }
        if let Some(expected) = expected_signature {
            if self.signature != expected {
                return Err(CoreError::TopologyChanged {
                    expected,
                    actual: self.signature,
                    context: "reused capture against expected signature".into(),
                });
            }
        }
        if retain_for_grad && self.base_solids.is_none() {
            return Err(CoreError::InvalidSpec(
                "capture was created without gradient state".into(),
            ));
        }
        Ok(())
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

    pub fn corner_normals(&self) -> &[[f64; 3]] {
        &self.corner_normals
    }

    pub fn attr_triangles(&self) -> &[[u32; 3]] {
        &self.attr_triangles
    }

    pub fn triangle_faces(&self) -> &[u32] {
        &self.triangle_faces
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

    /// A world-space point query on this capture's exact f64 mesh samples.
    pub fn distance_query(&self) -> Option<solidgrad_tessellate::FrozenQuery> {
        let positions = self.positions.iter()
            .map(|p| solidgrad_math::Point3::new(p[0], p[1], p[2]))
            .collect();
        solidgrad_tessellate::FrozenQuery::new(&solidgrad_tessellate::frozen::FrozenMesh {
            positions,
            triangles: self.triangles.clone(),
        })
    }

    pub fn volume(&self) -> f64 {
        let pts: Vec<solidgrad_math::Point3> = self
            .positions
            .iter()
            .map(|p| solidgrad_math::Point3::new(p[0], p[1], p[2]))
            .collect();
        mesh_volume(&pts, &self.triangles)
    }

    /// Mass properties of the captured solid's frozen mesh via the kernel's
    /// divergence-theorem integrator (`solidgrad_diff::mass_properties`).
    ///
    /// `density` is in mass per cubic model unit (e.g. kg/mm^3 for mm models).
    /// Returns `(volume, mass, centroid, inertia_about_centroid)`.
    pub fn mass_properties(&self, density: f64) -> (f64, f64, [f64; 3], [[f64; 3]; 3]) {
        let pts: Vec<solidgrad_math::Point3> = self
            .positions
            .iter()
            .map(|p| solidgrad_math::Point3::new(p[0], p[1], p[2]))
            .collect();
        let mp = solidgrad_diff::mass_properties(&pts, &self.triangles, density);
        (
            mp.volume,
            mp.mass,
            [mp.centroid.x, mp.centroid.y, mp.centroid.z],
            mp.inertia_centroid,
        )
    }

    // Rebuild exactly once. Only recorded transverse cuts can recover
    // a distance refusal using a checked material correspondence.
    fn frozen_output(&self, theta: &[f64], normals: bool) -> Result<Vec<[f64; 3]>, CoreError> {
        use solidgrad_tessellate::frozen::FrozenError;
        let recorded = self.base_solids.is_some()
            && matches!(&self.slot, Some((_, Ok(h))) if !h.trims().is_empty());
        let slot = crate::seed::plate::trimmed::slot_candidate(&self.program);
        let (solid, rails) = if let Some(cut) = slot {
            let build = self.program.build_with_history(theta)?;
            // An event can have the very same connectivity as one of
            // its neighbors. Check both directions before evaluating it.
            let issue = self.slot_restriction().map(|(_, reason)| reason)
                .or_else(|| slot_motion_issue(build.slot(cut)));
            if let Some(reason) = issue {
                if self.theta.iter().zip(theta).enumerate().any(|(k, (a, b))| {
                    a != b && self.program.node_depends_on(cut, k)
                }) {
                    return Err(CoreError::Diff(format!(
                        "{reason} at difference {cut}, recapture the mesh"
                    )));
                }
            }
            // Resolve scoped keys before releasing all intermediate solids.
            let rails = if recorded {
                catch_unwind(AssertUnwindSafe(|| self.edited_rails(&build)))
                    .map_err(|p| CoreError::KernelPanic(panic_message(p)))?
            } else {
                None
            };
            let solid = build.into_solids().swap_remove(self.program.spec().output);
            (solid, rails)
        } else {
            (self.program.build_solid(theta)?, None)
        };
        if let Some(why) = solid.why_not_brep() {
            return Err(CoreError::DegradedToMesh(why));
        }
        let brep = solid
            .as_brep()
            .ok_or_else(|| CoreError::DegradedToMesh("solid has no B-rep payload".into()))?;
        let result = catch_unwind(AssertUnwindSafe(|| -> Result<_, DiffError> {
            let points = match evaluate_plan(brep, &self.plan) {
                Ok(mesh) => {
                    if slot.is_some() && theta != self.theta {
                        self.check_short_slot_layout(brep)?;
                    }
                    mesh.positions
                }
                Err(FrozenError::CorrespondenceLost { .. }) if recorded => rails
                    .as_ref()
                    .and_then(|r| self.replay_slot(brep, r, theta))
                    .ok_or(FrozenError::UnsupportedFace {
                        reason: "slot rails, samples or mesh layout could not be matched, recapture the mesh",
                    })?,
                Err(e) => return Err(e.into()),
            };
            if normals {
                let values = evaluate_corner_normals_at(brep, &self.plan, &points)?;
                Ok(values.iter().map(|n| [n.x, n.y, n.z]).collect())
            } else {
                Ok(points.iter().map(|p| [p.x, p.y, p.z]).collect())
            }
        }));
        let context = if normals {
            "evaluate_frozen_normals_at"
        } else {
            "evaluate_plan"
        };
        result
            .map_err(|p| CoreError::KernelPanic(panic_message(p)))?
            .map_err(|e| CoreError::from_diff(e, context))
    }

    /// Evaluate a perturbed `theta` under this capture's frozen plan (same-plan FD oracle).
    /// Retained transverse slots can verify wider motion from their trim
    /// history. This can require a fresh tessellation to check connectivity.
    /// A successful replay does not authorize reusing this capture at new parameters.
    pub fn evaluate_frozen_at(&self, theta: &[f64]) -> Result<Vec<[f64; 3]>, CoreError> {
        self.frozen_output(theta, false)
    }

    /// Evaluate analytical corner normals at a perturbed `theta` under this
    /// capture's frozen plan (same-plan normal FD oracle).
    pub fn evaluate_frozen_normals_at(&self, theta: &[f64]) -> Result<Vec<[f64; 3]>, CoreError> {
        self.frozen_output(theta, true)
    }

    /// Synthesize the surface seeding for parameter `k` using fail-closed pre-built
    /// incremental `±h` probes and pre-prepared base synthesis state (zero `BRepSolid` clones).
    fn synthesize_param_prepared(
        &self,
        prepared: &PreparedSynthesis,
        k: usize,
        probe_h: f64,
    ) -> Result<ParamSeeding, CoreError> {
        #[cfg(feature = "architecture-trace")]
        crate::trace::OUTPUT_PROBES.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let (lo, hi, probe_h) = solidgrad_diff::probe_interval(self.theta[k], probe_h)
            .map_err(|e| CoreError::from_diff(e, format!("synthesize_seeding param[{k}]")))?;
        let mut theta_plus = self.theta.clone();
        theta_plus[k] = hi;
        let mut theta_minus = self.theta.clone();
        theta_minus[k] = lo;

        let build_side = |t: &[f64]| -> Result<BRepSolid, CoreError> {
            match &self.base_solids {
                Some(base) => self.program.build_brep_incremental(t, k, base),
                None => self.program.build_brep(t),
            }
        };

        // Run +h and -h incremental probes in parallel via rayon::join.
        let (plus_res, minus_res) =
            rayon::join(|| build_side(&theta_plus), || build_side(&theta_minus));
        let plus = plus_res?;
        let minus = minus_res?;

        let mut seeds = match catch_unwind(AssertUnwindSafe(|| {
            synthesize_from_builds(prepared, &plus, &minus, probe_h)
        })) {
            Ok(res) => res.map_err(|e| CoreError::from_diff(e, format!("synthesize_seeding param[{k}]"))),
            Err(payload) => Err(CoreError::KernelPanic(panic_message(payload))),
        }?;
        if self.plan.line_prism {
            crate::seed::extrude::restore_tangents(&self.canonical, &plus, &minus, probe_h, &mut seeds)?;
        } else {
            crate::seed::extrude::restore_arc_phase(&self.canonical, &plus, &minus, probe_h, &mut seeds)?;
        }
        Ok(seeds)
    }

    /// Compute exact reverse-mode parameter gradients `dL/dtheta` from per-vertex
    /// cotangents `dL/dx` (`grad_vertices`, length == `positions().len()`).
    pub fn backward(
        &self,
        grad_vertices: &[[f64; 3]],
        probe_h: f64,
    ) -> Result<(Vec<f64>, BackwardTiming), CoreError> {
        self.backward_with_normals(grad_vertices, None, probe_h)
    }

    /// Compute exact reverse-mode parameter gradients `dL/dtheta` from BOTH
    /// per-vertex position cotangents `dL/dx` and optional per-corner analytical
    /// normal cotangents `dL/dn` (`grad_normals`, length == `corner_normals().len()`).
    pub fn backward_with_normals(
        &self,
        grad_vertices: &[[f64; 3]],
        grad_normals: Option<&[[f64; 3]]>,
        probe_h: f64,
    ) -> Result<(Vec<f64>, BackwardTiming), CoreError> {
        if grad_vertices.len() != self.positions.len() {
            return Err(CoreError::GradientLengthMismatch {
                expected: self.positions.len(),
                got: grad_vertices.len(),
            });
        }
        if let Some(gn) = grad_normals {
            if gn.len() != self.corner_normals.len() {
                return Err(CoreError::GradientLengthMismatch {
                    expected: self.corner_normals.len(),
                    got: gn.len(),
                });
            }
        }
        if !probe_h.is_finite() || probe_h <= 0.0 {
            return Err(CoreError::InvalidSpec(format!(
                "probe_h must be positive and finite, got {probe_h}"
            )));
        }

        let t_total = Instant::now();
        let mut verts_all_zero = true;
        let mut mesh_grad: Vec<Vec3> = Vec::with_capacity(grad_vertices.len());
        for (idx, g) in grad_vertices.iter().enumerate() {
            if !g[0].is_finite() || !g[1].is_finite() || !g[2].is_finite() {
                return Err(CoreError::NonFiniteValue(format!(
                    "grad_vertices[{idx}] contains non-finite value ({}, {}, {})",
                    g[0], g[1], g[2]
                )));
            }
            if g[0] != 0.0 || g[1] != 0.0 || g[2] != 0.0 {
                verts_all_zero = false;
            }
            mesh_grad.push(Vec3::new(g[0], g[1], g[2]));
        }

        let mut normals_all_zero = true;
        let norm_grad: Option<Vec<Vec3>> = if let Some(gn) = grad_normals {
            let mut out = Vec::with_capacity(gn.len());
            for (idx, g) in gn.iter().enumerate() {
                if !g[0].is_finite() || !g[1].is_finite() || !g[2].is_finite() {
                    return Err(CoreError::NonFiniteValue(format!(
                        "grad_normals[{idx}] contains non-finite value ({}, {}, {})",
                        g[0], g[1], g[2]
                    )));
                }
                if g[0] != 0.0 || g[1] != 0.0 || g[2] != 0.0 {
                    normals_all_zero = false;
                }
                out.push(Vec3::new(g[0], g[1], g[2]));
            }
            (!normals_all_zero).then_some(out)
        } else {
            None
        };

        self.check_mesh_motion()?;
        if verts_all_zero && normals_all_zero {
            return Ok((
                vec![0.0_f64; self.theta.len()],
                BackwardTiming {
                    total_ms: t_total.elapsed().as_secs_f64() * 1e3,
                    ..Default::default()
                },
            ));
        }

        // 1. Single reverse-mode pullback through the frozen seam: O(N_nodes + N_corners).
        let t_pb = Instant::now();
        let cots = match catch_unwind(AssertUnwindSafe(|| match &norm_grad {
            Some(ng) => evaluate_with_normals_pullback(&self.canonical, &self.plan, &mesh_grad, ng),
            None => evaluate_with_pullback(&self.canonical, &self.plan, &mesh_grad),
        })) {
            Ok(res) => res.map_err(|e| CoreError::from_diff(e, "evaluate_with_pullback"))?,
            Err(payload) => return Err(CoreError::KernelPanic(panic_message(payload))),
        };
        let pullback_ms = t_pb.elapsed().as_secs_f64() * 1e3;

        // 2. Synthesize parameter-to-surface seedings in parallel via provenance-tracked
        //    analytical propagation (cached for retain_graph=True).
        let t_syn = Instant::now();
        let h_bits = probe_h.to_bits();
        let cached = self
            .seeding_cache
            .lock()
            .ok()
            .and_then(|guard| guard.as_ref().filter(|(b, _)| *b == h_bits).map(|(_, s)| s.clone()));
        let seedings: Vec<(usize, ParamSeeding)> = match cached {
            Some(s) => s,
            None => {
                let computed: Vec<(usize, ParamSeeding)> = match &self.base_solids {
                    Some(base_solids) => {
                        let slot = self.recorded_slot()?;
                        let (s, _stats) = synthesize_with_probe_policy(
                            &self.program, &self.theta, base_solids, mesh_probe(slot, probe_h), slot,
                        )?;
                        s
                    }
                    None => {
                        let prepared = match catch_unwind(AssertUnwindSafe(|| {
                            prepare_synthesis(&self.canonical)
                        })) {
                            Ok(res) => res
                                .map_err(|e| CoreError::from_diff(e, "prepare_synthesis"))?,
                            Err(payload) => {
                                return Err(CoreError::KernelPanic(panic_message(payload)))
                            }
                        };
                        let used: Vec<usize> = self.program.used_params().iter().copied().collect();
                        used.into_par_iter()
                            .map(|k| Ok((k, self.synthesize_param_prepared(&prepared, k, probe_h)?)))
                            .collect::<Result<Vec<_>, CoreError>>()?
                    }
                };
                if let Ok(mut guard) = self.seeding_cache.lock() {
                    *guard = Some((h_bits, computed.clone()));
                }
                computed
            }
        };
        let synthesis_ms = t_syn.elapsed().as_secs_f64() * 1e3;

        // 3. Contract per-surface cotangents against each parameter's seeding
        //    with dependent-row consistency verification.
        let t_con = Instant::now();
        let mut grad_theta = vec![0.0_f64; self.theta.len()];
        for (k, seeding) in &seedings {
            #[cfg(feature = "architecture-trace")]
            crate::trace::CONTRACTIONS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            grad_theta[*k] = cots
                .contract_checked(seeding)
                .map_err(|e| CoreError::from_diff(e, format!("contract_checked param[{k}]")))?;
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

    /// Continuous volume and raw first moments on a certified plate or arc section.
    pub fn plate_moments(&self) -> Result<[f64; 4], CoreError> {
        if self.trimmed_plate.is_some() && !crate::seed::plate::trimmed::closed(&self.triangles) {
            let message = match self.trimmed_plate {
                Some(crate::seed::plate::trimmed::Trim::Retained) => "plate_moments requires a closed arc intersection",
                Some(crate::seed::plate::trimmed::Trim::Prism) => "plate_moments requires a closed sketch prism",
                _ => "plate_moments requires a closed arc cut",
            };
            return Err(CoreError::InvalidSpec(message.into()));
        }
        Ok(crate::seed::plate::moments(&self.canonical, None, self.trimmed_plate)?.map(|x| x.real))
    }

    /// One row per parameter. Reject numerical seeding paths explicitly.
    pub fn plate_moments_jacobian(&self) -> Result<Vec<[f64; 4]>, CoreError> {
        let solids = self.base_solids.as_deref().ok_or_else(|| {
            CoreError::InvalidSpec("capture was created with retain_for_grad=false".into())
        })?;
        self.plate_moments()?;
        let slot = self.recorded_slot()?;
        let (seeds, stats) = synthesize_with_probe_policy(
            &self.program, &self.theta, solids, slot.is_none().then_some(1e-6), slot,
        )?;
        if stats.local_probe_steps != 0 || stats.full_fallback_params != 0 {
            return Err(CoreError::InvalidSpec("plate_moments requires analytic surface rates".into()));
        }
        let mut rows = vec![[0.; 4]; self.theta.len()];
        for (k, seed) in seeds {
            #[cfg(feature = "architecture-trace")]
            crate::trace::MOMENT_COLUMNS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            rows[k] = crate::seed::plate::moments(&self.canonical, Some(&seed), self.trimmed_plate)?.map(|x| x.dual);
        }
        Ok(rows)
    }

    fn inertia_section(&self) -> Result<Option<crate::seed::plate::trimmed::Trim>, CoreError> {
        use crate::seed::plate::trimmed::{closed, Trim};
        let kind = match self.trimmed_plate {
            Some(Trim::Prism) => Some(Trim::Prism),
            Some(Trim::Cut) if self.canonical.topology.split_arc_opening => Some(Trim::Cut),
            None if crate::seed::plate::is_certified_drilled(&self.canonical) => None,
            _ => {
                return Err(CoreError::InvalidSpec(
                    "plate_inertia requires a convex line and arc sketch prism, a certified through cut, \
                     or a certified drilled plate"
                        .into(),
                ));
            }
        };
        if kind.is_some() {
            if !closed(&self.triangles) {
                return Err(CoreError::InvalidSpec(
                    "plate_inertia requires a closed capture".into(),
                ));
            }
        } else if self
            .canonical
            .topology
            .half_edges
            .values()
            .any(|he| he.twin.is_none())
        {
            return Err(CoreError::InvalidSpec(
                "plate_inertia requires a closed B-rep capture".into(),
            ));
        }
        Ok(kind)
    }

    fn inertia_geometry(&self) -> Result<(usize, &BRepSolid), CoreError> {
        match &self.inertia_frame {
            InertiaFrame::Retained(i) => {
                let b = self
                    .base_solids
                    .as_ref()
                    .and_then(|s| s[*i].as_brep())
                    .ok_or_else(|| CoreError::DegradedToMesh("missing inertia section".into()))?;
                Ok((*i, b))
            }
            InertiaFrame::Centered(cs) => Ok((cs.node, cs.section())),
            InertiaFrame::Output | InertiaFrame::Inference(_) => {
                Ok((self.program.spec().output, &self.canonical))
            }
        }
    }

    /// Continuous centroidal inertia in world axes at unit density.
    /// Components are xx, yy, zz, xy, xz, yz. Integrate before any
    /// trailing translations. The placed mesh still guards closure.
    pub fn plate_inertia(&self) -> Result<[f64; 6], CoreError> {
        let trim = self.inertia_section()?;
        if let InertiaFrame::Inference(value) = &self.inertia_frame {
            return value.as_deref().copied().ok_or_else(|| {
                CoreError::InvalidSpec("invalid section before final translation".into())
            });
        }
        let (_, b) = self.inertia_geometry()?;
        Ok(crate::seed::plate::inertia(b, None, trim)?.map(|x| x.real))
    }

    // Other cuts can also be slot candidates, including a disjoint
    // tool. Only the paired contour certifies this transfer.
    fn recorded_slot(&self) -> Result<Option<(usize, &SlotHistory)>, CoreError> {
        if self.trimmed_plate == Some(crate::seed::plate::trimmed::Trim::Cut)
            && self.canonical.topology.split_arc_opening
        {
            return self.slot_history();
        }
        Ok(None)
    }

    fn slot_history(&self) -> Result<Option<(usize, &SlotHistory)>, CoreError> {
        Ok(match &self.slot {
            Some((node, Ok(h))) => Some((*node, h)),
            Some((node, Err(reason))) => return Err(CoreError::Diff(format!(
                "slot history unavailable at difference {node}: {reason:?}"
            ))),
            None => None,
        })
    }

    /// Weighted inertia gradient on a normal XY prism, a certified tangent
    /// slot with an in-plane tool placement, or a certified drilled and
    /// vertically rounded plate under rigid 3D poses. The graph belongs to
    /// this capture. No parameter-column fallback.
    pub fn plate_inertia_pullback(&self, weights: [f64; 6]) -> Result<Vec<f64>, CoreError> {
        if !weights.iter().all(|x| x.is_finite()) {
            return Err(CoreError::NonFiniteValue("inertia load".into()));
        }
        let solids = self.base_solids.as_deref().ok_or_else(|| {
            CoreError::InvalidSpec("capture was created with retain_for_grad=false".into())
        })?;
        let graph = if let Some(graph) = self.inertia_graph.get() {
            graph
        } else {
            let trim = self.inertia_section()?;
            let (obs_node, section) = self.inertia_geometry()?;
            match trim {
                Some(trim) => {
                    let slot = self.slot_history()?;
                    let cut_slot = match &self.inertia_frame {
                        InertiaFrame::Centered(cs) if cs.cut().is_some() => cs.cut(),
                        _ => slot.and_then(|(node, h)| Some((node, solids[node].as_brep()?, h))),
                    };
                    self.inertia_graph.get_or_init(|| {
                        crate::program::inertia::Graph::bind(
                            &self.program,
                            &self.theta,
                            solids,
                            section,
                            trim,
                            cut_slot,
                        )
                        .map(Box::new)
                    })
                }
                None => {
                    let centered = match &self.inertia_frame {
                        InertiaFrame::Centered(cs) => Some(cs.as_ref()),
                        _ => None,
                    };
                    self.inertia_graph.get_or_init(|| {
                        crate::program::inertia::Graph::bind_drilled(
                            &self.program,
                            &self.theta,
                            solids,
                            section,
                            obs_node,
                            centered,
                        )
                        .map(Box::new)
                    })
                }
            }
        };
        let graph = graph.as_ref().ok_or_else(|| CoreError::Diff(
            "inertia pullback requires compatible analytic surface rates on a supported sketch prism, \
             certified through slot, or certified drilled plate with supported placements".into()
        ))?;
        graph.reverse(solids, weights).ok_or_else(|| CoreError::Diff(
            "invalid inertia load or non-finite parameter gradient".into()
        ))
    }

    /// Analytical reference with one row per input parameter. Validate
    /// every motion independently of the downstream inertia weights.
    pub fn plate_inertia_jacobian(&self) -> Result<Vec<[f64; 6]>, CoreError> {
        let solids = self.base_solids.as_deref().ok_or_else(|| {
            CoreError::InvalidSpec("capture was created with retain_for_grad=false".into())
        })?;
        let trim = self.inertia_section()?;
        let (section, b) = self.inertia_geometry()?;
        crate::seed::plate::inertia(b, None, trim)?;
        let slot = self.slot_history()?;
        let centered = match &self.inertia_frame {
            InertiaFrame::Centered(cs) => Some(cs.as_ref()),
            _ => None,
        };
        let (seeds, _) = crate::seed::synthesize_for_observation(
            &self.program,
            &self.theta,
            solids,
            crate::seed::Observation::Centroidal {
                node: section,
                centered,
            },
            slot,
        )?;
        let mut rows = vec![[0.; 6]; self.theta.len()];
        for (k, seed) in seeds {
            #[cfg(feature = "architecture-trace")]
            crate::trace::MOMENT_COLUMNS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            rows[k] = crate::seed::plate::inertia(b, Some(&seed), trim)?.map(|x| x.dual);
        }
        Ok(rows)
    }

    /// Return provenance-tracked analytical seeding statistics for this capture.
    pub fn analytical_seeding_stats(&self, probe_h: f64) -> Result<SeedingStats, CoreError> {
        let base_solids = self
            .base_solids
            .as_deref()
            .ok_or_else(|| CoreError::InvalidSpec("capture was created with retain_for_grad=false".into()))?;
        let slot = self.recorded_slot()?;
        let (_s, stats) = synthesize_with_probe_policy(
            &self.program, &self.theta, base_solids, mesh_probe(slot, probe_h), slot,
        )?;
        Ok(stats)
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
        for restriction in &self.bore_restrictions {
            restriction.check(Some(param_idx))?;
        }
        self.check_slot_motion(Some(param_idx))?;
        if !self.program.used_params().contains(&param_idx) {
            return Ok(vec![[0.0, 0.0, 0.0]; self.positions.len()]);
        }
        let seeding = match &self.base_solids {
            Some(base_solids) => {
                let slot = self.recorded_slot()?;
                let (s, _stats) = synthesize_single_with_probe_policy(
                    &self.program, &self.theta, base_solids, param_idx, mesh_probe(slot, probe_h), slot,
                )?;
                s
            }
            None => {
                let prepared = prepare_synthesis(&self.canonical)
                    .map_err(|e| CoreError::from_diff(e, "prepare_synthesis"))?;
                self.synthesize_param_prepared(&prepared, param_idx, probe_h)?
            }
        };
        let seam = match catch_unwind(AssertUnwindSafe(|| {
            evaluate_with_sensitivity(&self.canonical, &self.plan, &seeding)
        })) {
            Ok(res) => res
                .map_err(|e| CoreError::from_diff(e, format!("forward_velocities param[{param_idx}]")))?,
            Err(payload) => return Err(CoreError::KernelPanic(panic_message(payload))),
        };
        Ok(seam.velocities.iter().map(|v| [v.x, v.y, v.z]).collect())
    }

    /// Export the exact captured B-rep solid to an ISO 10303-21 STEP buffer.
    pub fn export_step_bytes(&self) -> Result<Vec<u8>, CoreError> {
        match catch_unwind(AssertUnwindSafe(|| {
            solidgrad::solidgrad_step::write_step_to_buffer_checked(&self.canonical)
        })) {
            Ok(Ok(bytes)) => Ok(bytes),
            Ok(Err(e)) => Err(CoreError::StepExport(e.to_string())),
            Err(payload) => Err(CoreError::KernelPanic(panic_message(payload))),
        }
    }
}
