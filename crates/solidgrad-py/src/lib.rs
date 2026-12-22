use std::sync::Arc;

use pyo3::create_exception;
use pyo3::exceptions::PyException;
use pyo3::prelude::*;
use pyo3::types::PyBytes;
use solidgrad_core::{
    next, BackwardTiming, Capture, CoreError, Program, SeedingStats, SurfaceCensus, TopoSig,
};

create_exception!(_solidgrad, SolidGradError, PyException);
create_exception!(_solidgrad, TopologyChangedError, SolidGradError);
create_exception!(_solidgrad, UnsupportedSurfaceError, SolidGradError);
create_exception!(_solidgrad, CadBuildError, SolidGradError);
create_exception!(_solidgrad, DiffError, SolidGradError);

fn positions_f32<'py>(
    py: Python<'py>,
    positions: &[[f64; 3]],
    triangles: &[[u32; 3]],
) -> PyResult<Bound<'py, PyBytes>> {
    let rounded = solidgrad_core::checked_f32_positions(positions, triangles).map_err(|e| {
        CadBuildError::new_err(format!(
            "{e}. Use float64 mesh output or a local coordinate frame."
        ))
    })?;
    PyBytes::new_with(py, rounded.len() * 4, |buf| {
        for (dst, v) in buf.chunks_exact_mut(4).zip(rounded) {
            dst.copy_from_slice(&v.to_le_bytes());
        }
        Ok(())
    })
}

fn core_err_to_py(err: CoreError) -> PyErr {
    let msg = err.to_string();
    match err {
        CoreError::TopologyChanged { .. } => TopologyChangedError::new_err(msg),
        CoreError::UnsupportedSurface { .. } => UnsupportedSurfaceError::new_err(msg),
        CoreError::CadBuild(_)
        | CoreError::DegradedToMesh(_)
        | CoreError::KernelPanic(_)
        | CoreError::NonFiniteValue(_) => CadBuildError::new_err(msg),
        CoreError::Diff(_) | CoreError::GradientLengthMismatch { .. } => DiffError::new_err(msg),
        _ => SolidGradError::new_err(msg),
    }
}

/// Structural topology signature of a captured B-rep solid.
#[pyclass(name = "TopologySignature", frozen)]
#[derive(Clone, Copy)]
struct PyTopoSig {
    inner: TopoSig,
}

#[pymethods]
impl PyTopoSig {
    #[getter]
    fn vertices(&self) -> usize {
        self.inner.vertices
    }

    #[getter]
    fn edges(&self) -> usize {
        self.inner.edges
    }

    #[getter]
    fn faces(&self) -> usize {
        self.inner.faces
    }

    #[getter]
    fn loops(&self) -> usize {
        self.inner.loops
    }

    #[getter]
    fn connectivity_hash(&self) -> u64 {
        self.inner.connectivity_hash
    }

    fn as_tuple(&self) -> (usize, usize, usize, usize, u64) {
        (
            self.inner.vertices,
            self.inner.edges,
            self.inner.faces,
            self.inner.loops,
            self.inner.connectivity_hash,
        )
    }

    fn __eq__(&self, other: &PyTopoSig) -> bool {
        self.inner == other.inner
    }

    fn __repr__(&self) -> String {
        format!(
            "TopologySignature(vertices={}, edges={}, faces={}, loops={}, hash=0x{:016x})",
            self.inner.vertices,
            self.inner.edges,
            self.inner.faces,
            self.inner.loops,
            self.inner.connectivity_hash
        )
    }
}

/// A capture by either geometry core.
#[allow(clippy::large_enum_variant)]
enum Core {
    Old(Capture),
    New(next::Capture),
}

/// Ask whichever core made the capture.
macro_rules! ask {
    ($self:expr, $c:ident => $($e:tt)+) => {
        match $self {
            Core::Old($c) => $($e)+,
            Core::New($c) => $($e)+,
        }
    };
}

impl Core {
    fn positions(&self) -> &[[f64; 3]] {
        match self {
            Core::Old(c) => c.positions(),
            Core::New(c) => &c.mesh().positions,
        }
    }
    fn triangles(&self) -> &[[u32; 3]] {
        match self {
            Core::Old(c) => c.triangles(),
            Core::New(c) => &c.mesh().triangles,
        }
    }
    fn corner_normals(&self) -> &[[f64; 3]] {
        match self {
            Core::Old(c) => c.corner_normals(),
            Core::New(c) => &c.mesh().normals,
        }
    }
    fn attr_triangles(&self) -> &[[u32; 3]] {
        match self {
            Core::Old(c) => c.attr_triangles(),
            Core::New(c) => &c.mesh().normal_triangles,
        }
    }
    fn triangle_faces(&self) -> &[u32] {
        match self {
            Core::Old(c) => c.triangle_faces(),
            Core::New(c) => &c.mesh().triangle_faces,
        }
    }
    fn validate_reuse(
        &self,
        program: &Arc<Program>,
        theta: &[f64],
        segments: (u32, u32),
        expected: Option<TopoSig>,
        retain: bool,
    ) -> Result<(), CoreError> {
        match self {
            Core::Old(c) => c.validate_reuse(program, theta, segments, expected, retain),
            Core::New(c) => c.validate_reuse(program, theta, segments, expected),
        }
    }
    fn check_bore_seam_motion(&self) -> Result<(), CoreError> {
        match self {
            Core::Old(c) => c.check_bore_seam_motion(),
            Core::New(c) => c.check_mesh_motion(),
        }
    }
    fn check_mesh_motion(&self) -> Result<(), CoreError> {
        ask!(self, c => c.check_mesh_motion())
    }
    fn same_mesh_layout(&self, other: &Self) -> bool {
        match (self, other) {
            (Core::Old(a), Core::Old(b)) => a.same_mesh_layout(b),
            (Core::New(a), Core::New(b)) => a.same_mesh_layout(b),
            _ => false,
        }
    }
    fn signature(&self) -> TopoSig {
        ask!(self, c => c.signature())
    }
    fn build_ms(&self) -> f64 {
        ask!(self, c => c.build_ms())
    }
    fn capture_ms(&self) -> f64 {
        ask!(self, c => c.capture_ms())
    }
    fn volume(&self) -> f64 {
        ask!(self, c => c.volume())
    }
    fn plate_moments(&self) -> Result<[f64; 4], CoreError> {
        ask!(self, c => c.plate_moments())
    }
    fn plate_moments_jacobian(&self) -> Result<Vec<[f64; 4]>, CoreError> {
        ask!(self, c => c.plate_moments_jacobian())
    }
    fn plate_inertia(&self) -> Result<[f64; 6], CoreError> {
        ask!(self, c => c.plate_inertia())
    }
    fn plate_inertia_pullback(&self, weights: [f64; 6]) -> Result<Vec<f64>, CoreError> {
        ask!(self, c => c.plate_inertia_pullback(weights))
    }
    fn plate_inertia_jacobian(&self) -> Result<Vec<[f64; 6]>, CoreError> {
        ask!(self, c => c.plate_inertia_jacobian())
    }
    fn mass_properties(&self, density: f64) -> (f64, f64, [f64; 3], [[f64; 3]; 3]) {
        ask!(self, c => c.mass_properties(density))
    }
    fn census(&self) -> SurfaceCensus {
        ask!(self, c => c.census())
    }
    fn distance_query(&self) -> Option<solidgrad_core::FrozenQuery> {
        ask!(self, c => c.distance_query())
    }
    fn evaluate_frozen_at(&self, theta: &[f64]) -> Result<Vec<[f64; 3]>, CoreError> {
        ask!(self, c => c.evaluate_frozen_at(theta))
    }
    fn evaluate_frozen_normals_at(&self, theta: &[f64]) -> Result<Vec<[f64; 3]>, CoreError> {
        ask!(self, c => c.evaluate_frozen_normals_at(theta))
    }
    fn backward_with_normals(
        &self,
        positions: &[[f64; 3]],
        normals: Option<&[[f64; 3]]>,
        probe_h: f64,
    ) -> Result<(Vec<f64>, BackwardTiming), CoreError> {
        match self {
            Core::Old(c) => c.backward_with_normals(positions, normals, probe_h),
            Core::New(c) => c.backward_with_normals(positions, normals),
        }
    }
    fn analytical_seeding_stats(&self, probe_h: f64) -> Result<SeedingStats, CoreError> {
        match self {
            Core::Old(c) => c.analytical_seeding_stats(probe_h),
            Core::New(c) => c.analytical_seeding_stats(),
        }
    }
    fn forward_velocities(&self, k: usize, probe_h: f64) -> Result<Vec<[f64; 3]>, CoreError> {
        match self {
            Core::Old(c) => c.forward_velocities(k, probe_h),
            Core::New(c) => c.forward_velocities(k),
        }
    }
    fn export_step_bytes(&self) -> Result<Vec<u8>, CoreError> {
        ask!(self, c => c.export_step_bytes())
    }
}

/// Captured frozen-topology B-rep state at one parameter vector `theta`.
#[pyclass(name = "CaptureHandle")]
struct PyCapture {
    inner: Core,
}

#[pymethods]
impl PyCapture {
    #[pyo3(signature = (program, theta, circle_segments, height_segments, retain_for_grad, expected_signature=None))]
    fn validate_reuse(
        &self,
        program: &PyProgram,
        theta: Vec<f64>,
        circle_segments: u32,
        height_segments: u32,
        retain_for_grad: bool,
        expected_signature: Option<&PyTopoSig>,
    ) -> PyResult<()> {
        self.inner
            .validate_reuse(
                &program.inner,
                &theta,
                (circle_segments, height_segments),
                expected_signature.map(|sig| sig.inner),
                retain_for_grad,
            )
            .map_err(core_err_to_py)
    }

    /// Refuse known incompatible through-cut seam motion before a mesh loss.
    fn check_bore_seam_motion(&self) -> PyResult<()> {
        self.inner.check_bore_seam_motion().map_err(core_err_to_py)
    }

    /// Check known mesh restrictions before evaluating an indexed loss.
    fn check_mesh_motion(&self) -> PyResult<()> {
        self.inner.check_mesh_motion().map_err(core_err_to_py)
    }

    /// Compare program, settings, topology, counts, both index arrays and face ownership.
    /// This permits changes to geometry values and does not validate capture reuse.
    fn same_mesh_layout(&self, other: &PyCapture) -> bool {
        self.inner.same_mesh_layout(&other.inner)
    }

    #[getter]
    fn num_vertices(&self) -> usize {
        self.inner.positions().len()
    }

    #[getter]
    fn num_triangles(&self) -> usize {
        self.inner.triangles().len()
    }

    #[getter]
    fn signature(&self) -> PyTopoSig {
        PyTopoSig {
            inner: self.inner.signature(),
        }
    }

    #[getter]
    fn build_ms(&self) -> f64 {
        self.inner.build_ms()
    }

    #[getter]
    fn capture_ms(&self) -> f64 {
        self.inner.capture_ms()
    }

    #[getter]
    fn volume(&self) -> f64 {
        self.inner.volume()
    }

    fn plate_moments(&self) -> PyResult<[f64; 4]> {
        self.inner.plate_moments().map_err(core_err_to_py)
    }

    fn plate_moments_jacobian(&self, py: Python<'_>) -> PyResult<Vec<[f64; 4]>> {
        py.allow_threads(|| self.inner.plate_moments_jacobian())
            .map_err(core_err_to_py)
    }

    fn plate_inertia(&self) -> PyResult<[f64; 6]> {
        self.inner.plate_inertia().map_err(core_err_to_py)
    }

    fn plate_inertia_pullback(&self, py: Python<'_>, weights: [f64; 6]) -> PyResult<Vec<f64>> {
        py.allow_threads(|| self.inner.plate_inertia_pullback(weights))
            .map_err(core_err_to_py)
    }

    fn plate_inertia_jacobian(&self, py: Python<'_>) -> PyResult<Vec<[f64; 6]>> {
        py.allow_threads(|| self.inner.plate_inertia_jacobian())
            .map_err(core_err_to_py)
    }

    /// Kernel mass properties: `(volume, mass, centroid, inertia_about_centroid)`.
    #[pyo3(signature = (density=1.0))]
    fn mass_properties(&self, density: f64) -> (f64, f64, [f64; 3], [[f64; 3]; 3]) {
        self.inner.mass_properties(density)
    }

    /// Per-surface-kind count in the captured B-rep.
    fn surface_census(&self) -> (usize, usize, usize, usize, usize, usize, usize) {
        let c = self.inner.census();
        (
            c.plane, c.cylinder, c.sphere, c.cone, c.torus, c.bilinear, c.bspline,
        )
    }

    fn all_analytic(&self) -> bool {
        self.inner.census().all_analytic()
    }

    /// Checked float32 output for rendering with the original triangle order.
    fn vertices_f32_bytes<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyBytes>> {
        positions_f32(py, self.inner.positions(), self.inner.triangles())
    }

    /// Check the new positions after replay, even when the base mesh was representable.
    fn evaluate_frozen_f32_bytes<'py>(
        &self,
        py: Python<'py>,
        theta: Vec<f64>,
    ) -> PyResult<Bound<'py, PyBytes>> {
        let pos = py
            .allow_threads(|| self.inner.evaluate_frozen_at(&theta))
            .map_err(core_err_to_py)?;
        positions_f32(py, &pos, self.inner.triangles())
    }

    /// Flat little-endian f64 buffer of shape `(N, 3)` for zero-overhead `np.frombuffer`.
    fn vertices_f64_bytes<'py>(&self, py: Python<'py>) -> Bound<'py, PyBytes> {
        let pos = self.inner.positions();
        let mut bytes = Vec::with_capacity(pos.len() * 3 * 8);
        for p in pos {
            bytes.extend_from_slice(&p[0].to_le_bytes());
            bytes.extend_from_slice(&p[1].to_le_bytes());
            bytes.extend_from_slice(&p[2].to_le_bytes());
        }
        PyBytes::new(py, &bytes)
    }

    /// Flat little-endian u32 buffer of shape `(M, 3)` for zero-overhead `np.frombuffer`.
    fn triangles_u32_bytes<'py>(&self, py: Python<'py>) -> Bound<'py, PyBytes> {
        let tris = self.inner.triangles();
        let mut bytes = Vec::with_capacity(tris.len() * 3 * 4);
        for t in tris {
            bytes.extend_from_slice(&t[0].to_le_bytes());
            bytes.extend_from_slice(&t[1].to_le_bytes());
            bytes.extend_from_slice(&t[2].to_le_bytes());
        }
        PyBytes::new(py, &bytes)
    }

    /// Signed mesh distance, vertex indices, weights and active point gradient.
    fn distance_samples(
        &self,
        py: Python<'_>,
        points: Vec<[f64; 3]>,
    ) -> PyResult<Vec<(f64, [u32; 3], [f64; 3], Option<[f64; 3]>)>> {
        py.allow_threads(|| {
            let query = self.inner.distance_query().ok_or_else(|| {
                CadBuildError::new_err(
                    "distance query requires a nonempty finite mesh with nondegenerate triangles",
                )
            })?;
            points
                .into_iter()
                .enumerate()
                .map(|(i, p)| {
                    let hit = query.sample(p).ok_or_else(|| {
                        pyo3::exceptions::PyValueError::new_err(format!(
                            "no finite projection for point {i}"
                        ))
                    })?;
                    Ok((hit.distance, hit.vertices, hit.weights, hit.gradient))
                })
                .collect()
        })
    }

    #[getter]
    fn num_corners(&self) -> usize {
        self.inner.corner_normals().len()
    }

    /// Flat little-endian f64 buffer of split-corner analytical normals `(C, 3)`.
    fn corner_normals_f64_bytes<'py>(&self, py: Python<'py>) -> Bound<'py, PyBytes> {
        let norms = self.inner.corner_normals();
        let mut bytes = Vec::with_capacity(norms.len() * 3 * 8);
        for n in norms {
            bytes.extend_from_slice(&n[0].to_le_bytes());
            bytes.extend_from_slice(&n[1].to_le_bytes());
            bytes.extend_from_slice(&n[2].to_le_bytes());
        }
        PyBytes::new(py, &bytes)
    }

    /// Flat little-endian u32 buffer of split-corner triangle indices `(M, 3)` for `dr.interpolate`.
    fn attr_triangles_u32_bytes<'py>(&self, py: Python<'py>) -> Bound<'py, PyBytes> {
        let tris = self.inner.attr_triangles();
        let mut bytes = Vec::with_capacity(tris.len() * 3 * 4);
        for t in tris {
            bytes.extend_from_slice(&t[0].to_le_bytes());
            bytes.extend_from_slice(&t[1].to_le_bytes());
            bytes.extend_from_slice(&t[2].to_le_bytes());
        }
        PyBytes::new(py, &bytes)
    }

    /// Flat little-endian u32 buffer of canonical B-rep face IDs per triangle `(M,)`.
    fn triangle_faces_u32_bytes<'py>(&self, py: Python<'py>) -> Bound<'py, PyBytes> {
        let fids = self.inner.triangle_faces();
        let mut bytes = Vec::with_capacity(fids.len() * 4);
        for &fid in fids {
            bytes.extend_from_slice(&fid.to_le_bytes());
        }
        PyBytes::new(py, &bytes)
    }

    /// Reverse-mode VJP: takes flat little-endian f64 bytes of `dL/dx` (shape `(N, 3)`)
    /// and returns `(grad_theta: list[float], timing_tuple: (pullback_ms, synth_ms, contract_ms, total_ms))`.
    #[pyo3(signature = (grad_vertices_f64_bytes, probe_h=1e-6))]
    fn backward_bytes(
        &self,
        py: Python<'_>,
        grad_vertices_f64_bytes: &[u8],
        probe_h: f64,
    ) -> PyResult<(Vec<f64>, (f64, f64, f64, f64))> {
        self.backward_with_normals_bytes(py, grad_vertices_f64_bytes, None, probe_h)
    }

    /// Reverse-mode VJP accepting BOTH per-vertex position gradients `(N, 3)` and
    /// optional split-corner analytical normal gradients `(C, 3)`.
    #[pyo3(signature = (grad_vertices_f64_bytes, grad_normals_f64_bytes=None, probe_h=1e-6))]
    fn backward_with_normals_bytes(
        &self,
        py: Python<'_>,
        grad_vertices_f64_bytes: &[u8],
        grad_normals_f64_bytes: Option<&[u8]>,
        probe_h: f64,
    ) -> PyResult<(Vec<f64>, (f64, f64, f64, f64))> {
        let expected_v = self.inner.positions().len() * 3 * 8;
        if grad_vertices_f64_bytes.len() != expected_v {
            return Err(DiffError::new_err(format!(
                "grad_vertices byte length mismatch: expected {expected_v} bytes ({} verts * 3 * 8), got {}",
                self.inner.positions().len(),
                grad_vertices_f64_bytes.len()
            )));
        }
        let mut v_grads = Vec::with_capacity(self.inner.positions().len());
        for chunk in grad_vertices_f64_bytes.chunks_exact(24) {
            let x = f64::from_le_bytes(chunk[0..8].try_into().unwrap());
            let y = f64::from_le_bytes(chunk[8..16].try_into().unwrap());
            let z = f64::from_le_bytes(chunk[16..24].try_into().unwrap());
            v_grads.push([x, y, z]);
        }

        let n_grads: Option<Vec<[f64; 3]>> = match grad_normals_f64_bytes {
            Some(nb) => {
                let expected_n = self.inner.corner_normals().len() * 3 * 8;
                if nb.len() != expected_n {
                    return Err(DiffError::new_err(format!(
                        "grad_normals byte length mismatch: expected {expected_n} bytes ({} corners * 3 * 8), got {}",
                        self.inner.corner_normals().len(),
                        nb.len()
                    )));
                }
                let mut out = Vec::with_capacity(self.inner.corner_normals().len());
                for chunk in nb.chunks_exact(24) {
                    let x = f64::from_le_bytes(chunk[0..8].try_into().unwrap());
                    let y = f64::from_le_bytes(chunk[8..16].try_into().unwrap());
                    let z = f64::from_le_bytes(chunk[16..24].try_into().unwrap());
                    out.push([x, y, z]);
                }
                Some(out)
            }
            None => None,
        };

        let result = py.allow_threads(|| {
            self.inner
                .backward_with_normals(&v_grads, n_grads.as_deref(), probe_h)
        });
        let (grad_theta, timing) = result.map_err(core_err_to_py)?;
        Ok((
            grad_theta,
            (
                timing.pullback_ms,
                timing.synthesis_ms,
                timing.contract_ms,
                timing.total_ms,
            ),
        ))
    }

    /// Recompute seeding counts over all parameters. Requires retained geometry.
    #[pyo3(signature = (probe_h=1e-6))]
    fn analytical_seeding_stats(
        &self,
        py: Python<'_>,
        probe_h: f64,
    ) -> PyResult<std::collections::BTreeMap<&'static str, usize>> {
        let stats = py
            .allow_threads(|| self.inner.analytical_seeding_stats(probe_h))
            .map_err(core_err_to_py)?;
        Ok(std::collections::BTreeMap::from([
            ("analytical_steps", stats.analytical_steps),
            ("boolean_provenance_steps", stats.boolean_provenance_steps),
            ("local_probe_steps", stats.local_probe_steps),
            ("full_fallback_params", stats.full_fallback_params),
        ]))
    }

    /// Forward-mode vertex velocities `dx/dtheta_k` as flat little-endian f64 bytes `(N, 3)`.
    #[pyo3(signature = (param_idx, probe_h=1e-6))]
    fn forward_velocities_bytes<'py>(
        &self,
        py: Python<'py>,
        param_idx: usize,
        probe_h: f64,
    ) -> PyResult<Bound<'py, PyBytes>> {
        let vels = py
            .allow_threads(|| self.inner.forward_velocities(param_idx, probe_h))
            .map_err(core_err_to_py)?;
        let mut bytes = Vec::with_capacity(vels.len() * 3 * 8);
        for v in vels {
            bytes.extend_from_slice(&v[0].to_le_bytes());
            bytes.extend_from_slice(&v[1].to_le_bytes());
            bytes.extend_from_slice(&v[2].to_le_bytes());
        }
        Ok(PyBytes::new(py, &bytes))
    }

    /// Evaluate a perturbed `theta` under this capture's frozen plan (same-plan FD oracle).
    fn evaluate_frozen_f64_bytes<'py>(
        &self,
        py: Python<'py>,
        theta: Vec<f64>,
    ) -> PyResult<Bound<'py, PyBytes>> {
        let pos = py
            .allow_threads(|| self.inner.evaluate_frozen_at(&theta))
            .map_err(core_err_to_py)?;
        let mut bytes = Vec::with_capacity(pos.len() * 3 * 8);
        for p in pos {
            bytes.extend_from_slice(&p[0].to_le_bytes());
            bytes.extend_from_slice(&p[1].to_le_bytes());
            bytes.extend_from_slice(&p[2].to_le_bytes());
        }
        Ok(PyBytes::new(py, &bytes))
    }

    /// Evaluate analytical corner normals at a perturbed `theta` under this
    /// capture's frozen plan (same-plan normal FD oracle).
    fn evaluate_frozen_normals_f64_bytes<'py>(
        &self,
        py: Python<'py>,
        theta: Vec<f64>,
    ) -> PyResult<Bound<'py, PyBytes>> {
        let ns = py
            .allow_threads(|| self.inner.evaluate_frozen_normals_at(&theta))
            .map_err(core_err_to_py)?;
        let mut bytes = Vec::with_capacity(ns.len() * 3 * 8);
        for n in ns {
            bytes.extend_from_slice(&n[0].to_le_bytes());
            bytes.extend_from_slice(&n[1].to_le_bytes());
            bytes.extend_from_slice(&n[2].to_le_bytes());
        }
        Ok(PyBytes::new(py, &bytes))
    }

    /// Export exact B-rep solid to ISO 10303-21 STEP bytes.
    fn export_step_bytes<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyBytes>> {
        let data = py
            .allow_threads(|| self.inner.export_step_bytes())
            .map_err(core_err_to_py)?;
        Ok(PyBytes::new(py, &data))
    }
}

/// Compiled parametric CAD program backed by `solidgrad` and `solidgrad-diff`.
#[pyclass(name = "Program")]
struct PyProgram {
    inner: Arc<Program>,
    /// Whether the new geometry core evaluates this program.
    new_core: bool,
}

/// `SOLIDGRAD_CORE=new` selects the new core for programs compiled afterwards.
fn new_core() -> PyResult<bool> {
    match std::env::var("SOLIDGRAD_CORE").as_deref() {
        Err(_) | Ok("") | Ok("old") => Ok(false),
        Ok("new") => Ok(true),
        Ok(other) => Err(SolidGradError::new_err(format!(
            "SOLIDGRAD_CORE must be old or new, not {other}"
        ))),
    }
}

#[pymethods]
impl PyProgram {
    #[staticmethod]
    fn from_json(spec_json: &str) -> PyResult<Self> {
        let prog = Program::from_json(spec_json).map_err(core_err_to_py)?;
        Ok(Self {
            inner: Arc::new(prog),
            new_core: new_core()?,
        })
    }

    #[getter]
    fn num_params(&self) -> usize {
        self.inner.num_params()
    }

    #[getter]
    fn param_names(&self) -> Vec<String> {
        self.inner.param_names().to_vec()
    }

    #[getter]
    fn used_params(&self) -> Vec<usize> {
        self.inner.used_params().iter().copied().collect()
    }

    /// Build the exact B-rep at `theta` and capture a frozen tessellation plan.
    #[pyo3(signature = (theta, circle_segments=24, height_segments=2, expected_signature=None, retain_for_grad=true))]
    fn capture(
        &self,
        py: Python<'_>,
        theta: Vec<f64>,
        circle_segments: u32,
        height_segments: u32,
        expected_signature: Option<&PyTopoSig>,
        retain_for_grad: bool,
    ) -> PyResult<PyCapture> {
        let exp = expected_signature.map(|s| s.inner);
        let prog = Arc::clone(&self.inner);
        let new_core = self.new_core;
        let cap = py
            .allow_threads(move || {
                if new_core {
                    let segments = (circle_segments, height_segments);
                    return next::Capture::new(prog, theta, segments, exp)
                        .map(Core::New);
                }
                Capture::new_with_options(
                    prog,
                    theta,
                    circle_segments,
                    height_segments,
                    exp,
                    retain_for_grad,
                )
                .map(Core::Old)
            })
            .map_err(core_err_to_py)?;
        Ok(PyCapture { inner: cap })
    }

    /// Export the exact B-rep solid at `theta` directly to STEP bytes without tessellating.
    fn export_step_bytes(&self, py: Python<'_>, theta: Vec<f64>) -> PyResult<Py<PyBytes>> {
        let prog = Arc::clone(&self.inner);
        let new_core = self.new_core;
        let bytes = py
            .allow_threads(move || {
                if new_core {
                    next::export_step_bytes(&prog, &theta)
                } else {
                    prog.export_step_bytes(&theta)
                }
            })
            .map_err(core_err_to_py)?;
        Ok(PyBytes::new(py, &bytes).unbind())
    }
}

mod mesh_frame;

#[pymodule]
fn _solidgrad(py: Python<'_>, m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("SolidGradError", py.get_type::<SolidGradError>())?;
    m.add("DcadError", py.get_type::<SolidGradError>())?; // Historical dcad._dcad callers.
    m.add(
        "TopologyChangedError",
        py.get_type::<TopologyChangedError>(),
    )?;
    m.add(
        "UnsupportedSurfaceError",
        py.get_type::<UnsupportedSurfaceError>(),
    )?;
    m.add("CadBuildError", py.get_type::<CadBuildError>())?;
    m.add("DiffError", py.get_type::<DiffError>())?;
    m.add_function(wrap_pyfunction!(mesh_frame::_check_mesh_frame, m)?)?;
    m.add_class::<PyTopoSig>()?;
    m.add_class::<PyCapture>()?;
    m.add_class::<PyProgram>()?;
    #[cfg(feature = "joined-bore-study")]
    joined::register(m)?;
    Ok(())
}

#[cfg(feature = "joined-bore-study")]
mod joined;
