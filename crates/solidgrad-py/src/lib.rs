use std::collections::HashMap;
use std::sync::Arc;

use pyo3::create_exception;
use pyo3::exceptions::{PyException, PyUserWarning, PyValueError};
use pyo3::prelude::*;
use pyo3::types::PyBytes;
use solidgrad_core::{
    list_step, read_solid, Capture, CoreError, Listed, Measured, PlaneSpec, Program, ShapeChange,
    TopoSig, INTEGRALS,
};

create_exception!(_solidgrad, SolidGradError, PyException);
create_exception!(_solidgrad, TopologyChangedError, SolidGradError);
create_exception!(_solidgrad, CadBuildError, SolidGradError);
create_exception!(_solidgrad, DiffError, SolidGradError);
create_exception!(
    solidgrad,
    NearMissWarning,
    PyUserWarning,
    "Faces that almost touch were left apart, as drawn."
);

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
        CoreError::CadBuild(_) | CoreError::KernelPanic(_) | CoreError::NonFiniteValue(_) => {
            CadBuildError::new_err(msg)
        }
        CoreError::Diff(_) | CoreError::GradientLengthMismatch { .. } => DiffError::new_err(msg),
        _ => SolidGradError::new_err(msg),
    }
}

/// A value, both ends, the faces there, the rate per parameter and the rate as a
/// given point moves.
type Reach = (
    f64,
    [[f64; 3]; 2],
    [String; 2],
    Vec<Option<f64>>,
    Option<[f64; 3]>,
);

fn reach(m: Measured) -> Reach {
    (m.value, m.ends, m.between, m.rates, m.way)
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

/// Little-endian bytes for `np.frombuffer`.
fn f64_bytes<'py>(py: Python<'py>, rows: &[[f64; 3]]) -> Bound<'py, PyBytes> {
    let bytes: Vec<u8> = rows
        .iter()
        .flatten()
        .flat_map(|x| x.to_le_bytes())
        .collect();
    PyBytes::new(py, &bytes)
}

fn u32_bytes<'py>(py: Python<'py>, values: &[u32]) -> Bound<'py, PyBytes> {
    let bytes: Vec<u8> = values.iter().flat_map(|x| x.to_le_bytes()).collect();
    PyBytes::new(py, &bytes)
}

/// Triples from the bytes of a `(count, 3)` array.
fn triples(bytes: &[u8], count: usize, what: &str) -> PyResult<Vec<[f64; 3]>> {
    if bytes.len() != count * 24 {
        return Err(DiffError::new_err(format!(
            "{what} byte length mismatch: expected {} bytes ({count} * 3 * 8), got {}",
            count * 24,
            bytes.len()
        )));
    }
    let number = |c: &[u8], k: usize| f64::from_le_bytes(c[8 * k..8 * k + 8].try_into().unwrap());
    let rows = bytes.chunks_exact(24);
    Ok(rows.map(|c| [0, 1, 2].map(|k| number(c, k))).collect())
}

/// The solid and mesh of a program at one parameter vector `theta`.
#[pyclass(name = "CaptureHandle")]
struct PyCapture {
    inner: Capture,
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
        // Every capture can give gradients.
        let _ = retain_for_grad;
        self.inner
            .validate_reuse(
                &program.inner,
                &theta,
                (circle_segments, height_segments),
                expected_signature.map(|sig| sig.inner),
            )
            .map_err(core_err_to_py)
    }

    /// Refuse if a parameter moves the mesh at two different rates.
    fn check_mesh_motion(&self) -> PyResult<()> {
        self.inner.check_mesh_motion().map_err(core_err_to_py)
    }

    /// A capture at other parameters that keeps this one's triangles.
    fn trial(&self, py: Python<'_>, theta: Vec<f64>) -> PyResult<PyCapture> {
        let inner = py
            .allow_threads(|| self.inner.trial(theta))
            .map_err(core_err_to_py)?;
        Ok(PyCapture { inner })
    }

    /// Compare program, settings, topology, counts, both index arrays and face ownership.
    /// This permits changes to geometry values and does not validate capture reuse.
    fn same_mesh_layout(&self, other: &PyCapture) -> bool {
        self.inner.same_mesh_layout(&other.inner)
    }

    #[getter]
    fn num_vertices(&self) -> usize {
        self.inner.mesh().positions.len()
    }

    #[getter]
    fn num_triangles(&self) -> usize {
        self.inner.mesh().triangles.len()
    }

    #[getter]
    fn signature(&self) -> PyTopoSig {
        PyTopoSig {
            inner: self.inner.signature(),
        }
    }

    /// How closely the parts of the solid had to fit, as a share of its size.
    #[getter]
    fn fit(&self) -> f64 {
        self.inner.fit()
    }

    /// Whether faces that almost touch were left apart, as drawn.
    #[getter]
    fn near_misses(&self) -> bool {
        self.inner.near_misses()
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

    fn plate_moments_jacobian(&self, py: Python<'_>) -> PyResult<Vec<Vec<f64>>> {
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

    fn plate_inertia_jacobian(&self, py: Python<'_>) -> PyResult<Vec<Vec<f64>>> {
        py.allow_threads(|| self.inner.plate_inertia_jacobian())
            .map_err(core_err_to_py)
    }

    /// Volume, area, three first moments, then inertia about the centroid.
    fn integrals(&self, py: Python<'_>) -> PyResult<[f64; INTEGRALS]> {
        py.allow_threads(|| self.inner.integrals())
            .map_err(core_err_to_py)
    }

    /// The derivatives of these `integrals`, one row per parameter.
    fn integral_jacobian(&self, py: Python<'_>, wanted: Vec<usize>) -> PyResult<Vec<Vec<f64>>> {
        if wanted.iter().any(|&o| o >= INTEGRALS) {
            return Err(PyValueError::new_err("there are 11 integrals"));
        }
        py.allow_threads(|| self.inner.integral_jacobian(&wanted))
            .map_err(core_err_to_py)
    }

    /// Per parameter, the rates of the `integrals` while it shrinks and while it
    /// grows. `None` where there is no such rate or it is not known.
    #[allow(clippy::type_complexity)]
    fn integral_sides(&self, py: Python<'_>) -> PyResult<Vec<[[Option<f64>; INTEGRALS]; 2]>> {
        py.allow_threads(|| self.inner.integral_sides())
            .map_err(core_err_to_py)
    }

    /// The rates of the `integrals` as all parameters start to move together.
    fn integral_slope(&self, py: Python<'_>, way: Vec<f64>) -> PyResult<[Option<f64>; INTEGRALS]> {
        py.allow_threads(|| self.inner.integral_slope(&way))
            .map_err(core_err_to_py)
    }

    /// The parameters that move the mesh at two rates, or none.
    fn corners(&self) -> Vec<usize> {
        self.inner.corners()
    }

    /// The nearest changes of shape: `(parameter, by, face, other face)`.
    #[pyo3(signature = (located=false))]
    fn shape_changes(
        &self,
        py: Python<'_>,
        located: bool,
    ) -> PyResult<Vec<(usize, f64, String, String)>> {
        let found = py.allow_threads(|| self.inner.shape_changes(located));
        let flat = |c: ShapeChange| {
            let [a, b] = c.between;
            (c.parameter, c.by, a, b)
        };
        let found = found.map_err(core_err_to_py)?;
        Ok(found.into_iter().map(flat).collect())
    }

    /// The distance to another part with the same parameters.
    fn distance(&self, py: Python<'_>, other: &PyCapture) -> PyResult<Reach> {
        let found = py.allow_threads(|| self.inner.distance(&other.inner));
        found.map(reach).map_err(core_err_to_py)
    }

    /// Distances of points from the surface, negative inside.
    fn signed_distances(&self, py: Python<'_>, points: Vec<[f64; 3]>) -> PyResult<Vec<Reach>> {
        let found = py.allow_threads(|| self.inner.signed_distances(&points));
        let found = found.map_err(core_err_to_py)?;
        Ok(found.into_iter().map(reach).collect())
    }

    /// The least and the greatest coordinate along each axis.
    fn extent(&self, py: Python<'_>) -> PyResult<[[Reach; 2]; 3]> {
        let found = py.allow_threads(|| self.inner.extent());
        let found = found.map_err(core_err_to_py)?;
        Ok(found.map(|both| both.map(reach)))
    }

    /// The thinnest wall between sides that open by up to an angle in radians.
    fn thinnest(&self, py: Python<'_>, opening: f64) -> PyResult<Option<Reach>> {
        let found = py.allow_threads(|| self.inner.thinnest(opening));
        Ok(found.map_err(core_err_to_py)?.map(reach))
    }

    /// JSON with a description of each face that a pick finds.
    fn faces_json(&self, py: Python<'_>, pick: &str) -> PyResult<String> {
        py.allow_threads(|| self.inner.picker()?.list_faces(pick))
            .map_err(core_err_to_py)
    }

    /// JSON with a description of each edge that a pick finds.
    fn edges_json(&self, py: Python<'_>, pick: &str) -> PyResult<String> {
        py.allow_threads(|| self.inner.picker()?.list_edges(pick))
            .map_err(core_err_to_py)
    }

    /// Mass properties of the mesh: `(volume, mass, centroid, inertia_about_centroid)`.
    #[pyo3(signature = (density=1.0))]
    fn mass_properties(&self, density: f64) -> (f64, f64, [f64; 3], [[f64; 3]; 3]) {
        let m = self.inner.mass_properties(density);
        (m.volume, m.mass, m.centroid, m.inertia)
    }

    /// Faces on planes, cylinders, spheres, cones, tori, bilinear patches (never
    /// used) and splines.
    fn surface_census(&self) -> (usize, usize, usize, usize, usize, usize, usize) {
        let c = self.inner.census();
        (c.plane, c.cylinder, c.sphere, c.cone, c.torus, 0, c.spline)
    }

    fn all_analytic(&self) -> bool {
        self.inner.census().spline == 0
    }

    /// Checked float32 output for rendering with the original triangle order.
    fn vertices_f32_bytes<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyBytes>> {
        positions_f32(
            py,
            &self.inner.mesh().positions,
            &self.inner.mesh().triangles,
        )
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
        positions_f32(py, &pos, &self.inner.mesh().triangles)
    }

    /// Flat little-endian f64 buffer of shape `(N, 3)` for zero-overhead `np.frombuffer`.
    fn vertices_f64_bytes<'py>(&self, py: Python<'py>) -> Bound<'py, PyBytes> {
        f64_bytes(py, &self.inner.mesh().positions)
    }

    /// Flat little-endian u32 buffer of shape `(M, 3)` for zero-overhead `np.frombuffer`.
    fn triangles_u32_bytes<'py>(&self, py: Python<'py>) -> Bound<'py, PyBytes> {
        u32_bytes(py, self.inner.mesh().triangles.as_flattened())
    }

    #[getter]
    fn num_corners(&self) -> usize {
        self.inner.mesh().normals.len()
    }

    /// Flat little-endian f64 buffer of split-corner analytical normals `(C, 3)`.
    fn corner_normals_f64_bytes<'py>(&self, py: Python<'py>) -> Bound<'py, PyBytes> {
        f64_bytes(py, &self.inner.mesh().normals)
    }

    /// Flat little-endian u32 buffer of split-corner triangle indices `(M, 3)` for `dr.interpolate`.
    fn attr_triangles_u32_bytes<'py>(&self, py: Python<'py>) -> Bound<'py, PyBytes> {
        u32_bytes(py, self.inner.mesh().normal_triangles.as_flattened())
    }

    /// Flat little-endian u32 buffer of canonical B-rep face IDs per triangle `(M,)`.
    fn triangle_faces_u32_bytes<'py>(&self, py: Python<'py>) -> Bound<'py, PyBytes> {
        u32_bytes(py, &self.inner.mesh().triangle_faces)
    }

    /// The gradient in `theta` from gradients in the vertices, `(N, 3)` f64
    /// bytes, and the time it took. `probe_h` is ignored: nothing is probed.
    #[pyo3(signature = (grad_vertices_f64_bytes, probe_h=1e-6))]
    fn backward_bytes(
        &self,
        py: Python<'_>,
        grad_vertices_f64_bytes: &[u8],
        probe_h: f64,
    ) -> PyResult<(Vec<f64>, (f64, f64, f64, f64))> {
        self.backward_with_normals_bytes(py, grad_vertices_f64_bytes, None, probe_h)
    }

    /// `backward_bytes` with optional gradients in the corner normals, `(C, 3)`.
    #[pyo3(signature = (grad_vertices_f64_bytes, grad_normals_f64_bytes=None, probe_h=1e-6))]
    fn backward_with_normals_bytes(
        &self,
        py: Python<'_>,
        grad_vertices_f64_bytes: &[u8],
        grad_normals_f64_bytes: Option<&[u8]>,
        probe_h: f64,
    ) -> PyResult<(Vec<f64>, (f64, f64, f64, f64))> {
        let _ = probe_h;
        let start = std::time::Instant::now();
        let mesh = self.inner.mesh();
        let positions = triples(
            grad_vertices_f64_bytes,
            mesh.positions.len(),
            "grad_vertices",
        )?;
        let normals = grad_normals_f64_bytes
            .map(|b| triples(b, mesh.normals.len(), "grad_normals"))
            .transpose()?;
        let grad = py
            .allow_threads(|| {
                self.inner
                    .backward_with_normals(&positions, normals.as_deref())
            })
            .map_err(core_err_to_py)?;
        let ms = start.elapsed().as_secs_f64() * 1e3;
        Ok((grad, (ms, 0.0, 0.0, ms)))
    }

    /// How many parameters have rates, and how many were probed, which is none.
    #[pyo3(signature = (probe_h=1e-6))]
    fn analytical_seeding_stats(
        &self,
        probe_h: f64,
    ) -> std::collections::BTreeMap<&'static str, usize> {
        let _ = probe_h;
        std::collections::BTreeMap::from([
            ("analytical_steps", self.inner.used_params()),
            ("boolean_provenance_steps", 0),
            ("local_probe_steps", 0),
            ("full_fallback_params", 0),
        ])
    }

    /// Vertex velocities in one parameter as `(N, 3)` f64 bytes. `probe_h` is
    /// ignored.
    #[pyo3(signature = (param_idx, probe_h=1e-6))]
    fn forward_velocities_bytes<'py>(
        &self,
        py: Python<'py>,
        param_idx: usize,
        probe_h: f64,
    ) -> PyResult<Bound<'py, PyBytes>> {
        let _ = probe_h;
        let rows = py
            .allow_threads(|| self.inner.forward_velocities(param_idx))
            .map_err(core_err_to_py)?;
        Ok(f64_bytes(py, &rows))
    }

    /// This mesh's vertices with other parameters.
    fn evaluate_frozen_f64_bytes<'py>(
        &self,
        py: Python<'py>,
        theta: Vec<f64>,
    ) -> PyResult<Bound<'py, PyBytes>> {
        let rows = py
            .allow_threads(|| self.inner.evaluate_frozen_at(&theta))
            .map_err(core_err_to_py)?;
        Ok(f64_bytes(py, &rows))
    }

    /// This mesh's corner normals with other parameters.
    fn evaluate_frozen_normals_f64_bytes<'py>(
        &self,
        py: Python<'py>,
        theta: Vec<f64>,
    ) -> PyResult<Bound<'py, PyBytes>> {
        let rows = py
            .allow_threads(|| self.inner.evaluate_frozen_normals_at(&theta))
            .map_err(core_err_to_py)?;
        Ok(f64_bytes(py, &rows))
    }

    /// Cut by a plane, given as JSON `{"origin", "normal", "x_dir"}` of expressions.
    /// Returns the numbers of the section, a row of their derivatives for each
    /// parameter or the reason for having none, its outline, and the plane's point,
    /// two directions and normal.
    #[allow(clippy::type_complexity)]
    fn section(
        &self,
        py: Python<'_>,
        plane_json: &str,
        segments: usize,
    ) -> PyResult<(
        Vec<f64>,
        Option<Vec<Vec<f64>>>,
        Option<String>,
        Vec<Vec<[f64; 3]>>,
        [[f64; 3]; 4],
    )> {
        let plane = PlaneSpec::from_json(plane_json).map_err(core_err_to_py)?;
        let cut = py.allow_threads(|| self.inner.section(&plane, segments));
        let cut = cut.map_err(core_err_to_py)?;
        let rates: Result<Vec<_>, _> = cut.rates.into_iter().collect();
        let (rates, why) = match rates {
            Ok(rows) => (Some(rows.iter().map(|r| r.to_vec()).collect()), None),
            Err(e) => (None, Some(e.to_string())),
        };
        Ok((cut.values.to_vec(), rates, why, cut.loops, cut.frame))
    }

    /// Export exact B-rep solid to ISO 10303-21 STEP bytes.
    fn export_step_bytes<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyBytes>> {
        let data = py
            .allow_threads(|| self.inner.export_step_bytes())
            .map_err(core_err_to_py)?;
        Ok(PyBytes::new(py, &data))
    }
}

/// A compiled parametric CAD program.
#[pyclass(name = "Program")]
struct PyProgram {
    inner: Arc<Program>,
}

#[pymethods]
impl PyProgram {
    #[staticmethod]
    fn from_json(spec_json: &str) -> PyResult<Self> {
        let prog = Program::from_json(spec_json).map_err(core_err_to_py)?;
        Ok(Self {
            inner: Arc::new(prog),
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

    /// Build the solid and its mesh at `theta`. Every capture can give
    /// gradients, so `retain_for_grad` has no effect.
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
        let _ = retain_for_grad;
        let expected = expected_signature.map(|s| s.inner);
        let program = Arc::clone(&self.inner);
        let segments = (circle_segments, height_segments);
        let inner = py
            .allow_threads(move || Capture::new(program, theta, segments, expected))
            .map_err(core_err_to_py)?;
        if inner.near_misses() {
            let text = c"Some faces almost touch and were taken as drawn, which can leave a \
                thin slit or sliver. compile(..., fit=1e-6) closes such gaps.";
            PyErr::warn(py, &py.get_type::<NearMissWarning>(), text, 1)?;
        }
        Ok(PyCapture { inner })
    }

    /// The values that constraint systems find, their derivatives in each
    /// parameter, the parameters where those do not exist, and for each system
    /// how many ways it can still move and which equations repeat others.
    #[allow(clippy::type_complexity)]
    fn solved(
        &self,
        theta: Vec<f64>,
    ) -> PyResult<(
        Vec<f64>,
        Vec<Vec<f64>>,
        Vec<usize>,
        Vec<(usize, usize, Vec<String>)>,
    )> {
        let out = solidgrad_core::solve(&self.inner, &theta).map_err(core_err_to_py)?;
        let freedom = out.freedom.into_iter();
        Ok((
            out.values,
            out.rates,
            out.kinks.into_iter().collect(),
            freedom.map(|f| (f.system, f.free, f.redundant)).collect(),
        ))
    }

    /// STEP bytes of the solid at `theta`, without a mesh.
    fn export_step_bytes(&self, py: Python<'_>, theta: Vec<f64>) -> PyResult<Py<PyBytes>> {
        let bytes = py
            .allow_threads(|| solidgrad_core::export_step_bytes(&self.inner, &theta))
            .map_err(core_err_to_py)?;
        Ok(PyBytes::new(py, &bytes).unbind())
    }
}

mod mesh_frame;

/// Name, solid, units, turn, scale and shift of one use of a solid.
type StepUse = (String, u64, Option<u64>, [[f64; 3]; 3], f64, [f64; 3]);

/// The uses of solids in a STEP file, and a text with each solid alone.
#[pyfunction]
fn _list_step(py: Python<'_>, data: &[u8]) -> PyResult<(Vec<StepUse>, HashMap<u64, String>)> {
    let text = String::from_utf8_lossy(data);
    let found = py
        .allow_threads(|| list_step(&text))
        .map_err(|e| CadBuildError::new_err(e.to_string()))?;
    let mut texts = HashMap::new();
    let used = |l: Listed| {
        texts.entry(l.solid).or_insert_with(|| l.text.to_string());
        let p = l.place.value();
        (l.name, l.solid, l.units, p.turn, p.scale, p.shift)
    };
    let uses = found.into_iter().map(used).collect();
    Ok((uses, texts))
}

/// Why a solid of a STEP file cannot be read, if so.
#[pyfunction]
#[pyo3(signature = (text, solid, units))]
fn _step_problem(py: Python<'_>, text: &str, solid: u64, units: Option<u64>) -> Option<String> {
    py.allow_threads(|| read_solid(text, solid, units))
        .err()
        .map(|e| e.to_string())
}

#[pymodule]
fn _solidgrad(py: Python<'_>, m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("SolidGradError", py.get_type::<SolidGradError>())?;
    m.add("DcadError", py.get_type::<SolidGradError>())?; // Historical dcad._dcad callers.
    m.add(
        "TopologyChangedError",
        py.get_type::<TopologyChangedError>(),
    )?;
    m.add("CadBuildError", py.get_type::<CadBuildError>())?;
    m.add("DiffError", py.get_type::<DiffError>())?;
    m.add("NearMissWarning", py.get_type::<NearMissWarning>())?;
    m.add_function(wrap_pyfunction!(mesh_frame::_check_mesh_frame, m)?)?;
    m.add_function(wrap_pyfunction!(_list_step, m)?)?;
    m.add_function(wrap_pyfunction!(_step_problem, m)?)?;
    m.add_class::<PyTopoSig>()?;
    m.add_class::<PyCapture>()?;
    m.add_class::<PyProgram>()?;
    Ok(())
}
