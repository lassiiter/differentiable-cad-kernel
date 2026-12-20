//! Opt-in, first-order joined-bore capture for the existing PyTorch functions.
//! Ordinary Program.capture never selects this implementation.
use super::*;
use solidgrad_core::joined::{
    Binding, Error, Fields, ProgramCapture, Refusal, Settings, TopologySignature, Vec3,
};
use std::time::Instant;

pub(super) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<JoinedHandle>()?;
    m.add_function(wrap_pyfunction!(capture_joined, m)?)
}

fn expected(sig: Option<&PyTopoSig>) -> Option<TopologySignature> {
    sig.map(|s| {
        let TopoSig {
            vertices,
            edges,
            faces,
            loops,
            connectivity_hash,
        } = s.inner;
        TopologySignature {
            vertices,
            edges,
            faces,
            loops,
            connectivity_hash,
        }
    })
}

fn error(e: Error) -> PyErr {
    let msg = e.to_string();
    match e {
        Error::Kernel(Refusal::Layout | Refusal::Inverted(_)) => TopologyChangedError::new_err(msg),
        Error::Kernel(Refusal::Seed) | Error::Derivative(_) => DiffError::new_err(msg),
        Error::Kernel(Refusal::Context) => SolidGradError::new_err(msg),
        Error::Scalar(s) => core_err_to_py(s),
        _ => CadBuildError::new_err(msg),
    }
}

fn evaluate(op: impl FnOnce() -> Result<ProgramCapture, Error>) -> PyResult<JoinedHandle> {
    let t = Instant::now();
    let inner = std::panic::catch_unwind(std::panic::AssertUnwindSafe(op))
        .map_err(|_| CadBuildError::new_err("joined construction panicked"))?
        .map_err(error)?;
    let capture_ms = t.elapsed().as_secs_f64() * 1e3 - inner.geometry().shell_ms();
    Ok(JoinedHandle { inner, capture_ms })
}

/// Explicit experimental capture. Pass the returned handle as pre_captured
/// to forward or forward_with_normals with the same settings and parameters.
#[pyfunction]
#[pyo3(signature=(program,theta,circle_segments=24,height_segments=1,expected_signature=None,retain_for_grad=true))]
fn capture_joined(
    py: Python<'_>,
    program: &PyProgram,
    theta: Vec<f64>,
    circle_segments: u32,
    height_segments: u32,
    expected_signature: Option<&PyTopoSig>,
    retain_for_grad: bool,
) -> PyResult<JoinedHandle> {
    let source = program.inner.clone();
    let settings = Settings {
        circle: circle_segments,
        height: height_segments,
    };
    let sig = expected(expected_signature);
    py.allow_threads(move || {
        evaluate(|| Binding::new(source, theta)?.capture(settings, sig, retain_for_grad))
    })
}

/// Experimental mesh and gradient interface. No distance or dynamics queries.
#[pyclass(name = "JoinedCaptureHandle", frozen)]
struct JoinedHandle {
    inner: ProgramCapture,
    #[pyo3(get)]
    capture_ms: f64,
}

fn bytes<'py, const N: usize>(
    py: Python<'py>,
    values: impl ExactSizeIterator<Item = [u8; N]>,
) -> PyResult<Bound<'py, PyBytes>> {
    PyBytes::new_with(py, values.len() * N, |buf| {
        for (dst, src) in buf.chunks_exact_mut(N).zip(values) {
            dst.copy_from_slice(&src);
        }
        Ok(())
    })
}

fn vector(x: f64, y: f64, z: f64) -> [u8; 24] {
    let mut out = [0; 24];
    for (chunk, value) in out.chunks_exact_mut(8).zip([x, y, z]) {
        chunk.copy_from_slice(&value.to_le_bytes());
    }
    out
}

fn decode(data: &[u8], count: usize, label: &str) -> PyResult<Vec<Vec3>> {
    if data.len() != count * 24 {
        return Err(DiffError::new_err(format!(
            "expected {} bytes for {label}, got {}",
            count * 24,
            data.len()
        )));
    }
    let read = |v: &[u8]| f64::from_le_bytes(v.try_into().unwrap());
    Ok(data
        .chunks_exact(24)
        .map(|v| Vec3::new(read(&v[..8]), read(&v[8..16]), read(&v[16..])))
        .collect())
}

type Backward = (Vec<f64>, (f64, f64, f64, f64));

#[pymethods]
impl JoinedHandle {
    /// Return an independent child. Failure leaves this result reusable.
    #[pyo3(signature=(theta,retain_for_grad=true))]
    fn trial(&self, py: Python<'_>, theta: Vec<f64>, retain_for_grad: bool) -> PyResult<Self> {
        py.allow_threads(move || evaluate(|| self.inner.trial(theta, retain_for_grad)))
    }

    #[pyo3(signature=(program,theta,circle_segments,height_segments,retain_for_grad,expected_signature=None))]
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
                Settings {
                    circle: circle_segments,
                    height: height_segments,
                },
                expected(expected_signature),
                retain_for_grad,
            )
            .map_err(error)
    }

    fn same_mesh_layout(&self, other: &Self) -> bool {
        self.inner
            .geometry()
            .same_mesh_layout(other.inner.geometry())
    }

    #[getter]
    fn signature(&self) -> PyTopoSig {
        PyTopoSig {
            inner: self.inner.geometry().signature().into(),
        }
    }
    #[getter]
    fn num_vertices(&self) -> usize {
        self.inner.geometry().positions().len()
    }
    #[getter]
    fn num_triangles(&self) -> usize {
        self.inner.geometry().sample().mesh.indices.len() / 3
    }
    #[getter]
    fn num_corners(&self) -> usize {
        self.inner.geometry().sample().normals.len()
    }

    #[getter]
    fn volume(&self) -> f64 {
        self.inner.volume()
    }
    #[getter]
    fn solid_volume(&self) -> PyResult<f64> {
        self.inner.solid_volume().map_err(error)
    }

    fn solid_volume_rate(&self, direction: Vec<f64>) -> PyResult<f64> {
        self.inner.solid_volume_rate(&direction).map_err(error)
    }

    fn solid_volume_pullback(&self, seed: f64) -> PyResult<Vec<f64>> {
        self.inner.solid_volume_pullback(seed).map_err(error)
    }

    #[getter]
    fn build_ms(&self) -> f64 {
        self.inner.geometry().shell_ms()
    }
    fn surface_census(&self) -> (usize, usize, usize, usize, usize, usize, usize) {
        let c = self.inner.census();
        (
            c.plane, c.cylinder, c.sphere, c.cone, c.torus, c.bilinear, c.bspline,
        )
    }
    fn all_analytic(&self) -> bool {
        self.inner.census().all_analytic()
    }

    /// Inspect the actual B-rep behind this handle, including value-only trials.
    fn boundary_report<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, pyo3::types::PyDict>> {
        let b = self.inner.boundary();
        let d = pyo3::types::PyDict::new(py);
        d.set_item("paired", b.paired)?;
        d.set_item("shells", b.shells)?;
        d.set_item("half_edges", b.half_edges)?;
        d.set_item("inner", b.inner)?;
        d.set_item("reversed_cylinders", b.reversed_cylinders)?;
        d.set_item("independent", b.independent)?;
        Ok(d)
    }

    /// Native JVP in the declared parameter order. The two little-endian
    /// f64 buffers follow the position and split-normal layouts respectively.
    fn directional_bytes<'py>(
        &self,
        py: Python<'py>,
        direction: Vec<f64>,
    ) -> PyResult<(Bound<'py, PyBytes>, Bound<'py, PyBytes>)> {
        let rates = py
            .allow_threads(|| self.inner.push(&direction))
            .map_err(error)?;
        let pack = |v: Vec<Vec3>| bytes(py, v.into_iter().map(|p| vector(p.x, p.y, p.z)));
        Ok((pack(rates.positions)?, pack(rates.normals)?))
    }

    fn vertices_f32_bytes<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyBytes>> {
        let geometry = self.inner.geometry();
        let points: Vec<_> = geometry
            .positions()
            .iter()
            .map(|p| [p.x, p.y, p.z])
            .collect();
        let (tris, remainder) = geometry.sample().mesh.indices.as_chunks::<3>();
        if !remainder.is_empty() {
            return Err(CadBuildError::new_err("Incomplete joined triangle buffer"));
        }
        positions_f32(py, &points, tris)
    }

    fn vertices_f64_bytes<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyBytes>> {
        bytes(
            py,
            self.inner
                .geometry()
                .positions()
                .iter()
                .map(|p| vector(p.x, p.y, p.z)),
        )
    }
    fn triangles_u32_bytes<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyBytes>> {
        bytes(
            py,
            self.inner
                .geometry()
                .sample()
                .mesh
                .indices
                .iter()
                .copied()
                .map(u32::to_le_bytes),
        )
    }
    fn corner_normals_f64_bytes<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyBytes>> {
        bytes(
            py,
            self.inner
                .geometry()
                .sample()
                .normals
                .iter()
                .map(|n| vector(n.x, n.y, n.z)),
        )
    }
    fn attr_triangles_u32_bytes<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyBytes>> {
        // The study stores one normal per triangle corner, in index-buffer order.
        let count = u32::try_from(self.num_corners())
            .map_err(|_| CadBuildError::new_err("too many corners"))?;
        bytes(py, (0..count).map(u32::to_le_bytes))
    }
    fn triangle_faces_u32_bytes<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyBytes>> {
        bytes(
            py,
            self.inner
                .geometry()
                .sample()
                .mesh
                .face_ids
                .iter()
                .copied()
                .map(u32::to_le_bytes),
        )
    }

    #[pyo3(signature=(grad_vertices_f64_bytes,probe_h=1e-6))]
    fn backward_bytes(
        &self,
        py: Python<'_>,
        grad_vertices_f64_bytes: &[u8],
        probe_h: f64,
    ) -> PyResult<Backward> {
        self.backward_with_normals_bytes(py, grad_vertices_f64_bytes, None, probe_h)
    }

    #[pyo3(signature=(grad_vertices_f64_bytes,grad_normals_f64_bytes=None,probe_h=1e-6))]
    fn backward_with_normals_bytes(
        &self,
        py: Python<'_>,
        grad_vertices_f64_bytes: &[u8],
        grad_normals_f64_bytes: Option<&[u8]>,
        probe_h: f64,
    ) -> PyResult<Backward> {
        let _ = probe_h; // the complete pullback is analytic
        let start = Instant::now();
        let f = Fields {
            positions: decode(
                grad_vertices_f64_bytes,
                self.num_vertices(),
                "position gradients",
            )?,
            normals: match grad_normals_f64_bytes {
                Some(n) => decode(n, self.num_corners(), "normal gradients")?,
                None => vec![Vec3::zeros(); self.num_corners()],
            },
        };
        let t = Instant::now();
        let gradient = py.allow_threads(|| self.inner.pull(&f)).map_err(error)?;
        // The program transpose is fused into the native pull. There is no
        // separate synthesis or contraction pass for this handle.
        let pull = t.elapsed().as_secs_f64() * 1e3;
        Ok((
            gradient,
            (pull, 0., 0., start.elapsed().as_secs_f64() * 1e3),
        ))
    }

    fn export_step_bytes<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyBytes>> {
        let data = py
            .allow_threads(|| self.inner.geometry().export_step_bytes())
            .map_err(|e| CadBuildError::new_err(e.to_string()))?;
        Ok(PyBytes::new(py, &data))
    }
}
