//! Check a rigid output transform against the original, unrounded world triangles.
//! The caller supplies little-endian triples in the capture's index order.
use super::{CadBuildError, PyResult};
use pyo3::pyfunction;
use std::array::from_fn;

type Vector = [f64; 3];

fn point(bytes: &[u8; 24]) -> Vector {
    from_fn(|i| f64::from_le_bytes(bytes.as_chunks::<8>().0[i]))
}

fn area([a, b, c]: [Vector; 3]) -> Vector {
    let u: Vector = from_fn(|i| b[i] - a[i]);
    let v: Vector = from_fn(|i| c[i] - a[i]);
    from_fn(|i| {
        let j = (i + 1) % 3;
        let k = (i + 2) % 3;
        u[j] * v[k] - u[k] * v[j]
    })
}

fn dot(a: Vector, b: Vector) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// Read both position buffers as f64, including positions widened *after* rounding.
/// Return the first bad face. Check against world edges before origin subtraction.
#[pyfunction]
pub(super) fn _check_mesh_frame(
    world: &[u8],
    local: &[u8],
    faces: &[u8],
    axes: [Vector; 3],
) -> PyResult<Option<usize>> {
    if local.len() != world.len() || local.len() % 24 != 0 || faces.len() % 12 != 0 {
        return Err(CadBuildError::new_err(
            "Invalid coordinate or triangle buffer length",
        ));
    }
    let world = world.as_chunks::<24>().0;
    let local = local.as_chunks::<24>().0;
    if local
        .iter()
        .any(|p| !point(p).iter().all(|v| v.is_finite()))
    {
        return Err(CadBuildError::new_err("Non-finite local mesh coordinates"));
    }
    for (i, tri) in faces.as_chunks::<12>().0.iter().enumerate() {
        let indices: [usize; 3] =
            from_fn(|k| u32::from_le_bytes(tri.as_chunks::<4>().0[k]) as usize);
        if indices.iter().any(|&j| j >= world.len()) {
            return Err(CadBuildError::new_err("Invalid mesh vertex index"));
        }
        let reference = area(indices.map(|j| point(&world[j])));
        let normal = area(indices.map(|j| point(&local[j])));
        let signed = dot(normal, axes.map(|axis| dot(reference, axis)));
        if !signed.is_finite() || signed <= 0. {
            return Ok(Some(i));
        }
    }
    Ok(None)
}
