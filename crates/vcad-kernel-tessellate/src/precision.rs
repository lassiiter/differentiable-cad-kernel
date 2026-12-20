//! Local triangle checks at the single-precision output boundary.

use super::TriangleMesh;
use std::fmt;
use vcad_kernel_math::{Point3, Vec3};

/// A vertex or triangle cannot be safely used at display precision.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MeshPrecisionError {
    /// Coordinate overflow or non-finite input.
    NonFiniteVertex(usize),
    /// An incomplete mesh buffer or an out-of-range index.
    InvalidBuffer,
    /// Three collinear or coincident corners in the output mesh.
    FlatTriangle(usize),
    /// The rounded face no longer points into the original normal hemisphere.
    ChangedOrientation(usize),
}

impl fmt::Display for MeshPrecisionError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "float32 mesh ")?;
        match self {
            Self::NonFiniteVertex(i) => write!(f, "has a non-finite vertex {i}"),
            Self::InvalidBuffer => write!(f, "has invalid indices or buffer lengths"),
            Self::FlatTriangle(i) => write!(f, "has a zero-area triangle {i}"),
            Self::ChangedOrientation(i) => write!(f, "changes orientation of triangle {i}"),
        }
    }
}

impl std::error::Error for MeshPrecisionError {}

fn area([a, b, c]: [Point3; 3]) -> Vec3 {
    (b - a).cross(c - a)
}

fn rounded_normal(
    positions: &[f32],
    [a, b, c]: [u32; 3],
    index: usize,
) -> Result<Vec3, MeshPrecisionError> {
    let point = |i: u32| {
        let offset = (i as usize).checked_mul(3)?;
        let p = positions.get(offset..)?.get(..3)?;
        Some(Point3::new(p[0] as f64, p[1] as f64, p[2] as f64))
    };
    let a = point(a).ok_or(MeshPrecisionError::InvalidBuffer)?;
    let b = point(b).ok_or(MeshPrecisionError::InvalidBuffer)?;
    let c = point(c).ok_or(MeshPrecisionError::InvalidBuffer)?;
    // Widen *after* rounding. No area tolerance or f32 arithmetic that
    // could underflow and reject an otherwise representable small part.
    let normal = area([a, b, c]);
    if normal == Vec3::zeros() {
        return Err(MeshPrecisionError::FlatTriangle(index));
    }
    Ok(normal)
}

/// Round the supplied positions to xyz triples without moving any vertex
/// to repair the result. Compare each triangle with its original orientation.
/// This local test does not establish watertightness or global clearance.
pub fn checked_f32_positions(
    positions: &[[f64; 3]],
    triangles: &[[u32; 3]],
) -> Result<Vec<f32>, MeshPrecisionError> {
    let mut out = Vec::with_capacity(3 * positions.len());
    for (i, p) in positions.iter().enumerate() {
        let xyz = p.map(|v| v as f32);
        if !xyz.iter().all(|v| v.is_finite()) {
            return Err(MeshPrecisionError::NonFiniteVertex(i));
        }
        out.extend_from_slice(&xyz);
    }
    for (i, &t) in triangles.iter().enumerate() {
        let normal = rounded_normal(&out, t, i)?;
        let exact = area(t.map(|j| {
            let [x, y, z] = positions[j as usize];
            Point3::new(x, y, z)
        }));
        if normal.dot(exact) <= 0. {
            return Err(MeshPrecisionError::ChangedOrientation(i));
        }
    }
    Ok(out)
}

impl TriangleMesh {
    /// Check stored coordinates, indices and nonzero triangle areas. An
    /// already rounded mesh has no original normals for an orientation test.
    pub fn check_precision(&self) -> Result<(), MeshPrecisionError> {
        if self.vertices.len() % 3 != 0 || self.indices.len() % 3 != 0 {
            return Err(MeshPrecisionError::InvalidBuffer);
        }
        if let Some(i) = self.vertices.iter().position(|v| !v.is_finite()) {
            return Err(MeshPrecisionError::NonFiniteVertex(i / 3));
        }
        for (i, t) in self.indices.chunks_exact(3).enumerate() {
            rounded_normal(&self.vertices, [t[0], t[1], t[2]], i)?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::{checked_f32_positions as convert, MeshPrecisionError::*};

    #[test]
    fn displacement_can_flip_a_triangle_without_collapsing_it() {
        let y = 16777216.;
        let p = [[0., y - 0.25, 0.], [2., y + 2., 0.], [1., y + 0.99, 0.]];
        assert_eq!(convert(&p, &[[0, 1, 2]]), Err(ChangedOrientation(0)));
        assert_eq!(convert(&p, &[[0, 1, 3]]), Err(InvalidBuffer));
        assert_eq!(convert(&[[1e100; 3]], &[]), Err(NonFiniteVertex(0)));
    }

    #[test]
    fn area_is_evaluated_after_rounding_in_double_precision() {
        let p = [[0.; 3], [1e-30, 0., 0.], [0., 1e-30, 0.]];
        assert!(convert(&p, &[[0, 1, 2]]).is_ok());
        let mut shifted = p;
        shifted.iter_mut().for_each(|v| v[0] += 1e-20);
        assert_eq!(convert(&shifted, &[[0, 1, 2]]), Err(FlatTriangle(0)));
    }
}
