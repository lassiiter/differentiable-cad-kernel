//! Local triangle checks at the single-precision output boundary.

use std::fmt;

/// A vertex or triangle cannot be safely used at display precision.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MeshPrecisionError {
    /// Coordinate overflow or non-finite input.
    NonFiniteVertex(usize),
    /// An index past the end of the positions.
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

fn area([a, b, c]: [[f64; 3]; 3]) -> [f64; 3] {
    let [u, v]: [[f64; 3]; 2] = [b, c].map(|p| std::array::from_fn(|k| p[k] - a[k]));
    std::array::from_fn(|k| {
        let (i, j) = ((k + 1) % 3, (k + 2) % 3);
        u[i] * v[j] - u[j] * v[i]
    })
}

/// Round positions to flat xyz triples. No vertex is moved to repair the
/// result; a triangle that collapses or turns over is an error. This does not
/// check that the mesh stays closed or clear of itself.
pub fn checked_f32_positions(
    positions: &[[f64; 3]],
    triangles: &[[u32; 3]],
) -> Result<Vec<f32>, MeshPrecisionError> {
    let rounded: Vec<[f32; 3]> = positions.iter().map(|p| p.map(|x| x as f32)).collect();
    let finite = |p: &[f32; 3]| p.iter().all(|x| x.is_finite());
    if let Some(i) = rounded.iter().position(|p| !finite(p)) {
        return Err(MeshPrecisionError::NonFiniteVertex(i));
    }
    for (i, t) in triangles.iter().enumerate() {
        if t.iter().any(|&j| j as usize >= positions.len()) {
            return Err(MeshPrecisionError::InvalidBuffer);
        }
        // Widen after rounding, so that a small part cannot underflow.
        let after = area(t.map(|j| rounded[j as usize].map(f64::from)));
        if after == [0.0; 3] {
            return Err(MeshPrecisionError::FlatTriangle(i));
        }
        let before = area(t.map(|j| positions[j as usize]));
        if (0..3).map(|k| after[k] * before[k]).sum::<f64>() <= 0.0 {
            return Err(MeshPrecisionError::ChangedOrientation(i));
        }
    }
    Ok(rounded.into_iter().flatten().collect())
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
