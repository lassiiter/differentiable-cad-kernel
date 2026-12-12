//! The physics hook: contract an external functional's mesh-gradient
//! against the seam's sensitivities.
//!
//! A physics engine (phyz) evaluating a functional `J` on the frozen mesh
//! supplies `∂J/∂x_i` per node — from an adjoint rollout, analytic
//! formulas, or its own AD. The shape derivative is then the contraction
//! `dJ/dθ = Σ_i (∂J/∂x_i) · (dx_i/dθ)` with the seam's
//! [`SeamMesh::velocities`]. Nothing else about the physics side needs to
//! know how the geometry was made.

use vcad_kernel_math::{Point3, Vec3};

use crate::SeamMesh;

/// `dJ/dθ = Σ_i (∂J/∂x_i) · (dx_i/dθ)`.
///
/// `dj_dx` must be indexed like the seam's nodes (one gradient per node).
pub fn contract_sensitivity(seam: &SeamMesh, dj_dx: &[Vec3]) -> f64 {
    assert_eq!(
        dj_dx.len(),
        seam.velocities.len(),
        "∂J/∂x must have one entry per seam node"
    );
    dj_dx
        .iter()
        .zip(&seam.velocities)
        .map(|(g, v)| g.dot(*v))
        .sum()
}

/// Analytic per-node volume gradient for a closed, oriented mesh.
/// Linear vertex motion sweeps each triangle's area vector times the
/// average velocity of its corners. The three contributions therefore
/// use the same local cross product, independent of the world origin.
///
/// Doubles as the reference functional for testing the contraction path:
/// `contract_sensitivity(seam, volume_gradient(...))` must equal the dual
/// part of `volume_with_derivative(seam)` to machine precision.
pub fn volume_gradient(positions: &[Point3], triangles: &[[u32; 3]]) -> Vec<Vec3> {
    let mut grad = vec![Vec3::new(0.0, 0.0, 0.0); positions.len()];
    for t in triangles {
        let [a, b, c] = t.map(|i| positions[i as usize]);
        let g = (b - a).cross(c - a) / 6.;
        for &i in t {
            grad[i as usize] += g;
        }
    }
    grad
}
