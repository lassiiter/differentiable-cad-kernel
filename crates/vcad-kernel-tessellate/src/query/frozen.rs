//! Double-precision point queries for frozen tessellations.

use crate::clearance::{nearest_triangle, point_in_mesh, point_in_mesh_winding, TriBvh};
use crate::frozen::FrozenMesh;

/// A point query built from a snapshot of a frozen mesh. Rebuild it when
/// vertex positions change. Positions and queries use world coordinates.
/// The BVH uses offsets from one mesh vertex to avoid rounding projection
/// results back into a large world frame before measuring distances.
pub struct FrozenQuery {
    origin: [f64; 3],
    bvh: TriBvh,
    indices: Vec<[u32; 3]>,
}

/// A closest point on the tessellation and the active distance derivative.
/// At ties (e.g. the medial axis) the chosen triangle gives just one
/// branch. At zero distance the gradient is absent.
#[derive(Debug, Clone, Copy)]
pub struct DistanceSample {
    /// Negative in material. Requires a closed, consistently wound mesh.
    pub distance: f64,
    /// Closest point in world coordinates.
    pub point: [f64; 3],
    /// Indices into the original frozen positions.
    pub vertices: [u32; 3],
    /// Barycentric coordinates of the closest point on these vertices.
    pub weights: [f64; 3],
    /// Partial derivative of signed distance with respect to the query point.
    pub gradient: Option<[f64; 3]>,
}

impl DistanceSample {
    /// Derivatives with respect to the three active vertices in the
    /// order of `vertices`. Combine with the mesh Jacobian for parameter
    /// derivatives. Assumes the nearest feature and sign remain stable.
    pub fn vertex_gradients(&self) -> Option<[[f64; 3]; 3]> {
        let g = self.gradient?;
        Some(self.weights.map(|w| g.map(|x| -w * x)))
    }
}

impl FrozenQuery {
    /// Build from f64 positions without a display-mesh conversion.
    /// Reject empty, nonfinite, out-of-range and zero-area triangles.
    /// This does not certify manifoldness or outward orientation.
    pub fn new(mesh: &FrozenMesh) -> Option<Self> {
        let count = mesh.triangles.len();
        if count == 0 || count > u32::MAX as usize {
            return None;
        }
        let origin = *mesh.positions.get(mesh.triangles[0][0] as usize)?;
        let mut tris = Vec::with_capacity(count);
        for face in &mesh.triangles {
            let mut t = [[0.; 3]; 3];
            for (p, &i) in t.iter_mut().zip(face) {
                let d = *mesh.positions.get(i as usize)? - origin;
                *p = [d.x, d.y, d.z];
            }
            let [a, b, c] = face.map(|i| mesh.positions[i as usize]);
            let area = (b - a).cross(c - a).norm();
            if area == 0. || !area.is_finite() || t.iter().flatten().any(|x| !x.is_finite()) {
                return None;
            }
            tris.push(t);
        }
        let (bvh, order) = TriBvh::from_triangles(&tris);
        let indices = order
            .into_iter()
            .map(|i| mesh.triangles[i as usize])
            .collect();
        Some(Self {
            origin: [origin.x, origin.y, origin.z],
            bvh,
            indices,
        })
    }

    fn local(&self, p: [f64; 3]) -> [f64; 3] {
        [0, 1, 2].map(|k| p[k] - self.origin[k])
    }

    /// Winding-count classification away from the boundary.
    pub fn is_inside(&self, point: [f64; 3]) -> bool {
        point_in_mesh_winding(self.local(point), &self.bvh)
    }

    /// Odd-crossing classification away from the boundary.
    pub fn is_inside_strict_parity(&self, point: [f64; 3]) -> bool {
        point_in_mesh(self.local(point), &self.bvh)
    }

    /// Signed distance to the triangle mesh. For multiple overlapping
    /// components this considers all triangles, including buried faces.
    /// Returns None if there is no finite closest point.
    pub fn sample(&self, point: [f64; 3]) -> Option<DistanceSample> {
        let p = self.local(point);
        if p.iter().any(|x| !x.is_finite()) {
            return None;
        }
        let hit = nearest_triangle(p, &self.bvh);
        let vertices = *self.indices.get(hit.slot)?;
        let distance = if point_in_mesh_winding(p, &self.bvh) {
            -hit.distance
        } else {
            hit.distance
        };
        let gradient =
            (distance != 0.).then(|| [0, 1, 2].map(|k| (p[k] - hit.point[k]) / distance));
        Some(DistanceSample {
            distance,
            point: [0, 1, 2].map(|k| hit.point[k] + self.origin[k]),
            vertices,
            weights: hit.weights,
            gradient,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::frozen::{capture_plan, evaluate_plan};
    use vcad_kernel_primitives::make_cube;

    fn cube() -> FrozenMesh {
        let s = make_cube(4., 5., 6.);
        evaluate_plan(&s, &capture_plan(&s, &Default::default()).unwrap()).unwrap()
    }

    #[test]
    fn distant_samples_keep_material_and_distance() {
        let mut m = cube();
        for v in &mut m.positions {
            v.x += 1e9;
            v.y -= 2e9;
            v.z += 3e9;
        }
        let q = FrozenQuery::new(&m).unwrap();
        for delta in [-0.25, 0.25] {
            let p = [1e9 + 4. + delta, -2e9 + 1., 3e9 + 2.];
            assert_eq!(q.is_inside(p), delta < 0.);
            assert_eq!(q.is_inside_strict_parity(p), delta < 0.);
            let hit = q.sample(p).unwrap();
            assert!((hit.distance - delta).abs() < 1e-12);
            let g = hit.gradient.unwrap();
            assert!((g[0] - 1.).abs() < 1e-12);
            assert!((hit.weights.iter().sum::<f64>() - 1.).abs() < 1e-12);
        }
        let contact = q.sample([1e9, -2e9, 3e9]).unwrap();
        assert_eq!(contact.distance, 0.);
        assert!(contact.vertex_gradients().is_none());
        assert!(q.sample([f64::NAN; 3]).is_none());
    }

    #[test]
    fn active_distance_derivatives_match_rebuilt_queries() {
        let m = cube();
        let q = FrozenQuery::new(&m).unwrap();
        for p in [
            [4.7, 1.2, 2.1],
            [3.8, 1.2, 2.1],
            [4.4, 5.3, 1.7],
            [4.4, 5.3, 6.1],
        ] {
            let hit = q.sample(p).unwrap();
            let h = 1e-5;
            for k in 0..3 {
                let f = |d| {
                    let mut x = p;
                    x[k] += d;
                    q.sample(x).unwrap().distance
                };
                assert!(((f(h) - f(-h)) / (2. * h) - hit.gradient.unwrap()[k]).abs() < 1e-8);
                for (v, g) in hit.vertices.iter().zip(hit.vertex_gradients().unwrap()) {
                    let f = |d| {
                        let mut a = m.clone();
                        let pos = &mut a.positions[*v as usize];
                        match k {
                            0 => pos.x += d,
                            1 => pos.y += d,
                            _ => pos.z += d,
                        };
                        FrozenQuery::new(&a).unwrap().sample(p).unwrap().distance
                    };
                    assert!(((f(h) - f(-h)) / (2. * h) - g[k]).abs() < 1e-8);
                }
            }
        }
    }

    #[test]
    fn malformed_frozen_faces_are_rejected() {
        for face in [[0, 1, 0], [0, u32::MAX, 2]] {
            let mut m = cube();
            m.triangles.push(face);
            assert!(FrozenQuery::new(&m).is_none());
        }
        let mut m = cube();
        m.positions[0].z = f64::INFINITY;
        assert!(FrozenQuery::new(&m).is_none());
        m.triangles.clear();
        assert!(FrozenQuery::new(&m).is_none());
    }
}
