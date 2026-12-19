//! The meridian endpoints of an axial torus are the cap rings.
//! Connect them by index so a narrow arc never welds to its neighbours.

use super::{FaceKindTag, TessellationParams, TriangleMesh};
use vcad_kernel_geom::SurfaceKind;
use vcad_kernel_math::Point2;
use vcad_kernel_primitives::{AxialTorus, BRepSolid};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct Grid {
    pub columns: u32,
    pub rows: u32,
    pub resolved: bool,
}

impl Grid {
    pub fn new(chart: AxialTorus<'_>, params: &TessellationParams) -> Self {
        let radius = chart.wall.major_radius + chart.wall.minor_radius;
        Self::with_columns(chart, params.circle_segments_for_radius(radius))
    }

    pub fn with_columns(chart: AxialTorus<'_>, columns: u32) -> Self {
        // The polygonal area derivative divided by the circular one is
        // 1 - (sin(alpha / rows) / sin(alpha))^2. An almost complete
        // tube needs more rows to keep this positive and accurate.
        // Bound sin(x) by x. At 64 columns the meridian error is at
        // most (5.6/64)^2, leaving room for the azimuthal error (<0.17%).
        let a = chart.half_angle;
        let required = a / a.sin() * f64::from(columns.clamp(8, 64)) / 5.6;
        let mut rows = columns.max(8);
        while f64::from(rows) < required && rows < 2048 {
            rows = (2 * rows).min(2048);
        }
        Self {
            columns,
            rows,
            resolved: f64::from(rows) >= required,
        }
    }

    pub fn len(self) -> u32 {
        self.columns * (self.rows + 1)
    }

    pub fn samples(self, chart: AxialTorus<'_>) -> impl Iterator<Item = (Point2, f64)> + '_ {
        (0..self.len()).map(move |i| {
            let u = std::f64::consts::TAU * f64::from(i % self.columns) / f64::from(self.columns);
            let fraction = 2. * f64::from(i / self.columns) / f64::from(self.rows) - 1.;
            (chart.uv(u, fraction), fraction)
        })
    }

    // The final strip closes the annulus. Its winding follows from the
    // increasing torus chart, including when the lower plane cuts the tube.
    pub fn triangles(self) -> impl Iterator<Item = ([u32; 3], bool)> {
        (0..self.len()).flat_map(move |i| {
            let j = if (i + 1) % self.columns == 0 {
                i + 1 - self.columns
            } else {
                i + 1
            };
            let cap = i >= self.columns * self.rows;
            let k = (i + self.columns) % self.len();
            let l = (j + self.columns) % self.len();
            [([i, j, k], cap), ([j, l, k], cap)]
        })
    }
}

pub(super) fn mesh(b: &BRepSolid, params: &TessellationParams) -> Option<TriangleMesh> {
    let (chart, wall, cap) = AxialTorus::from_solid(&b.topology, &b.geometry)?;
    let ordinal = |face| {
        b.topology
            .solid_faces(b.solid_id)
            .position(|id| id == face)
            .map(|i| i as u32)
    };
    let ids = [ordinal(wall)?, ordinal(cap)?];
    let grid = Grid::new(chart, params);
    let mut mesh = TriangleMesh::new();
    for (uv, _) in grid.samples(chart) {
        let p = chart.wall.evaluate(uv);
        let n = chart.wall.normal(uv);
        mesh.vertices.extend([p.x as f32, p.y as f32, p.z as f32]);
        mesh.normals.extend([n.x as f32, n.y as f32, n.z as f32]);
    }
    for (tri, planar) in grid.triangles() {
        let kind = if planar {
            SurfaceKind::Plane
        } else {
            SurfaceKind::Torus
        };
        mesh.indices.extend(tri);
        mesh.face_ids.push(ids[usize::from(planar)]);
        mesh.face_kinds.push(FaceKindTag::from(kind) as u8);
    }
    Some(mesh)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{frozen, tessellate_brep_by_face, tessellate_brep_with};
    use vcad_kernel_geom::{Plane, TorusSurface};
    use vcad_kernel_math::{Point3, Vec3};

    fn build(h: f64) -> BRepSolid {
        AxialTorus::new(
            &TorusSurface::new(5., 2.),
            &Plane::from_normal(Point3::new(0., 0., h), Vec3::z()),
        )
        .unwrap()
        .build()
    }

    #[test]
    fn narrow_torus_strip_shares_indices_only_at_the_rims() {
        let params = TessellationParams {
            circle_segments: 64,
            ..Default::default()
        };
        for h in [-1.99999, 0., 1.99] {
            let b = build(h);
            let plan = frozen::capture_plan(&b, &params).unwrap();
            let mesh = tessellate_brep_with(&b, params);
            let parts = tessellate_brep_by_face(&b, &params);
            let n = mesh.num_vertices();
            if h <= 0. {
                assert_eq!(n, 65 * 64);
            } else {
                assert!(n > 65 * 64);
            }
            assert_eq!(mesh.indices.len(), 6 * n);
            assert_eq!(
                parts.iter().map(|p| p.2.indices.len()).sum::<usize>(),
                6 * n
            );
            assert_eq!(plan.nodes.len(), n);
            assert_eq!(plan.corners.len(), n + 128);
            assert_eq!(mesh.face_ids, plan.triangle_faces);
            for (t, (tri, attr)) in plan.triangles.iter().zip(&plan.attr_triangles).enumerate() {
                assert_eq!(&mesh.indices[3 * t..3 * t + 3], tri);
                for k in 0..3 {
                    assert_eq!(
                        plan.corners[attr[k] as usize],
                        (tri[k], plan.triangle_faces[t])
                    );
                }
            }
        }
    }

    #[test]
    fn refuse_unresolved_derivatives_and_recapture_after_refinement() {
        let params = TessellationParams {
            circle_segments: 64,
            ..Default::default()
        };
        let err = frozen::capture_plan(&build(1.99999), &params).unwrap_err();
        assert!(err.to_string().contains("too close to tangency"));
        let p = frozen::capture_plan(&build(1.7), &params).unwrap();
        let err = frozen::evaluate_plan(&build(1.95), &p).unwrap_err();
        assert!(err.to_string().contains("refinement changed"));
    }
}
