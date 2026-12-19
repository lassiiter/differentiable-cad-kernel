//! A plane intersection cannot locate an editable corner along a flat span.
//! In a direct line extrusion each wall's origin is its first bottom point.
//! The upper point differs by the displacement between the two cap origins.

use std::collections::BTreeSet;
use vcad_kernel_geom::Plane;
use vcad_kernel_math::{Point3, Vec3};
use vcad_kernel_primitives::BRepSolid;

use crate::{ParamSeeding, SurfaceSeed};

#[derive(Clone, Copy, Debug)]
pub(crate) struct Station {
    wall: usize,
    shift: Option<[usize; 2]>,
}

impl Station {
    /// Resolve the point from geometry alone. The pullback assembles the
    /// same system with no active seeds and needs the identical choice.
    pub(crate) fn resolve(brep: &BRepSolid, incident: &BTreeSet<usize>, x: Point3) -> Option<Self> {
        let surfaces = &brep.geometry.surfaces;
        let bottom = surfaces.len().checked_sub(2)?;
        let top = bottom + 1;
        if incident.len() != 3 || brep.topology.vertices.len() != bottom * 2 {
            return None;
        }
        let plane = |i: usize| surfaces.get(i)?.as_any().downcast_ref::<Plane>();
        let mut indices = incident.iter().copied();
        let (i, j, cap) = (indices.next()?, indices.next()?, indices.next()?);
        if j >= bottom || cap < bottom || cap > top {
            return None;
        }
        let (a, b) = (plane(i)?, plane(j)?);
        // Adjacent, nearly co-directed wall normals. Leave the standard
        // implicit solution untouched at ordinary transverse corners.
        if (*a.normal_dir.as_ref() - *b.normal_dir.as_ref()).norm() > crate::implicit::DEPENDENT_TOL
        {
            return None;
        }
        let shift = (cap == top).then_some([bottom, top]);
        let mut point = x;
        if shift.is_some() {
            point = x - (plane(top)?.origin - plane(bottom)?.origin);
        }
        let wall = match (
            (point - a.origin).norm() < 1e-9,
            (point - b.origin).norm() < 1e-9,
        ) {
            (true, false) => i,
            (false, true) => j,
            _ => return None,
        };
        Some(Self { wall, shift })
    }

    /// Affine coefficients are constant for positions, velocities,
    /// accelerations and the transpose applied to a point load.
    pub(crate) fn terms(self) -> impl Iterator<Item = (usize, f64)> {
        std::iter::once((self.wall, 1.)).chain(
            self.shift
                .into_iter()
                .flat_map(|[a, b]| [(a, -1.), (b, 1.)]),
        )
    }

    pub(crate) fn motion(self, seeds: &ParamSeeding) -> Vec3 {
        let mut v = Vec3::zeros();
        for (i, weight) in self.terms() {
            for seed in seeds.get(i) {
                if let SurfaceSeed::Translate { velocity } = *seed {
                    v += velocity * weight;
                }
            }
        }
        v
    }
}
