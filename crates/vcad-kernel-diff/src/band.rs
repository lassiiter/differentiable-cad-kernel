//! Angular transport for tangent torus and spherical sectors.
//! Fixed-UV lifting already differentiates the center, radii and frame.
//! Add the change of azimuth relative to that frame, including the
//! dependence on the neighboring centers.

use crate::{DiffError, ParamSeeding, SurfaceCotangent, SurfaceSeed};
use std::collections::BTreeMap;
use vcad_kernel_geom::{SphereSurface, SurfaceKind, TorusSurface};
use vcad_kernel_math::{Point3, Vec3};
use vcad_kernel_primitives::BRepSolid;
use vcad_kernel_tessellate::frozen::{CanonicalIndex, FrozenError, NodeRecipe, TangentBand};

pub(crate) fn coordinates(recipe: NodeRecipe) -> (u32, f64, f64) {
    match recipe {
        NodeRecipe::SurfaceUv { face, u, v } => (face, u, v),
        NodeRecipe::TangentBand(b) => (b.faces[0], b.uv.x, b.uv.y),
        _ => unreachable!("parametric sample required"),
    }
}

pub(crate) struct Motion {
    axis: Vec3,
    tangent: Vec3,
    index: usize,
    neighbors: [(usize, Option<Vec3>, f64); 2],
    // A sphere has no observable frame. Follow its torus neighbor's
    // tilt, and get spin separately from the two contact directions.
    tilt: Option<(usize, Vec3)>,
}

fn translation(s: &ParamSeeding, i: usize) -> Vec3 {
    let mut v = Vec3::zeros();
    for seed in s.get(i) {
        if let SurfaceSeed::Translate { velocity } = seed {
            v += *velocity;
        }
    }
    v
}

fn rotation(s: &ParamSeeding, i: usize) -> Vec3 {
    let mut omega = Vec3::zeros();
    for seed in s.get(i) {
        if let SurfaceSeed::Rotate { angular_velocity } = seed {
            omega += *angular_velocity;
        }
    }
    omega
}

impl Motion {
    pub(crate) fn new(
        b: &BRepSolid,
        ci: &CanonicalIndex,
        band: TangentBand,
        p: Point3,
    ) -> Result<Self, DiffError> {
        let support = |slot: u32| -> Result<_, DiffError> {
            let id = *ci
                .faces
                .get(slot as usize)
                .ok_or(FrozenError::RecipeOutOfRange)?;
            let i = b.topology.faces[id].surface_index;
            Ok((i, b.geometry.surfaces[i].as_ref()))
        };
        let [face, first, last] = band.faces;
        let (index, t) = support(face)?;
        let sphere = t.surface_type() == SurfaceKind::Sphere;
        let (center, axis) = if sphere {
            let a = crate::downcast::<SphereSurface>(t, SurfaceKind::Sphere)?;
            (a.center, *a.axis.as_ref())
        } else {
            let a = crate::downcast::<TorusSurface>(t, SurfaceKind::Torus)?;
            (a.center, *a.axis.as_ref())
        };
        let mut tilt = None;
        let mut end = |slot, weight| -> Result<_, DiffError> {
            let (i, other) = support(slot)?;
            if other.surface_type() == SurfaceKind::Cylinder {
                return Ok((i, None, weight));
            }
            let d = if other.surface_type() == SurfaceKind::Sphere {
                crate::downcast::<SphereSurface>(other, SurfaceKind::Sphere)?.center - center
            } else {
                if sphere {
                    tilt = Some((i, p - center));
                }
                crate::downcast::<TorusSurface>(other, SurfaceKind::Torus)?.center - center
            };
            if d.norm_squared() <= 1e-20 {
                return Err(FrozenError::RecipeOutOfRange.into());
            }
            Ok((i, Some(d), weight))
        };
        Ok(Self {
            axis,
            tangent: axis.cross(p - center),
            index,
            neighbors: [end(first, 1. - band.fraction)?, end(last, band.fraction)?],
            tilt,
        })
    }

    fn perpendicular(&self, v: Vec3) -> Vec3 {
        v - self.axis * self.axis.dot(v)
    }

    // d atan2 = (axis × offset) · d_offset / |offset|².
    // Linear interpolation in angle gives constant material weights.
    fn rate(&self, s: &ParamSeeding) -> f64 {
        let mut rate = 0.;
        let v = translation(s, self.index);
        for (i, d, w) in self.neighbors {
            rate += w * match d {
                Some(d) => self.axis.cross(d).dot(translation(s, i) - v) / d.norm_squared(),
                None => self.axis.dot(rotation(s, i)),
            };
        }
        for seed in s.get(self.index) {
            if let SurfaceSeed::Rotate { angular_velocity } = seed {
                rate -= self.axis.dot(*angular_velocity);
            }
        }
        rate
    }

    pub(crate) fn velocity(&self, s: &ParamSeeding) -> Vec3 {
        let mut v = self.tangent * self.rate(s);
        if let Some((i, d)) = self.tilt {
            v += self
                .perpendicular(rotation(s, i) - rotation(s, self.index))
                .cross(d);
        }
        v
    }

    pub(crate) fn pullback(&self, cots: &mut BTreeMap<usize, SurfaceCotangent>, force: Vec3) {
        let torque = force.dot(self.tangent);
        for (i, d, w) in self.neighbors {
            if let Some(d) = d {
                let f = self.axis.cross(d) * (w * torque / d.norm_squared());
                cots.entry(i).or_default().translate += f;
                cots.entry(self.index).or_default().translate -= f;
            } else {
                cots.entry(i).or_default().rotate += self.axis * (w * torque);
            }
        }
        if let Some((i, d)) = self.tilt {
            let f = self.perpendicular(d.cross(force));
            cots.entry(i).or_default().rotate += f;
            cots.entry(self.index).or_default().rotate -= f;
        }
        cots.entry(self.index).or_default().rotate -= self.axis * torque;
    }

    // The second-order lift already rejects angular seeds. Here the
    // axis is fixed and the centers and both radii may accelerate.
    pub(crate) fn second(&self, vel: &ParamSeeding, acc: &ParamSeeding, v: Vec3) -> Vec3 {
        let dc = translation(vel, self.index);
        let omega = self.rate(vel);
        let mut alpha = self.rate(acc);
        for (i, d, w) in self.neighbors {
            let Some(d) = d else { continue };
            let dv = translation(vel, i) - dc;
            alpha -= 2. * w * d.dot(dv) * self.axis.cross(d).dot(dv) / d.norm_squared().powi(2);
        }
        self.tangent * alpha + self.axis.cross((v - dc) * 2. + self.tangent * omega) * omega
    }
}
