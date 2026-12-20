//! A material coordinate for the regular, single-loop cylinder trim.
//! In the interior hold the height fraction between the two support
//! extrema fixed. At a turning point use a meridian instead (seam.rs).

use crate::{ParamSeeding, SurfaceSeed};
use vcad_kernel_geom::CylinderSurface;
use vcad_kernel_math::{Point3, Vec3};
use vcad_kernel_primitives::BRepSolid;

#[derive(Debug, Clone, Copy)]
pub(crate) struct Station {
    pub walls: [usize; 2],
    pub fraction: f64,
}

impl Station {
    fn cylinders<'a>(self, body: &'a BRepSolid) -> [&'a CylinderSurface; 2] {
        self.walls.map(|i| {
            body.geometry.surfaces[i]
                .as_any()
                .downcast_ref()
                .expect("verified crossing wall")
        })
    }

    pub fn normal(self, body: &BRepSolid) -> Vec3 {
        let [a, b] = self.cylinders(body);
        let n = a.axis.as_ref().cross(*b.axis.as_ref());
        n * (b.center - a.center).dot(n).signum()
    }

    // n·(p - f ca - (1-f) cb) = f ra - (1-f) rb.
    // n is perpendicular to both axes. Project n' onto each axis
    // separately, using n'·a = -n·(omega_a × a).
    pub fn terms(self, body: &BRepSolid, p: &Point3) -> [(usize, Vec3, Vec3, f64); 2] {
        let n = self.normal(body);
        let [a, b] = self.cylinders(body);
        let f = self.fraction;
        let arm = (*p - a.center) * f + (*p - b.center) * (1. - f);
        let rotation = |axis: Vec3| axis.cross(n) * arm.dot(axis);
        [
            (self.walls[0], n * f, rotation(*a.axis.as_ref()), f),
            (
                self.walls[1],
                n * (1. - f),
                rotation(*b.axis.as_ref()),
                f - 1.,
            ),
        ]
    }

    pub fn rate(self, body: &BRepSolid, p: &Point3, seeds: &ParamSeeding) -> f64 {
        self.terms(body, p)
            .into_iter()
            .map(|(i, t, w, r)| {
                seeds
                    .get(i)
                    .iter()
                    .map(|s| match *s {
                        SurfaceSeed::Translate { velocity } => t.dot(velocity),
                        SurfaceSeed::Rotate { angular_velocity } => w.dot(angular_velocity),
                        SurfaceSeed::CylinderRadius { rate } => r * rate,
                        _ => 0.,
                    })
                    .sum::<f64>()
            })
            .sum()
    }

    pub fn acceleration(
        self,
        body: &BRepSolid,
        p: &Point3,
        dp: Vec3,
        v: &ParamSeeding,
        a: &ParamSeeding,
    ) -> f64 {
        let n = self.normal(body);
        let mut arm = Vec3::zeros();
        let mut drift = dp;
        let mut dn = Vec3::zeros();
        let cylinders = self.cylinders(body);
        let axes = self.walls.map(|i| {
            let axis = *body.geometry.surfaces[i]
                .as_any()
                .downcast_ref::<CylinderSurface>()
                .unwrap()
                .axis
                .as_ref();
            let w = crate::lift::angular(v.get(i));
            let da = w.cross(axis);
            dn -= axis * n.dot(da);
            (axis, da, w.cross(da))
        });
        // The angular acceleration terms are already included in
        // rate(a). Only the quadratic part of n'' is needed here.
        let mut ddn = -n * dn.norm_squared();
        for j in 0..2 {
            let (axis, da, dda) = axes[j];
            ddn -= axis * (2. * dn.dot(da) + n.dot(dda));
            let weight = if j == 0 {
                self.fraction
            } else {
                1. - self.fraction
            };
            arm += (*p - cylinders[j].center) * weight;
            for s in v.get(self.walls[j]) {
                if let SurfaceSeed::Translate { velocity } = *s {
                    drift -= velocity * weight;
                }
            }
        }
        self.rate(body, p, a) - ddn.dot(arm) - 2. * dn.dot(drift)
    }
}
