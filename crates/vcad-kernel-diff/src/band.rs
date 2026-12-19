//! Angular transport for intersecting and tangent torus bands and spherical sectors.
//! Fixed-UV lifting already differentiates the center, radii and frame.
//! Add the change of azimuth relative to that frame, including the
//! dependence on the neighboring centers.

use crate::{DiffError, ParamSeeding, SurfaceCotangent, SurfaceSeed};
use std::collections::BTreeMap;
use vcad_kernel_geom::{SphereSurface, SurfaceKind, TorusSurface};
use vcad_kernel_math::{Point3, Vec3};
use vcad_kernel_primitives::{BRepSolid, BandClosure, TorusBand};
use vcad_kernel_tessellate::frozen::{CanonicalIndex, FrozenError, NodeRecipe, TangentBand};

pub(crate) fn coordinates(recipe: NodeRecipe) -> (u32, f64, f64) {
    match recipe {
        NodeRecipe::SurfaceUv { face, u, v } => (face, u, v),
        NodeRecipe::AxialTorus { face, uv, .. } => (face, uv.x, uv.y),
        NodeRecipe::TangentBand(b) => (b.faces[0], b.uv.x, b.uv.y),
        _ => unreachable!("parametric sample required"),
    }
}

// For a transverse trim the end ray is rotated away from the
// center line by a signed angle beta. Differentiate
// d² + a² - 2 d a cos(beta) = b², where a and b are section radii.
#[derive(Clone, Copy)]
struct CutAngle {
    d: f64,
    a: f64,
    cos: f64,
    sin: f64,
    tube_cos: f64,
    // Partial derivatives in distance, first radius, second radius.
    grad: [f64; 3],
}

impl CutAngle {
    fn new(a: &TorusSurface, b: &TorusSurface, v: f64, sign: i8) -> Result<Self, DiffError> {
        let d = (b.center - a.center).norm();
        let tube_cos = v.cos();
        let a = a.major_radius + a.minor_radius * tube_cos;
        let b = b.major_radius + b.minor_radius * tube_cos;
        let cos = (d * d + (a - b) * (a + b)) / (2. * d * a);
        let sin = f64::from(sign) * (1. - cos * cos).sqrt();
        let denom = d * a * sin;
        if !denom.is_finite() || denom.abs() < 1e-14 {
            return Err(FrozenError::RecipeOutOfRange.into());
        }
        Ok(Self {
            d,
            a,
            cos,
            sin,
            tube_cos,
            grad: [(a * cos - d) / denom, (d * cos - a) / denom, b / denom],
        })
    }

    fn speeds(&self, s: &ParamSeeding, i: usize, j: usize, offset: Vec3) -> [f64; 3] {
        let radius = |slot| {
            s.get(slot)
                .iter()
                .map(|seed| match seed {
                    SurfaceSeed::TorusMajorRadius { rate } => *rate,
                    SurfaceSeed::TorusMinorRadius { rate } => *rate * self.tube_cos,
                    _ => 0.,
                })
                .sum()
        };
        [
            offset.dot(translation(s, j) - translation(s, i)) / self.d,
            radius(i),
            radius(j),
        ]
    }

    fn rate(&self, [d, a, b]: [f64; 3]) -> f64 {
        self.grad[0] * d + self.grad[1] * a + self.grad[2] * b
    }

    // Quadratic terms only. Motion::rate(acc) already accounts for
    // parameter accelerations, including center and radius changes.
    fn curvature(&self, speed: [f64; 3], relative: Vec3) -> f64 {
        let [d, a, b] = speed;
        let omega = self.rate(speed);
        let q = d * d + a * a - b * b - 2. * d * a * self.cos
            + 2. * (d * self.a + self.d * a) * self.sin * omega
            + self.d * self.a * self.cos * omega * omega;
        self.grad[0] * (relative.norm_squared() - d * d) / self.d - q / (self.d * self.a * self.sin)
    }
}

pub(crate) struct Motion {
    cuts: [Option<CutAngle>; 2],
    axis: Vec3,
    radius_vector: Vec3,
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
    crate::lift::angular(s.get(i))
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
        let cut = |slot, sign| -> Result<_, DiffError> {
            if sign == 0 {
                return Ok(None);
            }
            let a = crate::downcast::<TorusSurface>(t, SurfaceKind::Torus)?;
            let b = crate::downcast::<TorusSurface>(support(slot)?.1, SurfaceKind::Torus)?;
            Ok(Some(CutAngle::new(a, b, band.uv.y, sign)?))
        };
        let cuts = [cut(first, band.branches[0])?, cut(last, band.branches[1])?];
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
            cuts,
            axis,
            radius_vector: p - center,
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
        for ((i, d, w), cut) in self.neighbors.into_iter().zip(self.cuts) {
            if let (Some(offset), Some(c)) = (d, cut) {
                rate += w * c.rate(c.speeds(s, self.index, i, offset));
            }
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
        for ((i, d, w), cut) in self.neighbors.into_iter().zip(self.cuts) {
            if let Some(d) = d {
                let mut f = self.axis.cross(d) * (w * torque / d.norm_squared());
                if let Some(c) = cut {
                    f += d * (w * torque * c.grad[0] / c.d);
                    for (slot, g) in [(self.index, c.grad[1]), (i, c.grad[2])] {
                        let out = cots.entry(slot).or_default();
                        out.torus_major += g * w * torque;
                        out.torus_minor += g * w * torque * c.tube_cos;
                    }
                }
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

    // The lifted point already moves with its own frame. Replace
    // that frame's contribution by transport with the material frame:
    // follow the neighboring torus tilt on spheres and interpolate
    // the endpoint spins about the moving axis on both kinds.
    pub(crate) fn second(&self, vel: &ParamSeeding, acc: &ParamSeeding, v: Vec3) -> Vec3 {
        let dc = translation(vel, self.index);
        let own = rotation(vel, self.index);
        let own_a = rotation(acc, self.index);
        let carrier = self.tilt.map_or(self.index, |(i, _)| i);
        let w = rotation(vel, carrier);
        let a = rotation(acc, carrier);
        let axis_v = w.cross(self.axis);
        let spin = self.rate(vel) + self.axis.dot(own - w);
        let mut spin_a = self.rate(acc) + self.axis.dot(own_a - a) - axis_v.dot(w);
        for ((i, d, weight), cut) in self.neighbors.into_iter().zip(self.cuts) {
            let Some(d) = d else {
                spin_a += weight * axis_v.dot(rotation(vel, i));
                continue;
            };
            let dv = translation(vel, i) - dc;
            if let Some(c) = cut {
                spin_a += weight * c.curvature(c.speeds(vel, self.index, i, d), dv);
            }
            let n2 = d.norm_squared();
            spin_a += weight
                * (axis_v - self.axis * (2. * d.dot(dv) / n2))
                    .cross(d)
                    .dot(dv)
                / n2;
        }
        let material = w + self.axis * spin;
        let material_a = a + axis_v * spin + self.axis * spin_a;
        let r = self.radius_vector;
        let local_v = v - dc - own.cross(r);
        (material_a - own_a).cross(r) + material.cross(material.cross(r)) - own.cross(own.cross(r))
            + (material - own).cross(local_v * 2.)
    }
}

#[derive(Clone, Copy)]
enum ClosureMotion {
    Plane { n: Vec3, offset: Vec3 },
    Cylinder { sign: f64 },
}

/// Shared by all nodes of one evaluation. Resolve the supporting faces,
/// frame and chord once, even for a highly refined meridian grid.
pub(crate) struct AxialFrame {
    closure: ClosureMotion,
    wall: usize,
    cap: usize,
    axis: Vec3,
    x: Vec3,
    y: Vec3,
    radius: f64,
    height: f64,
    span: f64,
}

impl AxialFrame {
    pub(crate) fn new(b: &BRepSolid) -> Option<Self> {
        let (c, wall, cap) = TorusBand::from_solid(&b.topology, &b.geometry)?;
        let t = c.wall;
        let axis = *t.axis.as_ref();
        let x = *t.ref_dir.as_ref();
        let radius = t.minor_radius;
        let closure = match c.closure {
            BandClosure::Plane(p) => ClosureMotion::Plane {
                n: *p.normal_dir.as_ref(),
                offset: p.origin - t.center,
            },
            BandClosure::Cylinder(_) => ClosureMotion::Cylinder {
                sign: if c.is_bore() { -1. } else { 1. },
            },
        };
        Some(Self {
            closure,
            wall: b.topology.faces[wall].surface_index,
            cap: b.topology.faces[cap].surface_index,
            axis,
            x,
            y: axis.cross(x),
            radius,
            height: c.height,
            span: ((radius - c.height) * (radius + c.height)).sqrt(),
        })
    }

    fn tube_rate(&self, s: &ParamSeeding) -> f64 {
        s.get(self.wall)
            .iter()
            .map(|seed| match seed {
                SurfaceSeed::TorusMinorRadius { rate } => *rate,
                _ => 0.,
            })
            .sum()
    }

    // h = -r cos(alpha). For a cylindrical closure h = ±(C - R).
    fn rate(&self, s: &ParamSeeding) -> f64 {
        let dh = match self.closure {
            ClosureMotion::Cylinder { sign } => {
                let mut speed = 0.;
                for seed in s.get(self.cap) {
                    if let SurfaceSeed::CylinderRadius { rate } = seed {
                        speed += *rate;
                    }
                }
                for seed in s.get(self.wall) {
                    if let SurfaceSeed::TorusMajorRadius { rate } = seed {
                        speed -= *rate;
                    }
                }
                sign * speed
            }
            ClosureMotion::Plane { n, offset } => {
                n.dot(translation(s, self.cap) - translation(s, self.wall))
                    + n.cross(offset).dot(rotation(s, self.cap))
            }
        };
        (dh - self.height * self.tube_rate(s) / self.radius) / self.span
    }

    pub(crate) fn at(&self, uv: vcad_kernel_math::Point2, fraction: f64) -> AxialMotion<'_> {
        let (su, cu) = uv.x.sin_cos();
        let (sv, cv) = uv.y.sin_cos();
        let ray = self.x * cu + self.y * su;
        AxialMotion {
            frame: self,
            tangent: (self.axis * cv - ray * sv) * self.radius,
            radial: (ray * cv + self.axis * sv) * self.radius,
            fraction,
        }
    }
}

/// Additional motion along the tube meridian. The fixed-UV lift already
/// accounts for changes of support, orientation and both radii.
pub(crate) struct AxialMotion<'a> {
    frame: &'a AxialFrame,
    tangent: Vec3,
    radial: Vec3,
    fraction: f64,
}

impl AxialMotion<'_> {
    pub(crate) fn velocity(&self, s: &ParamSeeding) -> Vec3 {
        self.tangent * (self.fraction * self.frame.rate(s))
    }

    pub(crate) fn pullback(&self, cots: &mut BTreeMap<usize, SurfaceCotangent>, force: Vec3) {
        let g = self.fraction * force.dot(self.tangent) / self.frame.span;
        let cap = cots.entry(self.frame.cap).or_default();
        match self.frame.closure {
            ClosureMotion::Cylinder { sign } => {
                cap.radius += sign * g;
                cots.entry(self.frame.wall).or_default().torus_major -= sign * g;
            }
            ClosureMotion::Plane { n, offset } => {
                cap.translate += n * g;
                cap.rotate += n.cross(offset) * g;
                cots.entry(self.frame.wall).or_default().translate -= n * g;
            }
        }
        cots.entry(self.frame.wall).or_default().torus_minor -=
            g * self.frame.height / self.frame.radius;
    }

    pub(crate) fn second(&self, vel: &ParamSeeding, acc: &ParamSeeding) -> Vec3 {
        let curvature = match self.frame.closure {
            ClosureMotion::Cylinder { .. } => 0.,
            ClosureMotion::Plane { n, offset } => {
                let omega = rotation(vel, self.frame.cap);
                let dn = omega.cross(n);
                let relative = translation(vel, self.frame.cap) - translation(vel, self.frame.wall);
                2. * dn.dot(relative) + omega.cross(dn).dot(offset)
            }
        };
        let dr = self.frame.tube_rate(vel) / self.frame.radius;
        let da = self.frame.rate(vel);
        let dda = self.frame.rate(acc) - 2. * dr * da
            + (curvature + self.frame.height * da * da) / self.frame.span;
        let dv = self.fraction * da;
        self.tangent * (self.fraction * dda + 2. * dr * dv)
            + rotation(vel, self.frame.wall).cross(self.tangent) * (2. * dv)
            - self.radial * (dv * dv)
    }
}
