//! Material coordinates shared by circular sections of a ring torus.

use super::*;
use vcad_kernel_math::{Dir3, Point2};
use vcad_kernel_topo::FaceId;

/// Surface connecting the two complete rings of a retained torus band.
#[derive(Clone, Copy)]
pub enum BandClosure<'a> {
    /// Annular end face.
    Plane(&'a Plane),
    /// Cylindrical wall facing outward on an intersection and inward on a bore.
    Cylinder(&'a CylinderSurface),
}

/// A regular torus patch between two circles of latitude.
#[derive(Clone, Copy)]
pub struct TorusBand<'a> {
    /// Original torus frame, including the azimuth of its seam.
    pub wall: &'a TorusSurface,
    /// Second support, in its original material frame.
    pub closure: BandClosure<'a>,
    /// Signed offset of the cutting chord from the tube center.
    pub height: f64,
    /// Half the retained arc angle in a meridian section.
    pub half_angle: f64,
    middle: f64,
}

impl<'a> TorusBand<'a> {
    fn coaxial(
        wall: &'a TorusSurface,
        cylinder: &'a CylinderSurface,
        inward: bool,
    ) -> Option<Self> {
        let axis = *wall.axis.as_ref();
        let delta = cylinder.center - wall.center;
        let r = wall.minor_radius;
        let offset = cylinder.radius - wall.major_radius;
        let height = if inward { -offset } else { offset };
        let scale = wall.major_radius.max(1.);
        if !(wall.major_radius - r > 1e-8 * scale
            && r - height.abs() > 1e-8 * scale
            && axis.cross(*cylinder.axis.as_ref()).norm() <= 64. * f64::EPSILON
            && delta.cross(axis).norm() <= 128. * f64::EPSILON * scale)
        {
            return None;
        }
        Some(Self {
            wall,
            closure: BandClosure::Cylinder(cylinder),
            height,
            half_angle: (-height / r).acos(),
            middle: if inward { 0. } else { std::f64::consts::PI },
        })
    }

    /// Recognize only complete material bands. Later trims invalidate the chart.
    pub fn from_solid(t: &Topology, g: &'a GeometryStore) -> Option<(Self, FaceId, FaceId)> {
        if !t.material_rims || t.faces.len() != 2 || t.vertices.len() != 2 {
            return None;
        }
        if let Some((c, wall, cap)) = AxialTorus::from_solid(t, g) {
            return Some((
                Self {
                    wall: c.wall,
                    closure: BandClosure::Plane(c.cap),
                    height: c.height,
                    half_angle: c.half_angle,
                    middle: c.middle,
                },
                wall,
                cap,
            ));
        }
        if t.edges.len() != 4
            || !t
                .faces
                .values()
                .all(|f| f.inner_loops.is_empty() && t.loop_len(f.outer_loop) == 4)
        {
            return None;
        }
        let (a, torus) = t.faces.iter().find_map(|(id, f)| {
            Some((
                id,
                g.surfaces[f.surface_index]
                    .as_any()
                    .downcast_ref::<TorusSurface>()?,
            ))
        })?;
        let (b, cylinder) = t.faces.iter().find_map(|(id, f)| {
            Some((
                id,
                g.surfaces[f.surface_index]
                    .as_any()
                    .downcast_ref::<CylinderSurface>()?,
            ))
        })?;
        if t.faces[a].orientation != Orientation::Forward {
            return None;
        }
        let inward = t.faces[b].orientation == Orientation::Reversed;
        Some((Self::coaxial(torus, cylinder, inward)?, a, b))
    }

    /// The outer meridian closes against the inside wall of a bore.
    pub fn is_bore(self) -> bool {
        matches!(self.closure, BandClosure::Cylinder(_)) && self.middle == 0.
    }

    /// Fixed azimuth and signed fraction of the retained meridian.
    pub fn uv(self, u: f64, fraction: f64) -> Point2 {
        Point2::new(u, self.middle + fraction * self.half_angle)
    }

    /// Keep the material inside the infinite coaxial cylinder. Finite tools
    /// must certify clearance from both ends before using this construction.
    pub fn inside_cylinder(
        wall: &'a TorusSurface,
        cylinder: &'a CylinderSurface,
    ) -> Option<BRepSolid> {
        Self::trim_cylinder(wall, cylinder, false)
    }

    /// Bore the ring with an infinite coaxial cylinder. Finite tools must
    /// clear the entire torus on both ends before using this construction.
    pub fn outside_cylinder(
        wall: &'a TorusSurface,
        cylinder: &'a CylinderSurface,
    ) -> Option<BRepSolid> {
        Self::trim_cylinder(wall, cylinder, true)
    }

    fn trim_cylinder(
        wall: &'a TorusSurface,
        cylinder: &'a CylinderSurface,
        inward: bool,
    ) -> Option<BRepSolid> {
        let chart = Self::coaxial(wall, cylinder, inward)?;
        let mut t = Topology::new();
        let mut g = GeometryStore::new();
        let torus = g.add_surface(Box::new(wall.clone()));
        let side = g.add_surface(Box::new(cylinder.clone()));
        // Increasing tube angle runs down the inner meridian and up the
        // outer one. Reversing the side face keeps the support frame intact.
        let start = wall.evaluate(chart.uv(0., -1.));
        let end = wall.evaluate(chart.uv(0., 1.));
        let a = t.add_vertex(start);
        let b = t.add_vertex(end);
        let [first, arc, last, back, last_twin, line, first_twin, ret] =
            [a, a, b, b, b, b, a, a].map(|v| t.add_half_edge(v));
        let meridian = t.add_loop(&[first, arc, last, back]);
        let strip = t.add_loop(&[last_twin, line, first_twin, ret]);
        let f = t.add_face(meridian, torus, Orientation::Forward);
        let sense = if inward {
            Orientation::Reversed
        } else {
            Orientation::Forward
        };
        let h = t.add_face(strip, side, sense);
        t.add_edge(first, first_twin);
        t.add_edge(last, last_twin);
        t.add_edge(arc, back);
        t.add_edge(line, ret);
        for (p, closed) in [(start, true), (end, true), (start, false)] {
            let (center, radius, normal) = chart.circle(p, closed);
            g.add_curve_3d(Box::new(Circle3d::with_normal(
                center,
                radius,
                *normal.as_ref(),
            )));
        }
        g.add_curve_3d(Box::new(Line3d::from_points(end, start)));
        let shell = t.add_shell(vec![f, h], ShellType::Outer);
        let solid_id = t.add_solid(shell);
        t.material_rims = true;
        Some(BRepSolid {
            topology: t,
            geometry: g,
            solid_id,
        })
    }

    /// Canonical circle for a closed rim or the curved meridian seam.
    /// The cylindrical generator is a separate straight edge.
    pub fn circle(self, p: Point3, closed: bool) -> (Point3, f64, Dir3) {
        let axis = *self.wall.axis.as_ref();
        let x = *self.wall.ref_dir.as_ref();
        if closed {
            let z = (p - self.wall.center).dot(axis);
            let center = self.wall.center + z * axis;
            let sign = match self.closure {
                BandClosure::Cylinder(_) if self.is_bore() => -z.signum(),
                BandClosure::Cylinder(_) => z.signum(),
                BandClosure::Plane(_) => {
                    ((p - center).norm() - self.wall.major_radius).signum() * self.middle.signum()
                }
            };
            (
                center,
                (p - center).norm(),
                Dir3::new_normalize(axis * sign),
            )
        } else {
            (
                self.wall.center + self.wall.major_radius * x,
                self.wall.minor_radius,
                Dir3::new_normalize(x.cross(axis)),
            )
        }
    }
}
