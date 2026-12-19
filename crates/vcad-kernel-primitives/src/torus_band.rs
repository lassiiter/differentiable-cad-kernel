//! Material coordinates shared by circular sections of a ring torus.

use super::*;
use vcad_kernel_math::{Dir3, Point2};
use vcad_kernel_topo::FaceId;

/// Surface connecting the two complete rings of a retained torus band.
#[derive(Clone, Copy)]
pub enum BandClosure<'a> {
    /// Annular end face.
    Plane(&'a Plane),
    /// Outer cylindrical wall.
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
    fn coaxial(wall: &'a TorusSurface, cylinder: &'a CylinderSurface) -> Option<Self> {
        let axis = *wall.axis.as_ref();
        let delta = cylinder.center - wall.center;
        let r = wall.minor_radius;
        let height = cylinder.radius - wall.major_radius;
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
            middle: std::f64::consts::PI,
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
            || !t.faces.values().all(|f| {
                f.orientation == Orientation::Forward
                    && f.inner_loops.is_empty()
                    && t.loop_len(f.outer_loop) == 4
            })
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
        Some((Self::coaxial(torus, cylinder)?, a, b))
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
        let chart = Self::coaxial(wall, cylinder)?;
        let mut t = Topology::new();
        let mut g = GeometryStore::new();
        let torus = g.add_surface(Box::new(wall.clone()));
        let side = g.add_surface(Box::new(cylinder.clone()));
        let top = wall.evaluate(chart.uv(0., -1.));
        let bottom = wall.evaluate(chart.uv(0., 1.));
        let a = t.add_vertex(top);
        let b = t.add_vertex(bottom);
        // Increasing tube angle goes from the upper circle to the lower
        // one on the inner meridian. The outer wall returns to the top.
        let [upper, arc, lower, back, low, up, high, down] =
            [a, a, b, b, b, b, a, a].map(|v| t.add_half_edge(v));
        let meridian = t.add_loop(&[upper, arc, lower, back]);
        let strip = t.add_loop(&[low, up, high, down]);
        let f = t.add_face(meridian, torus, Orientation::Forward);
        let h = t.add_face(strip, side, Orientation::Forward);
        t.add_edge(upper, high);
        t.add_edge(lower, low);
        t.add_edge(arc, back);
        t.add_edge(up, down);
        for (p, closed) in [(top, true), (bottom, true), (top, false)] {
            let (center, radius, normal) = chart.circle(p, closed);
            g.add_curve_3d(Box::new(Circle3d::with_normal(
                center,
                radius,
                *normal.as_ref(),
            )));
        }
        g.add_curve_3d(Box::new(Line3d::from_points(bottom, top)));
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
