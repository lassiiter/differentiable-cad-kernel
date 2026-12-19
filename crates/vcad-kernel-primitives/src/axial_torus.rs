//! Material chart for a ring torus clipped by one perpendicular plane.

use super::*;
use vcad_kernel_math::{Dir3, Point2};
use vcad_kernel_topo::FaceId;

/// A retained torus sector and the annular cap shared by both of its rims.
#[derive(Clone, Copy)]
pub struct AxialTorus<'a> {
    /// Unchanged support of the parent torus.
    pub wall: &'a TorusSurface,
    /// Original cutting plane. Its outward normal points to the discarded part.
    pub cap: &'a Plane,
    /// Plane offset from the torus center in the outward direction.
    pub height: f64,
    /// Half the retained angle around the minor circle.
    pub half_angle: f64,
    /// Tube angle opposite the outward normal.
    pub middle: f64,
}

impl<'a> AxialTorus<'a> {
    /// Require a transverse section and a regular tube with a central hole.
    pub fn new(wall: &'a TorusSurface, cap: &'a Plane) -> Option<Self> {
        let n = *cap.normal_dir.as_ref();
        let axis = *wall.axis.as_ref();
        let height = -cap.signed_distance(&wall.center);
        let r = wall.minor_radius;
        let eps = 1e-8 * wall.major_radius.max(1.);
        if !(r - height.abs() > eps
            && wall.major_radius - r > eps
            && axis.cross(n).norm() <= 64. * f64::EPSILON)
        {
            return None;
        }
        Some(Self {
            wall,
            cap,
            height,
            half_angle: (-height / r).acos(),
            middle: -std::f64::consts::FRAC_PI_2 * axis.dot(n).signum(),
        })
    }

    /// Recognize only an intact material chart. Topological edits clear this flag.
    pub fn from_solid(t: &Topology, g: &'a GeometryStore) -> Option<(Self, FaceId, FaceId)> {
        if !t.material_rims || t.faces.len() != 2 || t.vertices.len() != 2 {
            return None;
        }
        let (wall, a) = t.faces.iter().find(|(_, f)| f.inner_loops.is_empty())?;
        let (cap, b) = t.faces.iter().find(|(_, f)| f.inner_loops.len() == 1)?;
        let chart = Self::new(
            g.surfaces[a.surface_index].as_any().downcast_ref()?,
            g.surfaces[b.surface_index].as_any().downcast_ref()?,
        )?;
        Some((chart, wall, cap))
    }

    /// Opposite side of this section. Preserve the tool origin and u axis
    /// so applying this operation twice recovers the exact source frame.
    pub fn opposite_cap(self) -> Plane {
        Plane {
            origin: self.cap.origin,
            x_dir: self.cap.x_dir,
            y_dir: -self.cap.y_dir,
            normal_dir: -self.cap.normal_dir,
        }
    }

    /// Circle center on the torus axis, independent of the plane's UV origin.
    pub fn center(self) -> Point3 {
        self.wall.center + self.height * *self.cap.normal_dir.as_ref()
    }

    /// The material fraction runs from -1 to 1 along the retained arc.
    pub fn uv(self, u: f64, fraction: f64) -> Point2 {
        Point2::new(u, self.middle + fraction * self.half_angle)
    }

    /// Build two faces sharing two closed edges. The third edge is a
    /// meridian traversed twice by the torus, once in each direction.
    pub fn build(self) -> BRepSolid {
        let mut topology = Topology::new();
        let mut geometry = GeometryStore::new();
        let wall = geometry.add_surface(Box::new(self.wall.clone()));
        let cap = geometry.add_surface(Box::new(self.cap.clone()));
        let p = self.wall.evaluate(self.uv(0., -1.));
        let q = self.wall.evaluate(self.uv(0., 1.));
        let a = topology.add_vertex(p);
        let b = topology.add_vertex(q);
        let [lo, up, hi, down, back_lo, back_hi] =
            [a, a, b, b, a, b].map(|v| topology.add_half_edge(v));
        let band = topology.add_loop(&[lo, up, hi, down]);
        let face = topology.add_face(band, wall, Orientation::Forward);
        let (outer, inner) = if self.middle < 0. {
            (back_hi, back_lo)
        } else {
            (back_lo, back_hi)
        };
        let outside = topology.add_loop(&[outer]);
        let inside = topology.add_loop(&[inner]);
        let disk = topology.add_face(outside, cap, Orientation::Forward);
        topology.add_inner_loop(disk, inside);
        let axis = *self.wall.axis.as_ref();
        let x = *self.wall.ref_dir.as_ref();
        for (edge, twin, point, normal) in [(lo, back_lo, p, axis), (hi, back_hi, q, -axis)] {
            topology.add_edge(edge, twin);
            geometry.add_curve_3d(Box::new(Circle3d::with_normal(
                self.center(),
                (point - self.center()).norm(),
                normal,
            )));
        }
        topology.add_edge(up, down);
        geometry.add_curve_3d(Box::new(Circle3d::with_normal(
            self.wall.center + self.wall.major_radius * x,
            self.wall.minor_radius,
            x.cross(axis),
        )));
        let shell = topology.add_shell(vec![face, disk], ShellType::Outer);
        let solid_id = topology.add_solid(shell);
        topology.material_rims = true;
        BRepSolid {
            topology,
            geometry,
            solid_id,
        }
    }

    /// Circular edge support in the orientation of the canonical half-edge.
    pub fn edge(self, p: Point3, closed: bool) -> (Point3, f64, Dir3) {
        let axis = *self.wall.axis.as_ref();
        let x = *self.wall.ref_dir.as_ref();
        if closed {
            let radius = (p - self.center()).norm();
            let sign = (radius - self.wall.major_radius).signum() * self.middle.signum();
            (self.center(), radius, Dir3::new_normalize(axis * sign))
        } else {
            (
                self.wall.center + self.wall.major_radius * x,
                self.wall.minor_radius,
                Dir3::new_normalize(x.cross(axis)),
            )
        }
    }
}
