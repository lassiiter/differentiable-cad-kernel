//! The planar fillet builders are generic over [`Scalar`]. The same
//! expressions place a blend from plain coordinates and from dual numbers.
//! Topology, welding, winding and feasibility always follow the real parts.

use solidgrad_brep::BRepSolid;
use solidgrad_geom::{CylinderSurface, Plane, SphereSurface, Surface};
use solidgrad_math::{Dir3, Point3, Scalar, Vec3};
use solidgrad_topo::VertexId;

/// Sharp input geometry in the scalar a fillet is evaluated with.
/// A [`BRepSolid`] is its own `f64` stock.
pub trait Stock<S: Scalar> {
    /// Position of a stock vertex.
    fn point(&self, vertex: VertexId) -> tang::Point3<S>;
    /// The plane stored at a surface index, or `None` for another surface.
    fn plane(&self, surface: usize) -> Option<Plane<S>>;
}

impl Stock<f64> for BRepSolid {
    fn point(&self, vertex: VertexId) -> Point3 {
        self.topology.vertices[vertex].point
    }
    fn plane(&self, surface: usize) -> Option<Plane> {
        self.geometry.surfaces.get(surface)?.as_any().downcast_ref().cloned()
    }
}

/// One surface of a filleted solid in the builder's scalar.
#[derive(Debug, Clone)]
pub enum BlendSurface<S = f64> {
    /// A trimmed stock wall or a flat corner patch.
    Plane(Plane<S>),
    /// A rolling cylinder along an edge.
    Cylinder(CylinderSurface<S>),
    /// A corner octant.
    Sphere(SphereSurface<S>),
}

impl<S: Scalar> BlendSurface<S> {
    /// The surface stored in the solid, with derivatives dropped.
    pub fn value(&self) -> Box<dyn Surface> {
        match self {
            Self::Plane(p) => Box::new(Plane {
                origin: value(p.origin),
                x_dir: value_dir(p.x_dir),
                y_dir: value_dir(p.y_dir),
                normal_dir: value_dir(p.normal_dir),
            }),
            Self::Cylinder(c) => Box::new(CylinderSurface {
                center: value(c.center),
                axis: value_dir(c.axis),
                ref_dir: value_dir(c.ref_dir),
                radius: c.radius.to_f64(),
            }),
            Self::Sphere(s) => Box::new(SphereSurface {
                center: value(s.center),
                radius: s.radius.to_f64(),
                ref_dir: value_dir(s.ref_dir),
                axis: value_dir(s.axis),
            }),
        }
    }
}

/// A filleted solid and its surfaces by index in the builder's scalar.
#[derive(Debug, Clone)]
pub struct Blend<S = f64> {
    /// The constructed solid.
    pub body: BRepSolid,
    /// `surfaces[i]` evaluates to `body.geometry.surfaces[i]`.
    pub surfaces: Vec<BlendSurface<S>>,
}

pub(crate) fn value<S: Scalar>(p: tang::Point3<S>) -> Point3 {
    Point3::new(p.x.to_f64(), p.y.to_f64(), p.z.to_f64())
}

pub(crate) fn value_vec<S: Scalar>(v: tang::Vec3<S>) -> Vec3 {
    Vec3::new(v.x.to_f64(), v.y.to_f64(), v.z.to_f64())
}

fn value_dir<S: Scalar>(d: tang::Dir3<S>) -> Dir3 {
    Dir3::new_unchecked(value_vec(*d.as_ref()))
}
