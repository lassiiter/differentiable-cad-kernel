//! Surface-surface intersection (SSI) for analytic surfaces.
//!
//! Computes the intersection curve between two parametric surfaces.
//! For analytic surface pairs (Plane, Cylinder, Cone, Sphere), many
//! intersections have known closed-form solutions.

use vcad_kernel_geom::{
    BilinearSurface, Circle3d, ConeSurface, CylinderSurface, Line3d, Plane, SphereSurface, Surface,
    SurfaceKind, TorusSurface,
};
use vcad_kernel_math::{Dir3, Point2, Point3};

/// Typed error for surface-surface intersection failures.
///
/// These conditions used to be hard failures on the SSI path; in the browser
/// any panic poisons the WASM instance, so they are now plain values that
/// propagate through the boolean pipeline and surface as a clean error at
/// the FFI boundary.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SsiError {
    /// A surface's reported [`SurfaceKind`] does not match its concrete
    /// type, so the analytic intersection routine for the pair cannot run.
    /// This is a kernel invariant violation: downstream splitters dispatch
    /// on the reported kind, so falling back to sampling a surface that
    /// misreports its kind would risk silently wrong geometry.
    SurfaceKindMismatch {
        /// Reported kind of the first surface of the pair.
        a: SurfaceKind,
        /// Reported kind of the second surface of the pair.
        b: SurfaceKind,
    },
    /// No supported intersection routine could resolve this candidate pair.
    Uncertified {
        /// Kind of the first surface.
        a: SurfaceKind,
        /// Kind of the second surface.
        b: SurfaceKind,
    },
}

impl std::fmt::Display for SsiError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            SsiError::SurfaceKindMismatch { a, b } => write!(
                f,
                "surface-surface intersection failed for pair {a:?} × {b:?}: \
                 a surface's reported kind does not match its concrete type"
            ),
            SsiError::Uncertified { a, b } => {
                write!(
                    f,
                    "uncertified surface-surface intersection for {a:?} × {b:?}"
                )
            }
        }
    }
}

impl std::error::Error for SsiError {}

/// Build the mismatch error for a surface pair.
fn kind_mismatch(a: &dyn Surface, b: &dyn Surface) -> SsiError {
    SsiError::SurfaceKindMismatch {
        a: a.surface_type(),
        b: b.surface_type(),
    }
}

/// Result of a surface-surface intersection.
#[derive(Debug, Clone)]
pub enum IntersectionCurve {
    /// No intersection.
    Empty,
    /// Single point of tangency.
    Point(Point3),
    /// Line intersection (e.g. plane-plane).
    Line(Line3d),
    /// Two parallel line intersections (e.g. plane parallel to cylinder axis).
    TwoLines(Line3d, Line3d),
    /// Circle intersection (e.g. plane-sphere, sphere-sphere).
    Circle(Circle3d),
    /// Two circles, e.g. a coaxial cylinder and sphere, or the concentric
    /// boundaries of a ring torus section perpendicular to its axis.
    /// These are support curves. A solid cut also requires trimming and sewing.
    TwoCircles(Circle3d, Circle3d),
    /// A circle together with the exact closed polyline (no repeated end
    /// point) the face it splits must realize it on. Never returned by
    /// [`intersect_surfaces`]: the pipeline builds it for the sphere side of
    /// a coaxial cylinder × sphere crossing, where the cylinder wall puts
    /// the circle on its own frozen columns and a sphere sampling the circle
    /// on its usual raw grid could never sew to it.
    Ring(Circle3d, Vec<Point3>),
    /// Sampled polyline for complex intersections.
    Sampled(Vec<Point3>),
    /// Two disjoint sampled curves — the typical output for two perpendicular
    /// cylinders of equal radius, whose intersection is the Steinmetz pair of
    /// ellipses. Each `Vec<Point3>` is a single closed polyline; the pipeline
    /// expands `TwoSampled` into two independent `Sampled` splits, mirroring
    /// the way `TwoLines` is unfolded.
    TwoSampled(Vec<Point3>, Vec<Point3>),
}

/// Compute the intersection of two surfaces.
///
/// Dispatches to specialized routines based on surface type, with a
/// best-effort grid sampler for unsupported pairs.
pub fn intersect_surfaces(a: &dyn Surface, b: &dyn Surface) -> Result<IntersectionCurve, SsiError> {
    intersect_with_mode(a, b, SsiMode::BestEffort)
}

#[derive(Clone, Copy)]
pub(crate) enum SsiMode {
    BestEffort,
    Exact,
}

pub(crate) fn intersect_with_mode(
    a: &dyn Surface,
    b: &dyn Surface,
    mode: SsiMode,
) -> Result<IntersectionCurve, SsiError> {
    let fallback = |samples| match mode {
        SsiMode::BestEffort => Ok(marching_ssi(a, b, samples)),
        SsiMode::Exact => Err(SsiError::Uncertified {
            a: a.surface_type(),
            b: b.surface_type(),
        }),
    };
    let torus_section = |p: &Plane, t: &TorusSurface| {
        let reach = crate::bbox::torus_extent(t, *p.normal_dir.as_ref());
        let distance = p.signed_distance(&t.center).abs();
        let scale = (t.center - p.origin).norm() + t.major_radius + t.minor_radius;
        if distance > reach + 32.0 * f64::EPSILON * scale {
            return Ok(IntersectionCurve::Empty);
        }
        match mode {
            // A closed ring has coincident endpoints. The current toroidal
            // splitter drops that cut and cannot sew the annular cap. An
            // oblique sampled crossing is not certified either.
            SsiMode::Exact => Err(SsiError::Uncertified {
                a: a.surface_type(),
                b: b.surface_type(),
            }),
            SsiMode::BestEffort => Ok(plane_torus(p, t)),
        }
    };
    let cylinder_sphere = |c: &CylinderSurface, s: &SphereSurface| {
        if matches!(mode, SsiMode::Exact) {
            let offset = s.center - c.center;
            let distance = offset.cross(*c.axis.as_ref()).norm();
            let tol = 1e-9 * offset.norm().max(c.radius).max(s.radius).max(1.0);
            if (distance - c.radius).abs() > s.radius + tol {
                return Ok(IntersectionCurve::Empty);
            }
        }
        coaxial_cylinder_sphere(c, s).map_or_else(|| fallback(16), Ok)
    };
    match (a.surface_type(), b.surface_type()) {
        (SurfaceKind::Plane, SurfaceKind::Plane) => match (downcast_plane(a), downcast_plane(b)) {
            (Some(pa), Some(pb)) => Ok(plane_plane(pa, pb)),
            _ => Err(kind_mismatch(a, b)),
        },
        (SurfaceKind::Plane, SurfaceKind::Sphere) => {
            match (downcast_plane(a), downcast_sphere(b)) {
                (Some(p), Some(s)) => Ok(plane_sphere(p, s)),
                _ => Err(kind_mismatch(a, b)),
            }
        }
        (SurfaceKind::Sphere, SurfaceKind::Plane) => {
            match (downcast_sphere(a), downcast_plane(b)) {
                (Some(s), Some(p)) => Ok(plane_sphere(p, s)),
                _ => Err(kind_mismatch(a, b)),
            }
        }
        (SurfaceKind::Plane, SurfaceKind::Cylinder) => {
            match (downcast_plane(a), downcast_cylinder(b)) {
                (Some(p), Some(c)) => Ok(plane_cylinder(p, c)),
                _ => Err(kind_mismatch(a, b)),
            }
        }
        (SurfaceKind::Cylinder, SurfaceKind::Plane) => {
            match (downcast_cylinder(a), downcast_plane(b)) {
                (Some(c), Some(p)) => Ok(plane_cylinder(p, c)),
                _ => Err(kind_mismatch(a, b)),
            }
        }
        (SurfaceKind::Plane, SurfaceKind::Cone) => match (downcast_plane(a), downcast_cone(b)) {
            (Some(p), Some(c)) => Ok(plane_cone(p, c)),
            _ => Err(kind_mismatch(a, b)),
        },
        (SurfaceKind::Cone, SurfaceKind::Plane) => match (downcast_cone(a), downcast_plane(b)) {
            (Some(c), Some(p)) => Ok(plane_cone(p, c)),
            _ => Err(kind_mismatch(a, b)),
        },
        (SurfaceKind::Sphere, SurfaceKind::Sphere) => {
            match (downcast_sphere(a), downcast_sphere(b)) {
                (Some(sa), Some(sb)) => Ok(sphere_sphere(sa, sb)),
                _ => Err(kind_mismatch(a, b)),
            }
        }
        (SurfaceKind::Cylinder, SurfaceKind::Cylinder) => {
            match (downcast_cylinder(a), downcast_cylinder(b)) {
                (Some(ca), Some(cb)) => cylinder_cylinder(ca, cb).map_or_else(|| fallback(64), Ok),
                _ => Err(kind_mismatch(a, b)),
            }
        }
        (SurfaceKind::Cylinder, SurfaceKind::Sphere) => {
            match (downcast_cylinder(a), downcast_sphere(b)) {
                (Some(c), Some(s)) => cylinder_sphere(c, s),
                _ => Err(kind_mismatch(a, b)),
            }
        }
        (SurfaceKind::Sphere, SurfaceKind::Cylinder) => {
            match (downcast_sphere(a), downcast_cylinder(b)) {
                (Some(s), Some(c)) => cylinder_sphere(c, s),
                _ => Err(kind_mismatch(a, b)),
            }
        }
        // Torus intersections
        (SurfaceKind::Plane, SurfaceKind::Torus) => match (downcast_plane(a), downcast_torus(b)) {
            (Some(p), Some(t)) => torus_section(p, t),
            _ => Err(kind_mismatch(a, b)),
        },
        (SurfaceKind::Torus, SurfaceKind::Plane) => match (downcast_torus(a), downcast_plane(b)) {
            (Some(t), Some(p)) => torus_section(p, t),
            _ => Err(kind_mismatch(a, b)),
        },
        (SurfaceKind::Cylinder, SurfaceKind::Torus)
        | (SurfaceKind::Torus, SurfaceKind::Cylinder)
        | (SurfaceKind::Sphere, SurfaceKind::Torus)
        | (SurfaceKind::Torus, SurfaceKind::Sphere)
        | (SurfaceKind::Torus, SurfaceKind::Torus)
        | (SurfaceKind::BSpline, _)
        | (_, SurfaceKind::BSpline) => fallback(64),
        // BilinearSurface (from sweep) — approximate as plane for fast analytic SSI
        (SurfaceKind::Bilinear, _) => match downcast_bilinear(a) {
            Some(bl) => match bl.to_approximate_plane() {
                Some(plane) => intersect_with_mode(&plane, b, mode),
                // Degenerate patch with no plane approximation — sample.
                None => fallback(16),
            },
            None => Err(kind_mismatch(a, b)),
        },
        (_, SurfaceKind::Bilinear) => match downcast_bilinear(b) {
            Some(bl) => match bl.to_approximate_plane() {
                Some(plane) => intersect_with_mode(a, &plane, mode),
                None => fallback(16),
            },
            None => Err(kind_mismatch(a, b)),
        },
        _ => fallback(16),
    }
}

// =============================================================================
// Downcasting helpers (safe via as_any())
// =============================================================================

fn downcast_plane(s: &dyn Surface) -> Option<&Plane> {
    s.as_any().downcast_ref::<Plane>()
}

fn downcast_sphere(s: &dyn Surface) -> Option<&SphereSurface> {
    s.as_any().downcast_ref::<SphereSurface>()
}

fn downcast_cylinder(s: &dyn Surface) -> Option<&CylinderSurface> {
    s.as_any().downcast_ref::<CylinderSurface>()
}

fn downcast_cone(s: &dyn Surface) -> Option<&ConeSurface> {
    s.as_any().downcast_ref::<ConeSurface>()
}

fn downcast_torus(s: &dyn Surface) -> Option<&TorusSurface> {
    s.as_any().downcast_ref::<TorusSurface>()
}

fn downcast_bilinear(s: &dyn Surface) -> Option<&BilinearSurface> {
    s.as_any().downcast_ref::<BilinearSurface>()
}

// =============================================================================
// Plane-Plane intersection
// =============================================================================

/// Intersection of two planes.
///
/// - Parallel + distinct → Empty
/// - Parallel + coincident → Empty (coincident faces handled in classification)
/// - Non-parallel → Line along the cross product of normals
///
/// Uses exact orient3d predicate to robustly detect coincident planes.
fn plane_plane(a: &Plane, b: &Plane) -> IntersectionCurve {
    use vcad_kernel_math::predicates::{orient3d, Sign};

    let n1 = a.normal_dir;
    let n2 = b.normal_dir;

    // Direction of intersection line = n1 × n2
    let dir = n1.as_ref().cross(n2.as_ref());
    let dir_len = dir.norm();

    if dir_len < 1e-12 {
        // Planes are parallel - use exact predicate to check if coincident
        // Generate points on each plane and test coplanarity
        let p1 = a.origin;
        let p2 = a.origin + a.x_dir.into_inner();
        let p3 = a.origin + a.y_dir.into_inner();
        let p4 = b.origin;

        // If all 4 points are coplanar (orient3d returns zero), planes are coincident
        let sign = orient3d(&p1, &p2, &p3, &p4);
        if sign == Sign::Zero {
            // Coincident — treat as empty for boolean purposes
            // (coincident faces are handled in classification, not SSI)
            return IntersectionCurve::Empty;
        }

        // Parallel but distinct
        return IntersectionCurve::Empty;
    }

    // Find a point on the intersection line.
    // Solve the system: n1 · p = d1, n2 · p = d2
    // We pick the point closest to the origin by solving in the plane
    // perpendicular to dir.
    let d1 = n1.as_ref().dot(a.origin.to_vec());
    let d2 = n2.as_ref().dot(b.origin.to_vec());

    let n1n1 = n1.as_ref().dot(n1.as_ref());
    let n1n2 = n1.as_ref().dot(n2.as_ref());
    let n2n2 = n2.as_ref().dot(n2.as_ref());

    let det = n1n1 * n2n2 - n1n2 * n1n2;
    if det.abs() < 1e-15 {
        return IntersectionCurve::Empty;
    }

    let c1 = (d1 * n2n2 - d2 * n1n2) / det;
    let c2 = (d2 * n1n1 - d1 * n1n2) / det;

    let origin = Point3::from(c1 * n1.into_inner() + c2 * n2.into_inner());

    IntersectionCurve::Line(Line3d {
        origin,
        direction: dir,
    })
}

// =============================================================================
// Plane-Sphere intersection
// =============================================================================

/// Intersection of a plane and a sphere.
///
/// - Distance > radius → Empty
/// - Distance = radius → Point (tangent)
/// - Distance < radius → Circle
fn plane_sphere(plane: &Plane, sphere: &SphereSurface) -> IntersectionCurve {
    let dist = plane.signed_distance(&sphere.center);
    let abs_dist = dist.abs();

    if abs_dist > sphere.radius + 1e-9 {
        return IntersectionCurve::Empty;
    }

    if (abs_dist - sphere.radius).abs() < 1e-9 {
        // Tangent — single point
        let point = sphere.center - dist * plane.normal_dir.into_inner();
        return IntersectionCurve::Point(point);
    }

    // Circle
    let circle_radius = (sphere.radius * sphere.radius - dist * dist).sqrt();
    let circle_center = sphere.center - dist * plane.normal_dir.into_inner();

    IntersectionCurve::Circle(Circle3d::with_normal(
        circle_center,
        circle_radius,
        *plane.normal_dir.as_ref(),
    ))
}

// =============================================================================
// Plane-Cylinder intersection
// =============================================================================

/// Sample count for a sampled ellipse (oblique plane × cylinder) so the
/// polyline's chordal sag stays under ~1e-3 mm on the cylinder of radius `r`.
/// `n = π / acos(1 − sag/r)`, clamped to [64, 512].
///
/// The target is finer than `split::arc_segments` (5e-3) because the torr
/// A1 sliver case fails at that coarser value — trim boundaries derived
/// from this polyline need the extra accuracy. Sample count feeds band
/// vertex count and hence result triangle count, so this is not free;
/// `MAX_BOUNDARY_PROBES` in `classify` is what keeps classification cost
/// from scaling with it.
pub(crate) fn ellipse_samples(r: f64) -> usize {
    // NOTE: must stay in lockstep with split::arc_segments' SAG — SSI
    // polylines and canonical rings share vertices only at equal density.
    const SAG: f64 = 1e-3;
    let n = if r > SAG {
        let arg = (1.0 - SAG / r).clamp(-1.0, 1.0);
        (std::f64::consts::PI / arg.acos()).ceil() as usize
    } else {
        64
    };
    n.clamp(64, 512)
}

/// Intersection of a plane and a cylinder.
///
/// Three cases:
/// - Plane parallel to axis → 0, 1, or 2 lines
/// - Plane perpendicular to axis → Circle (or ellipse, but we approximate)
/// - General angle → Ellipse (we return sampled points)
fn plane_cylinder(plane: &Plane, cyl: &CylinderSurface) -> IntersectionCurve {
    let n = plane.normal_dir;
    let axis = cyl.axis;

    let cos_angle = n.as_ref().dot(axis.as_ref()).abs();

    if cos_angle < 1e-12 {
        // Plane is parallel to cylinder axis
        // Distance from cylinder axis to plane
        let axis_point = cyl.center;
        let dist = plane.signed_distance(&axis_point).abs();

        if dist > cyl.radius + 1e-9 {
            return IntersectionCurve::Empty;
        }

        if (dist - cyl.radius).abs() < 1e-9 {
            // Tangent — single line
            let closest =
                axis_point - plane.signed_distance(&axis_point) * plane.normal_dir.into_inner();
            return IntersectionCurve::Line(Line3d {
                origin: closest,
                direction: *axis.as_ref(),
            });
        }

        // Two parallel lines
        // Project axis onto plane, find the two points at distance=radius from axis
        let axis_on_plane =
            axis_point - plane.signed_distance(&axis_point) * plane.normal_dir.into_inner();

        // Handle the case where axis lies in the plane (dist ≈ 0)
        let offset = axis_on_plane - axis_point;
        let offset_len = offset.norm();

        // Find the direction perpendicular to both the plane normal and axis
        // This is the direction along which the intersection lines are offset from the axis
        let perp = if offset_len < 1e-12 {
            // Axis lies in plane - the perpendicular direction is axis × normal
            let perp = axis.as_ref().cross(plane.normal_dir.as_ref());
            if perp.norm() < 1e-12 {
                return IntersectionCurve::Empty;
            }
            perp.normalize()
        } else {
            // Normal case - perpendicular is the direction from axis to axis_on_plane
            // crossed with axis to get the tangent direction
            let offset_dir = offset / offset_len;
            offset_dir.cross(axis.as_ref()).normalize()
        };

        let lateral = (cyl.radius * cyl.radius - dist * dist).sqrt();

        let p1 = Point3::from(axis_on_plane.to_vec() + lateral * perp);
        let p2 = Point3::from(axis_on_plane.to_vec() - lateral * perp);

        // Sort the two lines deterministically so ordering doesn't depend on
        // cross-product sign (which flips with cylinder axis orientation).
        // Use lexicographic comparison on the origin coordinates.
        let (origin_a, origin_b) = {
            let cmp =
                p1.x.partial_cmp(&p2.x)
                    .unwrap_or(std::cmp::Ordering::Equal)
                    .then(p1.y.partial_cmp(&p2.y).unwrap_or(std::cmp::Ordering::Equal))
                    .then(p1.z.partial_cmp(&p2.z).unwrap_or(std::cmp::Ordering::Equal));
            if cmp == std::cmp::Ordering::Greater {
                (p2, p1)
            } else {
                (p1, p2)
            }
        };

        // Return both lines in deterministic order
        IntersectionCurve::TwoLines(
            Line3d {
                origin: origin_a,
                direction: *axis.as_ref(),
            },
            Line3d {
                origin: origin_b,
                direction: *axis.as_ref(),
            },
        )
    } else if (cos_angle - 1.0).abs() < 1e-12 {
        // Plane is perpendicular to cylinder axis → Circle
        let dist_along_axis =
            (plane.origin - cyl.center).dot(axis.as_ref()) / axis.as_ref().dot(axis.as_ref());
        let circle_center = cyl.center + dist_along_axis * axis.as_ref();

        // Align circle parameterization with the cylinder's ref_dir/y_dir
        // so that the circle's coordinate frame is consistent regardless of
        // plane normal orientation. Use the plane normal as the circle normal,
        // but derive x_dir from the cylinder's ref_dir.
        let circle_normal = *n.as_ref();
        let x_dir = cyl.ref_dir;
        let y_dir = Dir3::new_normalize(cyl.y_dir());
        IntersectionCurve::Circle(Circle3d {
            center: circle_center,
            radius: cyl.radius,
            x_dir,
            y_dir,
            normal: Dir3::new_normalize(circle_normal),
        })
    } else {
        // General case — ellipse. Sample densely enough that the polyline's
        // chordal sag stays below classification/probe tolerances: with a
        // fixed 64 samples a 45mm-radius ellipse deviates ~0.07mm from the
        // true curve, which places trim boundaries visibly inside the real
        // intersection (the torr A1/A2 trim-overshoot family). Target the
        // same sag the splitter's `arc_segments` uses.
        let n_samples = ellipse_samples(cyl.radius);
        let mut points = Vec::with_capacity(n_samples);

        for i in 0..n_samples {
            let angle = 2.0 * std::f64::consts::PI * i as f64 / n_samples as f64;
            let (sin_a, cos_a) = angle.sin_cos();
            let ref_dir = cyl.ref_dir;
            let y_dir = axis.as_ref().cross(ref_dir.as_ref());

            // Point on the cylinder surface at angle `a`, arbitrary height
            let radial = cyl.radius * (cos_a * ref_dir.into_inner() + sin_a * y_dir);
            let p_on_cyl_base = cyl.center + radial;

            // Find height where this radial line intersects the plane
            // P = p_on_cyl_base + t * axis
            // plane.normal · P = plane.normal · plane.origin
            let denom = n.as_ref().dot(axis.as_ref());
            if denom.abs() < 1e-15 {
                continue;
            }
            let t = (plane.origin - p_on_cyl_base).dot(n.as_ref()) / denom;
            let intersection_point = p_on_cyl_base + t * axis.into_inner();
            points.push(intersection_point);
        }

        if points.is_empty() {
            IntersectionCurve::Empty
        } else {
            // Close the loop explicitly: the ellipse is periodic, and a
            // polyline that stops one sample short of its start makes every
            // downstream trim whose inside-interval runs through the seam
            // end at the last sample — up to a full sample step (~1 mm)
            // away from the face boundary it should land on.
            let first = points[0];
            points.push(first);
            IntersectionCurve::Sampled(points)
        }
    }
}

// =============================================================================
// Plane-Cone intersection
// =============================================================================

/// Intersection of a plane and a cone.
///
/// Three cases:
/// - Plane perpendicular to cone axis → Circle (common case for cone base caps)
/// - Plane parallel to cone axis → Two lines (tangent-like case)
/// - General angle → Conic section (ellipse, parabola, hyperbola) — use sampling
fn plane_cone(plane: &Plane, cone: &ConeSurface) -> IntersectionCurve {
    let n = plane.normal_dir;
    let axis = cone.axis;

    let cos_angle = n.as_ref().dot(axis.as_ref()).abs();

    // Plane passing through the apex: the intersection is not a conic but
    // 0, 1, or 2 straight rulings through the apex (e.g. a box side plane
    // containing the cone axis). The marching fallback yields v=0 for every
    // sample here (numer=0) and returns Empty, silently dropping the cut.
    // Include coordinate rounding along the normal. A proportional
    // geometric tolerance on the world position can swallow millimetres
    // of real separation under a common translation.
    let a = cone.apex;
    let p = plane.origin;
    let scale = n.x.abs() * (a.x.abs() + p.x.abs())
        + n.y.abs() * (a.y.abs() + p.y.abs())
        + n.z.abs() * (a.z.abs() + p.z.abs());
    let apex_dist = (p - a).dot(n.as_ref());
    if apex_dist.abs() < 1e-9 + 4. * f64::EPSILON * scale {
        return plane_through_apex_cone(plane, cone);
    }

    if (cos_angle - 1.0).abs() < 1e-12 {
        // Plane is perpendicular to cone axis → Circle
        // Distance along axis from apex to plane
        let apex_to_plane = (plane.origin - cone.apex).dot(axis.as_ref());

        // The cone parameterization: P(u,v) = apex + v * dir(u)
        // v > 0 is the physical cone surface; v < 0 is the phantom extension.
        // apex_to_plane tells the signed distance along the axis.
        // For the V parameter, v_param = apex_to_plane / cos(half_angle).
        // Only intersections where v_param > 0 are on the physical cone.
        let ca = cone.half_angle.cos();
        let v_param = apex_to_plane / ca;

        if v_param.abs() < 1e-12 {
            // Plane passes through the apex → Point
            return IntersectionCurve::Point(cone.apex);
        }

        if v_param < 0.0 {
            // Plane is on the phantom side of the cone (behind apex)
            return IntersectionCurve::Empty;
        }

        // Radius at this height
        let radius = apex_to_plane.abs() * cone.half_angle.tan();

        // Circle center is the projection of apex onto the plane along the axis
        let circle_center = cone.apex + apex_to_plane * axis.into_inner();

        IntersectionCurve::Circle(Circle3d::with_normal(circle_center, radius, *n.as_ref()))
    } else if cos_angle < 1e-12 {
        // Plane is parallel to cone axis
        // Use sampling for this case since computing the exact lines is complex.
        marching_ssi_cone_plane(plane, cone, 64)
    } else {
        // General case → conic section (ellipse, parabola, or hyperbola)
        // Use sampling with higher density for accuracy
        marching_ssi_cone_plane(plane, cone, 64)
    }
}

/// Intersection of a cone with a plane that passes through its apex.
///
/// Writing the ruling direction as
/// `dir(u) = cos(α)·axis + sin(α)·(cos(u)·ref + sin(u)·y)`, a ruling lies in
/// the plane iff `n·dir(u) = 0`, i.e. `A·cos(u) + B·sin(u) = -C` with
/// `A = sin(α)·(n·ref)`, `B = sin(α)·(n·y)`, `C = cos(α)·(n·axis)`.
/// With `R = √(A²+B²)`: no solution (`R < |C|`) → the plane meets the cone
/// only at the apex; one solution → a single tangent ruling; two solutions
/// → two rulings through the apex.
fn plane_through_apex_cone(plane: &Plane, cone: &ConeSurface) -> IntersectionCurve {
    let n = plane.normal_dir;
    let ca = cone.half_angle.cos();
    let sa = cone.half_angle.sin();
    let y_dir = cone.y_dir();

    let a = sa * n.as_ref().dot(cone.ref_dir.as_ref());
    let b = sa * n.as_ref().dot(y_dir);
    let c = ca * n.as_ref().dot(cone.axis.as_ref());
    let r = (a * a + b * b).sqrt();

    if r < c.abs() - 1e-12 {
        return IntersectionCurve::Point(cone.apex);
    }

    let ruling = |u: f64| -> Line3d {
        let (sin_u, cos_u) = u.sin_cos();
        let dir =
            ca * cone.axis.into_inner() + sa * (cos_u * cone.ref_dir.into_inner() + sin_u * y_dir);
        Line3d {
            origin: cone.apex,
            direction: dir,
        }
    };

    let phi = b.atan2(a);
    if r < c.abs() + 1e-12 {
        // Tangent: exactly one ruling, at cos(u - phi) = ±1.
        let u = if c <= 0.0 {
            phi
        } else {
            phi + std::f64::consts::PI
        };
        return IntersectionCurve::Line(ruling(u));
    }

    let delta = (-c / r).clamp(-1.0, 1.0).acos();
    let l1 = ruling(phi + delta);
    let l2 = ruling(phi - delta);

    // Deterministic ordering (mirrors plane_cylinder's TwoLines sort).
    let (d1, d2) = (l1.direction, l2.direction);
    let cmp =
        d1.x.partial_cmp(&d2.x)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then(d1.y.partial_cmp(&d2.y).unwrap_or(std::cmp::Ordering::Equal))
            .then(d1.z.partial_cmp(&d2.z).unwrap_or(std::cmp::Ordering::Equal));
    if cmp == std::cmp::Ordering::Greater {
        IntersectionCurve::TwoLines(l2, l1)
    } else {
        IntersectionCurve::TwoLines(l1, l2)
    }
}

/// Intersect an axial plane with the physical cone between two heights
/// measured from its apex along its axis. Returns one connected polyline
/// through the minimum-radius station or two disjoint open polylines.
/// An empty vector denotes separation. Unsupported or ill-conditioned
/// configurations return None so callers can retain the general path.
pub fn axial_cone_section(
    plane: &Plane,
    cone: &ConeSurface,
    low: f64,
    high: f64,
) -> Option<Vec<Vec<Point3>>> {
    let axis = *cone.axis.as_ref();
    let n = *plane.normal_dir.as_ref();
    let slope = cone.half_angle.tan();
    let offset = (plane.origin - cone.apex).dot(n);
    let d = offset.abs();
    if !(low >= 0. && low < high && high.is_finite() && slope > 0. && d > 1e-9)
        || n.dot(axis).abs() > 16. * f64::EPSILON
    {
        return None;
    }
    let end = high * slope / d;
    if end < 1. {
        return Some(Vec::new());
    }
    if end == 1. || !end.is_finite() {
        return None;
    }
    // In plane coordinates x^2 + d^2 = (slope * height)^2.
    // The two signs of x meet smoothly at t = 0.
    let side = axis.cross(n) * offset;
    let point = |t: f64| side * t.sinh() + axis * (d * t.cosh() / slope);
    let origin = cone.apex + n * offset;
    let segment = |a: f64, b: f64| {
        let mut points = vec![origin + point(a)];
        let mut stack = vec![(a, b)];
        while let Some((u, v)) = stack.pop() {
            // The tangent at the parameter midpoint is parallel to
            // this hyperbola's chord. Evaluate in the apex frame to
            // keep the sag test independent of the world translation.
            let m = (u + v) * 0.5;
            let delta = point(v) - point(u);
            let sag = (point(m) - point(u)).cross(delta).norm() / delta.norm();
            if !sag.is_finite() || points.len() + stack.len() > 4096 {
                return None;
            }
            if sag > 1e-4 {
                stack.push((m, v));
                stack.push((u, m));
            } else {
                points.push(origin + point(v));
            }
        }
        Some(points)
    };
    let b = end.acosh();
    let start = low * slope / d;
    if start <= 1. {
        let mut chain = segment(-b, 0.)?;
        chain.extend(segment(0., b)?.into_iter().skip(1));
        Some(vec![chain])
    } else {
        let a = start.acosh();
        Some(vec![segment(-b, -a)?, segment(a, b)?])
    }
}

/// Sample-based SSI for plane-cone using parameter sweep.
fn marching_ssi_cone_plane(
    plane: &Plane,
    cone: &ConeSurface,
    n_samples: usize,
) -> IntersectionCurve {
    let mut points = Vec::new();

    // A physical branch may straddle u=0. Start it after the
    // excluded angular interval so no chord bridges its asymptotes.
    let mut gap = 0;
    for i in 0..n_samples {
        let u = 2.0 * std::f64::consts::PI * i as f64 / n_samples as f64;

        // For each U, find V where the cone intersects the plane.
        // P(u, v) = apex + v * (cos(α) * axis + sin(α) * (cos(u) * ref_dir + sin(u) * y_dir))
        // We need: plane.normal · (P(u,v) - plane.origin) = 0
        // plane.normal · (apex - plane.origin) + v * plane.normal · dir(u) = 0
        let (sin_u, cos_u) = u.sin_cos();
        let ca = cone.half_angle.cos();
        let sa = cone.half_angle.sin();
        let y_dir = cone.y_dir();
        let dir_u =
            ca * cone.axis.into_inner() + sa * (cos_u * cone.ref_dir.into_inner() + sin_u * y_dir);

        let denom = plane.normal_dir.as_ref().dot(dir_u);
        if denom.abs() < 1e-15 {
            gap = points.len();
            continue;
        }

        let numer = (plane.origin - cone.apex).dot(plane.normal_dir.as_ref());
        let v = numer / denom;

        // Only consider points on the positive-v side of the cone
        if v > 1e-12 {
            let pt = cone.apex + v * dir_u;
            points.push(pt);
        } else {
            gap = points.len();
        }
    }
    points.rotate_left(gap);

    if points.is_empty() {
        IntersectionCurve::Empty
    } else {
        IntersectionCurve::Sampled(points)
    }
}

// =============================================================================
// Sphere-Sphere intersection
// =============================================================================

/// Intersection of two spheres.
///
/// - Distance > r1 + r2 → Empty (too far apart)
/// - Distance < |r1 - r2| → Empty (one inside other)
/// - Distance = r1 + r2 or |r1 - r2| → Point (tangent)
/// - Otherwise → Circle
fn sphere_sphere(a: &SphereSurface, b: &SphereSurface) -> IntersectionCurve {
    let ab = b.center - a.center;
    let d = ab.norm();

    if d < 1e-12 {
        // Concentric spheres
        if (a.radius - b.radius).abs() < 1e-9 {
            // Identical — coincident
            return IntersectionCurve::Empty;
        }
        return IntersectionCurve::Empty;
    }

    if d > a.radius + b.radius + 1e-9 {
        return IntersectionCurve::Empty; // too far apart
    }

    if d < (a.radius - b.radius).abs() - 1e-9 {
        return IntersectionCurve::Empty; // one inside other
    }

    // Check tangent cases
    if (d - a.radius - b.radius).abs() < 1e-9 {
        // External tangent
        let point = a.center + (a.radius / d) * ab;
        return IntersectionCurve::Point(point);
    }

    if (d - (a.radius - b.radius).abs()).abs() < 1e-9 {
        // Internal tangent
        let point = if a.radius > b.radius {
            a.center + (a.radius / d) * ab
        } else {
            a.center - (a.radius / d) * ab
        };
        return IntersectionCurve::Point(point);
    }

    // General case — circle
    // The intersection circle lies in a plane perpendicular to the line
    // connecting the centers. Its distance from center A is:
    // h = (d² + r1² - r2²) / (2d)
    let h = (d * d + a.radius * a.radius - b.radius * b.radius) / (2.0 * d);

    let circle_center = a.center + (h / d) * ab;
    let circle_radius = (a.radius * a.radius - h * h).max(0.0).sqrt();
    let normal = Dir3::new_normalize(ab);

    IntersectionCurve::Circle(Circle3d::with_normal(
        circle_center,
        circle_radius,
        *normal.as_ref(),
    ))
}

// =============================================================================
// Cylinder-Sphere intersection (coaxial)
// =============================================================================

/// Is the sphere centred on the cylinder's axis?
///
/// This is the one cylinder × sphere arrangement with a closed form the
/// splitters can consume (circles); every other one is a quartic space curve
/// and goes to the marching sampler.
pub(crate) fn cylinder_sphere_coaxial(c: &CylinderSurface, s: &SphereSurface) -> bool {
    let axis = c.axis.into_inner();
    let d = s.center - c.center;
    let off = d - axis * d.dot(axis);
    off.norm() <= 1e-9 * (1.0 + c.radius.abs().max(s.radius.abs()))
}

/// Intersection of a cylinder with a sphere centred on its axis, or `None`
/// when the sphere is off-axis (no closed form here).
///
/// With cylinder radius `r` and sphere radius `R`:
///
/// - `r > R` — the sphere sits inside the infinite cylinder: `Empty`.
/// - `r = R` — the surfaces are TANGENT along the sphere's great circle and
///   do not cross: `Empty`. Whatever split that circle needs comes from the
///   faces that really cross there (a capsule's cylinder cap cuts the ball
///   along it; the wall's own rim already is it).
/// - `r < R` — two circles of radius `r` at axial offsets `±√(R² − r²)` from
///   the sphere's centre.
fn coaxial_cylinder_sphere(c: &CylinderSurface, s: &SphereSurface) -> Option<IntersectionCurve> {
    if !cylinder_sphere_coaxial(c, s) {
        return None;
    }
    let (r, big_r) = (c.radius.abs(), s.radius.abs());
    if r >= big_r - 1e-9 * (1.0 + big_r) {
        return Some(IntersectionCurve::Empty);
    }
    let axis = c.axis.into_inner();
    let h = (big_r * big_r - r * r).sqrt();
    // Both circles share the cylinder's own frame, so every consumer samples
    // them at the same phase as the cylinder's rims.
    let circle = |offset: f64| Circle3d {
        center: s.center + offset * axis,
        radius: r,
        x_dir: c.ref_dir,
        y_dir: Dir3::new_normalize(axis.cross(c.ref_dir.as_ref())),
        normal: c.axis,
    };
    Some(IntersectionCurve::TwoCircles(circle(-h), circle(h)))
}

// =============================================================================
// Cylinder-Cylinder intersection
// =============================================================================

/// Two cylinders with parallel, distinct axes: the circle–circle intersection
/// of their cross-sections, extruded along the shared axis direction. A
/// counterbore breaking out into an off-axis bore is this case; returning
/// `Empty` here silently dropped the break-out generators, and the
/// difference came back as the unmodified target.
///
/// Tolerances are relative to the radii, not absolute coordinates, so the
/// answer does not change when both cylinders are translated.
pub(crate) fn parallel_cylinders(a: &CylinderSurface, b: &CylinderSurface) -> IntersectionCurve {
    let axis = *a.axis.as_ref();
    let delta = b.center - a.center;
    // Component of the centre offset perpendicular to the axis.
    let perp = delta - delta.dot(axis) * axis;
    let d = perp.norm();
    let (ra, rb) = (a.radius, b.radius);
    let tol = 1e-9 * ra.max(rb).max(1.0);
    if d < tol {
        return IntersectionCurve::Empty; // coaxial
    }
    if d > ra + rb + tol || d < (ra - rb).abs() - tol {
        return IntersectionCurve::Empty;
    }
    let u = perp / d;
    let w = axis.cross(u);
    let along = (ra * ra - rb * rb + d * d) / (2.0 * d);
    let h2 = ra * ra - along * along;
    let base = a.center + along * u;
    // Tangent or near-tangent contact (a fillet hugging a bore): the walls
    // touch along a generator but do not cross, so there is nothing to cut.
    // Splitting along sliver-close generators only manufactures slivers.
    let h = h2.max(0.0).sqrt();
    let depth = (ra + rb - d).min(d - (ra - rb).abs());
    if depth < 1e-3 * ra.min(rb) {
        return IntersectionCurve::Empty;
    }
    let (p1, p2) = (base + h * w, base - h * w);
    // Deterministic order, independent of axis sign.
    let key = |p: &Point3| (p.x, p.y, p.z);
    let (p1, p2) = if key(&p1) <= key(&p2) {
        (p1, p2)
    } else {
        (p2, p1)
    };
    IntersectionCurve::TwoLines(
        Line3d {
            origin: p1,
            direction: axis,
        },
        Line3d {
            origin: p2,
            direction: axis,
        },
    )
}

/// Analytic frame for the two intersection loops of perpendicular,
/// unequal cylinders: everything needed to evaluate a loop point at any
/// parameter `φ`, not just at the sampled polyline vertices. The exact-mode
/// partial-loop gate in the pipeline needs the true curve — a loop arc
/// shallower than the polyline's chord sag (a bore penetrating a side
/// blend by 0.0001 mm, against a 0.001 mm sag) is invisible to every
/// sample and chord probe.
pub(crate) struct PerpendicularLoops {
    /// Point on the small axis closest to the big axis.
    c: Point3,
    /// Big cylinder's axis (unit).
    ax_big: vcad_kernel_math::Vec3,
    /// Small cylinder's axis (unit).
    ax_small: vcad_kernel_math::Vec3,
    /// Common perpendicular of the axes (unit).
    e2: vcad_kernel_math::Vec3,
    /// Signed offset of the small axis from the big one along `e2`.
    d: f64,
    /// Small radius.
    r: f64,
    /// Big radius.
    rr: f64,
}

impl PerpendicularLoops {
    /// Frame for the pair, or `None` when the analytic loops do not exist
    /// (parallel or non-perpendicular axes, equal radii, or the small
    /// cylinder not passing wholly through the big one: `|d| + r > R`).
    pub(crate) fn new(a: &CylinderSurface, b: &CylinderSurface) -> Option<Self> {
        let (big, small) = if a.radius > b.radius { (a, b) } else { (b, a) };
        let (rr, r) = (big.radius, small.radius);
        if rr - r <= 1e-6 {
            return None;
        }
        let ax_big = *big.axis.as_ref();
        let ax_small = *small.axis.as_ref();
        if ax_big.dot(ax_small).abs() > 1e-6 {
            return None;
        }
        let e2 = ax_big.cross(ax_small);
        let e2 = e2 / e2.norm();
        let delta = small.center - big.center;
        let d = delta.dot(e2);
        if d.abs() + r > rr - 1e-9 * rr {
            return None;
        }
        let s0 = -delta.dot(ax_small);
        let c = small.center + s0 * ax_small;
        Some(Self {
            c,
            ax_big,
            ax_small,
            e2,
            d,
            r,
            rr,
        })
    }

    /// Loop point at parameter `phi`; `plus` selects the `+s` loop (the
    /// first of the [`IntersectionCurve::TwoSampled`] pair), otherwise the
    /// `-s` loop.
    pub(crate) fn point(&self, phi: f64, plus: bool) -> Point3 {
        let (sin_p, cos_p) = phi.sin_cos();
        let lateral = self.d + self.r * sin_p;
        let s = (self.rr * self.rr - lateral * lateral).max(0.0).sqrt();
        let ring = self.c + self.r * cos_p * self.ax_big + self.r * sin_p * self.e2;
        if plus {
            ring + s * self.ax_small
        } else {
            ring - s * self.ax_small
        }
    }

    /// Upper bound on `|dp/dφ|` over both loops, for interval pruning.
    /// `p'(φ)` is the ring derivative (magnitude `r`) plus `s'(φ)` along
    /// the small axis, with `|s'| = |d + r·sinφ|·r·|cosφ| / s(φ)` bounded
    /// by `r·(|d| + r) / s_min`. The bound grows without limit as the
    /// small cylinder approaches internal tangency (`|d| + r → R`, the
    /// loops pinch); callers must cap subdivision work in that regime.
    pub(crate) fn speed_bound(&self) -> f64 {
        let reach = self.d.abs() + self.r;
        let s_min = (self.rr * self.rr - reach * reach).max(0.0).sqrt();
        if s_min <= 0.0 {
            return f64::INFINITY;
        }
        self.r + self.r * reach / s_min
    }
}

/// Two ordered intersection rings for a smaller cylinder crossing
/// the stock. For inclined tools the caller must certify both spans
/// before routing these entire loops to the patch splitter.
pub(crate) fn crossing_cylinders(
    a: &CylinderSurface,
    b: &CylinderSurface,
) -> Option<IntersectionCurve> {
    crossing_rings(a, b, 1)
}

pub(crate) fn crossing_rings(
    a: &CylinderSurface,
    b: &CylinderSurface,
    refinement: usize,
) -> Option<IntersectionCurve> {
    let (big, small) = if a.radius > b.radius { (a, b) } else { (b, a) };
    let (rr, r) = (big.radius, small.radius);
    let frame = vcad_kernel_geom::DrillFrame::new(big, small)?;
    let d = frame.offset;
    // Keep the extrema used by the stock patch and the drill's periodic
    // seam on both analytic branches. Otherwise splitting the profile at
    // u=0 interpolates an axial coordinate between neighbouring samples,
    // leaving the seam vertices on the drill but off the stock.
    let n = ellipse_samples(r).next_multiple_of(4) * refinement;
    let step = std::f64::consts::TAU / n as f64;
    let seam = small.ref_dir.as_ref().dot(frame.y)
        .atan2(small.ref_dir.as_ref().dot(frame.meridian))
        .rem_euclid(std::f64::consts::TAU);
    // Near the closest approach, the axial half-chord scales as
    // sqrt(2 R (gap + r delta_phi²/2)). Resolve the angular width
    // sqrt(2 gap/r) with fixed dyadic stations on BOTH branches.
    // A continuous redistribution would move the material angles.
    let scale = (2. * (rr - d.abs() - r) / r).sqrt();
    let peak = if d >= 0. { n / 4 } else { 3 * n / 4 };
    let mut angles = Vec::with_capacity(n + 2);
    angles.push(0.);
    let mut stack = Vec::new();
    for i in 0..n {
        stack.push((i as f64, (i + 1) as f64, 0));
        while let Some((lo, hi, depth)) = stack.pop() {
            let mid = (lo + hi) * 0.5;
            let distance = (mid - peak as f64).abs() * step;
            if depth < 8 && 4. * (hi - lo) * step > scale.max(distance) {
                stack.push((mid, hi, depth + 1));
                stack.push((lo, mid, depth + 1));
            } else {
                angles.push(hi * step);
            }
        }
    }
    let index = angles.partition_point(|v| *v < seam);
    if index > 0
        && index < angles.len()
        && seam - angles[index - 1] > 1e-9
        && angles[index] - seam > 1e-9
    {
        angles.insert(index, seam);
    }
    let mut plus = Vec::with_capacity(angles.len());
    let mut minus = Vec::with_capacity(angles.len());
    for phi in angles {
        plus.push(frame.jet(phi, 1.).0);
        minus.push(frame.jet(phi, -1.).0);
    }
    Some(IntersectionCurve::TwoSampled(plus, minus))
}

/// Intersection of two cylinders.
///
/// Cases handled analytically:
/// - **Coaxial** → `Empty` (coincident-face logic in classification).
/// - **Parallel, distinct axes** → 0, 1 or 2 shared generators, see
///   [`parallel_cylinders`].
/// - **Perpendicular intersecting axes, equal radii** → two ellipses
///   (the Steinmetz curves). Emitted as `TwoSampled`. Each ellipse is a
///   closed polyline that, on cylinder A's surface, traces
///   `v = c_b ± r·cos(θ)` as θ sweeps `[0, 2π]`, where `c_b` is the height
///   of B's axis along A's axis. The two curves cross at the saddle points
///   `(u = π/2, v = c_b)` and `(u = 3π/2, v = c_b)`.
///
/// - **Perpendicular unequal radii** → two disjoint loops if the smaller
///   cylinder passes fully through the larger. See [`crossing_cylinders`].
///
/// Other geometries fall through to `marching_ssi`.
#[allow(clippy::similar_names)]
fn cylinder_cylinder(a: &CylinderSurface, b: &CylinderSurface) -> Option<IntersectionCurve> {
    use vcad_kernel_math::Vec3;

    let axis_a = a.axis.as_ref();
    let axis_b = b.axis.as_ref();
    let dot_ab = axis_a.dot(*axis_b);

    // Parallel axes: coaxial is handled by coincident-face logic; distinct
    // parallel axes meet in 0, 1 or 2 shared generators.
    if (1.0 - dot_ab.abs()).abs() < 1e-9 {
        return Some(parallel_cylinders(a, b));
    }

    // Two disjoint loops for a fully transverse smaller cylinder.
    // The equal-radius Steinmetz pair is handled separately below.
    if dot_ab.abs() <= 1e-6 && (a.radius - b.radius).abs() > 1e-6 {
        if let Some(curve) = crossing_cylinders(a, b) {
            return Some(curve);
        }
    }
    if dot_ab.abs() > 1e-6 || (a.radius - b.radius).abs() > 1e-6 {
        return None;
    }

    // Closest points on the two axis lines. With perpendicular axes
    // (dot_ab ≈ 0) the linear system simplifies: t along axis_a, s along
    // axis_b that minimise |c_a + t·axis_a − c_b − s·axis_b|² are
    // t = (c_b − c_a)·axis_a, s = (c_a − c_b)·axis_b.
    let cb_minus_ca = b.center - a.center;
    let t = cb_minus_ca.dot(*axis_a);
    let s = -cb_minus_ca.dot(*axis_b);
    let p_a = a.center + t * (*axis_a);
    let p_b = b.center + s * (*axis_b);
    let skew_distance = (p_a - p_b).norm();

    // Skew (axes don't actually intersect) — sample.
    if skew_distance > 1e-6 {
        return None;
    }

    // Perpendicular intersecting axes, equal radii. The SSI is two ellipses
    // on planes spanned by `axis_a ± axis_b`. Parametrise each on cylinder A:
    //
    //     point(θ) = p_intersect + r·cos(θ)·ref_a + r·sin(θ)·y_a ± r·cos(θ)·axis_a
    //
    // Here `ref_a` is a unit vector perpendicular to `axis_a` chosen along
    // `axis_b` (so v=0 in cylinder-B's frame ↔ θ=π/2 on cylinder-A's surface).
    let p_intersect = p_a;
    let r = a.radius;

    // Build the orthonormal frame on cylinder A that aligns its u-axis with
    // axis_b. ref_a points along axis_b (perpendicular to axis_a since the
    // axes are perpendicular). y_a = axis_a × ref_a closes the right-handed
    // frame. With this choice θ=0 on A's surface lies on B's axis line.
    let ref_a = Vec3::new(axis_b.x, axis_b.y, axis_b.z);
    let y_a = axis_a.cross(ref_a);

    let n_samples = 64;
    let mut curve_plus = Vec::with_capacity(n_samples + 1);
    let mut curve_minus = Vec::with_capacity(n_samples + 1);
    for i in 0..=n_samples {
        let theta = 2.0 * std::f64::consts::PI * i as f64 / n_samples as f64;
        let (sin_t, cos_t) = theta.sin_cos();
        // Lateral offset on A's surface at angle θ measured from axis_b.
        let lateral = r * cos_t * ref_a + r * sin_t * y_a;
        // Axial offset along axis_a: ±r·cos(θ).
        let axial = r * cos_t * (*axis_a);
        curve_plus.push(p_intersect + lateral + axial);
        curve_minus.push(p_intersect + lateral - axial);
    }

    Some(IntersectionCurve::TwoSampled(curve_plus, curve_minus))
}

// =============================================================================
// Plane-Torus intersection
// =============================================================================

/// Best-effort surface query. A perpendicular section of a ring torus
/// meets the meridian disk at two radial endpoints, or one at tangency.
fn plane_torus(plane: &Plane, torus: &TorusSurface) -> IntersectionCurve {
    let normal = *plane.normal_dir.as_ref();
    if normal.cross(*torus.axis.as_ref()).norm() > 32.0 * f64::EPSILON {
        return marching_ssi_torus_plane(plane, torus, 64);
    }

    let z = plane.signed_distance(&torus.center);
    let h = z.abs();
    let r = torus.minor_radius;
    let major = torus.major_radius;
    if h > r {
        return IntersectionCurve::Empty;
    }
    let center = torus.center - z * normal;
    let circle = |radius| Circle3d::with_normal(center, radius, normal);
    if h == r {
        return IntersectionCurve::Circle(circle(major));
    }
    // Factor the difference of squares to retain the gap near tangency.
    let delta = ((r - h) * (r + h)).sqrt();
    let outer = circle(major + delta);
    if major <= r {
        // Preserve the historical outer branch for non-ring tori.
        return IntersectionCurve::Circle(outer);
    }
    IntersectionCurve::TwoCircles(outer, circle(major - delta))
}

/// Sample-based SSI specifically for plane-torus using UV parameter sweep.
fn marching_ssi_torus_plane(
    plane: &Plane,
    torus: &TorusSurface,
    n_samples: usize,
) -> IntersectionCurve {
    let mut points = Vec::new();

    // Sweep through U parameter (around the main axis)
    for i in 0..n_samples {
        let u = 2.0 * std::f64::consts::PI * i as f64 / n_samples as f64;

        // For each U, find V values where the torus intersects the plane
        // P(u, v) is on plane when plane.normal · (P - plane.origin) = 0
        // This is a transcendental equation in v, so we sample and find crossings

        let mut prev_dist = None;
        let n_v = 32;

        for j in 0..=n_v {
            let v = 2.0 * std::f64::consts::PI * j as f64 / n_v as f64;
            let pt = torus.evaluate(Point2::new(u, v));
            let dist = plane.signed_distance(&pt);

            if let Some(prev_d) = prev_dist {
                // Check for sign change
                if prev_d * dist < 0.0 {
                    // Refine the crossing using bisection
                    let v_prev = 2.0 * std::f64::consts::PI * (j - 1) as f64 / n_v as f64;
                    let v_refined = refine_crossing_v(torus, plane, u, v_prev, v);
                    let pt_refined = torus.evaluate(Point2::new(u, v_refined));
                    points.push(pt_refined);
                }
            }
            prev_dist = Some(dist);
        }
    }

    if points.is_empty() {
        IntersectionCurve::Empty
    } else {
        IntersectionCurve::Sampled(points)
    }
}

/// Binary search to refine the V parameter where torus crosses plane.
fn refine_crossing_v(torus: &TorusSurface, plane: &Plane, u: f64, v_a: f64, v_b: f64) -> f64 {
    let mut lo = v_a;
    let mut hi = v_b;

    for _ in 0..20 {
        let mid = 0.5 * (lo + hi);
        let pt = torus.evaluate(Point2::new(u, mid));
        let dist = plane.signed_distance(&pt);
        let pt_lo = torus.evaluate(Point2::new(u, lo));
        let dist_lo = plane.signed_distance(&pt_lo);

        if dist_lo * dist < 0.0 {
            hi = mid;
        } else {
            lo = mid;
        }
    }

    0.5 * (lo + hi)
}

// =============================================================================
// General marching SSI for complex surface pairs
// =============================================================================

/// Best-effort proximity samples for legacy callers. The grid can miss
/// intersections and its point order does not establish curve connectivity.
fn marching_ssi(a: &dyn Surface, b: &dyn Surface, n_samples: usize) -> IntersectionCurve {
    let mut points = Vec::new();

    let ((u_min_a, u_max_a), (v_min_a, v_max_a)) = a.domain();
    // Clamp domains to reasonable bounds
    let u_min_a = u_min_a.max(-100.0);
    let u_max_a = u_max_a.min(100.0);
    let v_min_a = v_min_a.max(-100.0);
    let v_max_a = v_max_a.min(100.0);

    // Sample surface A and find closest points on surface B
    let n = n_samples;

    for i in 0..=n {
        let u = u_min_a + (u_max_a - u_min_a) * i as f64 / n as f64;
        for j in 0..=n {
            let v = v_min_a + (v_max_a - v_min_a) * j as f64 / n as f64;
            let pt_a = a.evaluate(Point2::new(u, v));

            // Find closest point on B to this point
            // Simple approach: check if distance is small
            let (closest_pt, dist) = closest_point_on_surface(b, &pt_a);

            if dist < 1e-3 {
                // Refine using Newton-Raphson or gradient descent
                let refined = refine_intersection_point(a, b, &pt_a, &closest_pt);
                if let Some(pt) = refined {
                    // Check for duplicates
                    let is_dup = points.iter().any(|p: &Point3| (*p - pt).norm() < 1e-6);
                    if !is_dup {
                        points.push(pt);
                    }
                }
            }
        }
    }

    if points.is_empty() {
        IntersectionCurve::Empty
    } else {
        // Sort points by some criterion to form a curve
        // For now, just return the sampled points
        IntersectionCurve::Sampled(points)
    }
}

/// Find the closest point on a surface to a given 3D point.
fn closest_point_on_surface(surface: &dyn Surface, target: &Point3) -> (Point3, f64) {
    let ((u_min, u_max), (v_min, v_max)) = surface.domain();
    let u_min = u_min.max(-100.0);
    let u_max = u_max.min(100.0);
    let v_min = v_min.max(-100.0);
    let v_max = v_max.min(100.0);

    let mut best_pt = Point3::origin();
    let mut best_dist = f64::INFINITY;

    let n = 16;
    for i in 0..=n {
        let u = u_min + (u_max - u_min) * i as f64 / n as f64;
        for j in 0..=n {
            let v = v_min + (v_max - v_min) * j as f64 / n as f64;
            let pt = surface.evaluate(Point2::new(u, v));
            let dist = (pt - target).norm();
            if dist < best_dist {
                best_dist = dist;
                best_pt = pt;
            }
        }
    }

    (best_pt, best_dist)
}

/// Refine an intersection point using iterative projection.
fn refine_intersection_point(
    _a: &dyn Surface,
    _b: &dyn Surface,
    pt_a: &Point3,
    pt_b: &Point3,
) -> Option<Point3> {
    // Simple approach: return midpoint if close enough
    let mid = Point3::new(
        0.5 * (pt_a.x + pt_b.x),
        0.5 * (pt_a.y + pt_b.y),
        0.5 * (pt_a.z + pt_b.z),
    );
    let dist = (pt_a - pt_b).norm();

    if dist < 1e-2 {
        Some(mid)
    } else {
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use vcad_kernel_math::Vec3;

    #[test]
    fn inclined_drill_has_two_closed_ordered_branches_in_a_placed_frame() {
        let z = Vec3::new(1., -2., 3.).normalize();
        let x = z.cross(Vec3::y()).normalize();
        let y = z.cross(x);
        let o = Point3::new(13., -17., 21.);
        let stock = CylinderSurface::with_axis(o - z * 8., z, 5.);
        for tilt in [-0.5_f64, -5e-7, 0., 5e-7, 0.5] {
            let (s, c) = tilt.sin_cos();
            let d = x * c + z * s;
            let tool = CylinderSurface::with_axis(o + y * 0.35 - d * 10., d, 1.5);
            for (a, b) in [(&stock, &tool), (&tool, &stock)] {
                let Some(IntersectionCurve::TwoSampled(plus, minus)) = crossing_cylinders(a, b) else {
                    panic!("missing intersection");
                };
                for (ring, sign) in [(plus, 1.), (minus, -1.)] {
                    assert!((ring[0] - *ring.last().unwrap()).norm() < 1e-10);
                    let mut turn = 0.;
                    for p in &ring {
                        assert!((*p - o).dot(x) * sign > 0.);
                        assert!((z.cross(*p - stock.center).norm() - 5.).abs() < 1e-10);
                        assert!((d.cross(*p - tool.center).norm() - 1.5).abs() < 1e-10);
                    }
                    for pair in ring.windows(2) {
                        let [p, q] = [pair[0], pair[1]].map(|u| d.cross(u - tool.center));
                        let delta = -d.dot(p.cross(q)).atan2(p.dot(q));
                        assert!(delta > 0. && delta < 0.1);
                        turn += delta;
                    }
                    assert!((turn - std::f64::consts::TAU).abs() < 1e-10);
                }
            }
        }
    }

    #[test]
    fn thin_transverse_drill_resolves_both_branches_at_fixed_angles() {
        let bar = CylinderSurface::with_axis(Point3::origin(), Vec3::z(), 5.);
        for side in [-1., 1.] {
            let sample = |radius| {
                let center = Point3::new(-7., side * 3.4999, 8.);
                let drill = CylinderSurface::with_axis(center, Vec3::x(), radius);
                let Some(IntersectionCurve::TwoSampled(a, b)) =
                    crossing_cylinders(&bar, &drill)
                else {
                    panic!("missing drill branches");
                };
                assert_eq!(a.len(), b.len());
                assert!(a.len() > ellipse_samples(radius).next_multiple_of(4) + 1);
                for (p, q) in a.iter().zip(&b) {
                    assert!(p.x > 0. && q.x < 0.);
                    assert!((p.x + q.x).abs() < 1e-10);
                    assert!((p.y - q.y).abs() < 1e-10 && (p.z - q.z).abs() < 1e-10);
                    assert!((p.x.hypot(p.y) - 5.).abs() < 1e-10);
                    assert!(((p.y - center.y).hypot(p.z - center.z) - radius).abs() < 1e-10);
                }
                a.iter().map(|p| (p.y - center.y).atan2(p.z - center.z)).collect::<Vec<_>>()
            };
            let a = sample(1.5 - 5e-6);
            let b = sample(1.5 + 5e-6);
            assert_eq!(a.len(), b.len());
            assert!(a.iter().zip(b).all(|(x, y)| (x - y).abs() < 1e-10));
        }
    }

    #[test]
    fn displaced_cone_sections_stay_ordered_and_on_the_band() {
        for t in [0., 1e8, 1e10] {
            let mut cone = ConeSurface::new(0.25_f64.atan());
            cone.apex = Point3::new(t, -t, t);
            cone.ref_dir = Dir3::new_normalize(Vec3::y());
            let axial = |d| Plane::new(Point3::new(t, -t + d, t), Vec3::x(), Vec3::z());
            assert!(matches!(plane_cone(&axial(0.), &cone), IntersectionCurve::TwoLines(..)));
            for d in [0.01, 5., -5.] {
                let plane = axial(d);
                let IntersectionCurve::Sampled(pts) = plane_cone(&plane, &cone) else {
                    panic!("displaced plane collapsed to rulings at {t}");
                };
                assert!(pts.windows(2).all(|p| p[0].x > p[1].x)
                    || pts.windows(2).all(|p| p[0].x < p[1].x));
                let spans = axial_cone_section(&plane, &cone, 48., 104.).unwrap();
                assert_eq!(spans.len(), 2);
                for span in spans {
                    let mut ends = [span.first().unwrap().z-t, span.last().unwrap().z-t];
                    ends.sort_by(f64::total_cmp);
                    assert!((ends[0]-48.).abs() < 1e-5 && (ends[1]-104.).abs() < 1e-5);
                    for p in span {
                        assert!((p.y + t - d).abs() < 1e-5);
                        assert!(((p.x - t).hypot(d) - (p.z - t) * 0.25).abs() < 1e-5);
                    }
                }
            }
        }
    }

    #[test]
    fn axial_hyperbola_turns_in_a_tilted_band() {
        let mut cone = ConeSurface::new(0.25_f64.atan());
        cone.axis = Dir3::new_normalize(Vec3::new(2., -3., 7.));
        let axis = *cone.axis.as_ref();
        let n = axis.cross(Vec3::y()).normalize();
        cone.ref_dir = Dir3::new_normalize(n);
        let axial = |d| Plane::new(Point3::origin() + n*d, axis, n.cross(axis));
        let spans = axial_cone_section(&axial(19.), &cone, 48., 104.).unwrap();
        assert_eq!(spans.len(), 1);
        let points = &spans[0];
        assert!(points.iter().any(|p| (*p - (Point3::origin() + n*19. + axis*76.)).norm() < 1e-9));
        for p in points {
            let v = *p - cone.apex;
            assert!((v.dot(n)-19.).abs() < 1e-9);
            assert!((v.cross(axis).norm() - v.dot(axis)*0.25).abs() < 1e-9);
        }
        assert!(axial_cone_section(&axial(30.), &cone, 48., 104.).unwrap().is_empty());
        assert!(axial_cone_section(&axial(0.), &cone, 48., 104.).is_none());
        assert!(axial_cone_section(&Plane::xy(), &cone, 48., 104.).is_none());
    }

    #[test]
    fn test_plane_plane_perpendicular() {
        let xy = Plane::xy();
        let xz = Plane::xz();

        let result = plane_plane(&xy, &xz);
        match result {
            IntersectionCurve::Line(line) => {
                // Intersection of XY and XZ planes is the X axis
                // The direction should be along X (cross of Z and Y normals)
                assert!(line.direction.x.abs() > 0.5);
                assert!(line.direction.y.abs() < 1e-10);
                assert!(line.direction.z.abs() < 1e-10);
            }
            _ => panic!("Expected Line intersection"),
        }
    }

    #[test]
    fn test_plane_plane_parallel() {
        let a = Plane::xy();
        let b = Plane::new(Point3::new(0.0, 0.0, 5.0), Vec3::x(), Vec3::y());

        let result = plane_plane(&a, &b);
        assert!(matches!(result, IntersectionCurve::Empty));
    }

    #[test]
    fn test_plane_sphere_through_center() {
        let plane = Plane::xy();
        let sphere = SphereSurface::new(10.0); // centered at origin

        let result = plane_sphere(&plane, &sphere);
        match result {
            IntersectionCurve::Circle(circle) => {
                assert!((circle.radius - 10.0).abs() < 1e-10);
                assert!(circle.center.z.abs() < 1e-10);
            }
            _ => panic!("Expected Circle intersection"),
        }
    }

    #[test]
    fn test_plane_sphere_tangent() {
        let plane = Plane::new(Point3::new(0.0, 0.0, 10.0), Vec3::x(), Vec3::y());
        let sphere = SphereSurface::new(10.0);

        let result = plane_sphere(&plane, &sphere);
        match result {
            IntersectionCurve::Point(p) => {
                assert!((p.z - 10.0).abs() < 1e-9);
            }
            _ => panic!("Expected Point tangency, got {:?}", result),
        }
    }

    #[test]
    fn test_plane_sphere_no_intersection() {
        let plane = Plane::new(Point3::new(0.0, 0.0, 15.0), Vec3::x(), Vec3::y());
        let sphere = SphereSurface::new(10.0);

        let result = plane_sphere(&plane, &sphere);
        assert!(matches!(result, IntersectionCurve::Empty));
    }

    #[test]
    fn test_sphere_sphere_intersect() {
        let a = SphereSurface::new(10.0); // at origin
        let b = SphereSurface::with_center(Point3::new(15.0, 0.0, 0.0), 10.0);

        let result = sphere_sphere(&a, &b);
        match result {
            IntersectionCurve::Circle(circle) => {
                // Circle should be between the two centers
                assert!(circle.center.x > 0.0 && circle.center.x < 15.0);
                assert!(circle.radius > 0.0);
            }
            _ => panic!("Expected Circle intersection"),
        }
    }

    #[test]
    fn test_sphere_sphere_too_far() {
        let a = SphereSurface::new(5.0);
        let b = SphereSurface::with_center(Point3::new(100.0, 0.0, 0.0), 5.0);

        let result = sphere_sphere(&a, &b);
        assert!(matches!(result, IntersectionCurve::Empty));
    }

    #[test]
    fn test_sphere_sphere_tangent() {
        let a = SphereSurface::new(5.0);
        let b = SphereSurface::with_center(Point3::new(10.0, 0.0, 0.0), 5.0);

        let result = sphere_sphere(&a, &b);
        match result {
            IntersectionCurve::Point(p) => {
                assert!((p.x - 5.0).abs() < 1e-9);
            }
            _ => panic!("Expected Point tangency"),
        }
    }

    #[test]
    fn test_plane_cylinder_perpendicular() {
        // Plane perpendicular to Z axis, cylinder along Z
        let plane = Plane::new(Point3::new(0.0, 0.0, 5.0), Vec3::x(), Vec3::y());
        let cyl = CylinderSurface::new(10.0);

        let result = plane_cylinder(&plane, &cyl);
        match result {
            IntersectionCurve::Circle(circle) => {
                assert!((circle.radius - 10.0).abs() < 1e-10);
                assert!((circle.center.z - 5.0).abs() < 1e-10);
            }
            _ => panic!("Expected Circle intersection, got {:?}", result),
        }
    }

    #[test]
    fn test_intersect_surfaces_dispatch() {
        let a: Box<dyn Surface> = Box::new(Plane::xy());
        let b: Box<dyn Surface> = Box::new(SphereSurface::new(10.0));

        let result = intersect_surfaces(a.as_ref(), b.as_ref()).expect("supported pair");
        assert!(matches!(result, IntersectionCurve::Circle(_)));
    }

    /// A surface that reports [`SurfaceKind::Plane`] but whose concrete type
    /// is not `Plane` — the downcast-mismatch condition that used to be a
    /// hard failure on the SSI path.
    #[derive(Debug, Clone)]
    struct LyingSurface(SphereSurface);

    impl Surface for LyingSurface {
        fn evaluate(&self, uv: Point2) -> Point3 {
            self.0.evaluate(uv)
        }
        fn normal(&self, uv: Point2) -> Dir3 {
            self.0.normal(uv)
        }
        fn d_du(&self, uv: Point2) -> vcad_kernel_math::Vec3 {
            self.0.d_du(uv)
        }
        fn d_dv(&self, uv: Point2) -> vcad_kernel_math::Vec3 {
            self.0.d_dv(uv)
        }
        fn domain(&self) -> ((f64, f64), (f64, f64)) {
            self.0.domain()
        }
        fn surface_type(&self) -> SurfaceKind {
            SurfaceKind::Plane // the lie
        }
        fn clone_box(&self) -> Box<dyn Surface> {
            Box::new(self.clone())
        }
        fn as_any(&self) -> &dyn std::any::Any {
            self
        }
        fn transform(&self, t: &vcad_kernel_math::Transform) -> Box<dyn Surface> {
            Box::new(LyingSurface(
                self.0
                    .transform(t)
                    .as_any()
                    .downcast_ref::<SphereSurface>()
                    .expect("sphere transform yields sphere")
                    .clone(),
            ))
        }
    }

    #[test]
    fn test_mismatched_surface_kind_returns_err_not_panic() {
        let liar: Box<dyn Surface> = Box::new(LyingSurface(SphereSurface::new(5.0)));
        let plane: Box<dyn Surface> = Box::new(Plane::xy());

        // Both orders must fail cleanly with the typed error.
        let r1 = intersect_surfaces(liar.as_ref(), plane.as_ref());
        assert!(matches!(
            r1,
            Err(SsiError::SurfaceKindMismatch {
                a: SurfaceKind::Plane,
                b: SurfaceKind::Plane,
            })
        ));
        let r2 = intersect_surfaces(plane.as_ref(), liar.as_ref());
        assert!(matches!(r2, Err(SsiError::SurfaceKindMismatch { .. })));
    }

    #[test]
    fn test_plane_torus_perpendicular() {
        for scale in [0.001, 1.0, 1e3] {
            let t = TorusSurface::with_axis(
                Point3::new(4.0, -2.0, 3.0),
                Vec3::new(1.0, -2.0, 2.0),
                10.0 * scale,
                3.0 * scale,
            );
            let axis = *t.axis.as_ref();
            for sign in [-1.0, 1.0] {
                let center = t.center + 1.8 * scale * axis;
                let p = Plane::from_normal(center, sign * axis);
                for result in [intersect_surfaces(&p, &t), intersect_surfaces(&t, &p)] {
                    let IntersectionCurve::TwoCircles(outer, inner) = result.unwrap() else {
                        panic!("missing annular boundary");
                    };
                    for (circle, radius) in [(outer, 12.4), (inner, 7.6)] {
                        assert!((circle.center - center).norm() < 1e-10 * scale);
                        assert!((circle.radius - radius * scale).abs() < 1e-10 * scale);
                        assert!(circle.normal.as_ref().dot(sign * axis) > 1.0 - 1e-12);
                    }
                }
            }
        }
    }

    #[test]
    fn test_plane_torus_near_tangency() {
        let t = TorusSurface::new(5.0, 2.0);
        let p = Plane::from_normal(Point3::new(0.0, 0.0, 2.0 - 1e-12), Vec3::z());
        let IntersectionCurve::TwoCircles(a, b) = intersect_surfaces(&p, &t).unwrap() else {
            panic!("shallow cut collapsed to tangency");
        };
        assert!(a.radius > 5.0 && b.radius < 5.0);
    }

    #[test]
    fn perpendicular_loops_lie_on_both_cylinders() {
        // Side blend (R = 2.5, axis Y through (2.5, 0, 2.5)) against a
        // bore (r = 1, axis Z) penetrating it by 0.0001 mm: the loop
        // evaluator must stay on both surfaces at every parameter, and
        // the speed bound must cover the true derivative, since the
        // exact-mode partial-loop gate prunes intervals with it.
        let blend = CylinderSurface::with_axis(Point3::new(2.5, 0.0, 2.5), Vec3::y(), 2.5);
        let bore = CylinderSurface::with_axis(Point3::new(3.4999, 8.0, 0.0), Vec3::z(), 1.0);
        let loops = PerpendicularLoops::new(&blend, &bore).expect("analytic loops");
        let radial = |c: &CylinderSurface, p: Point3| {
            (p - c.center).cross(*c.axis.as_ref()).norm()
        };
        let bound = loops.speed_bound();
        assert!(bound.is_finite());
        for plus in [true, false] {
            for i in 0..720 {
                let phi = std::f64::consts::TAU * i as f64 / 720.0;
                let p = loops.point(phi, plus);
                assert!((radial(&blend, p) - 2.5).abs() < 1e-12, "blend residual");
                assert!((radial(&bore, p) - 1.0).abs() < 1e-12, "bore residual");
                let h = 1e-6;
                let slope = (loops.point(phi + h, plus) - loops.point(phi - h, plus)).norm()
                    / (2.0 * h);
                assert!(slope <= bound, "speed {slope} exceeds bound {bound}");
            }
        }
        // Equal radii and partial overlaps have no analytic loops here.
        let equal = CylinderSurface::with_axis(Point3::new(3.5, 8.0, 0.0), Vec3::z(), 2.5);
        assert!(PerpendicularLoops::new(&blend, &equal).is_none());
        let shallow = CylinderSurface::with_axis(Point3::new(5.0, 8.0, 0.0), Vec3::z(), 1.0);
        assert!(PerpendicularLoops::new(&blend, &shallow).is_none());
    }

    #[test]
    fn test_plane_torus_no_intersection() {
        // Plane far from torus
        let plane = Plane::new(Point3::new(0.0, 0.0, 20.0), Vec3::x(), Vec3::y());
        let torus = TorusSurface::new(10.0, 3.0); // max extent is R+r = 13

        let result = plane_torus(&plane, &torus);
        assert!(matches!(result, IntersectionCurve::Empty));
    }

    #[test]
    fn test_plane_torus_tangent() {
        // Plane tangent to top of torus tube
        let plane = Plane::new(Point3::new(0.0, 0.0, 3.0), Vec3::x(), Vec3::y());
        let torus = TorusSurface::new(10.0, 3.0);

        let result = plane_torus(&plane, &torus);
        // Should be a circle of radius R
        match result {
            IntersectionCurve::Circle(circle) => {
                assert!((circle.radius - 10.0).abs() < 1e-10);
            }
            _ => panic!("Expected Circle intersection at tangent"),
        }
    }
}
