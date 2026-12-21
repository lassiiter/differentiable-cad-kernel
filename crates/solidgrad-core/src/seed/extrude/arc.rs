//! Normal extrusions of a mixed line/arc loop. The endpoints of each
//! circular arc may turn together. Changing the included angle requires
//! separate trim rates and stays on the existing probe path.
use super::super::{CylinderSurface, D};
use super::{plane, BRepSolid, DVec3, Expr, SegmentSpec, SurfDeriv};
use solidgrad_topo::Orientation;

const TOL: f64 = 1e-10;

fn endpoints(s: &SegmentSpec) -> (&[Expr; 2], &[Expr; 2]) {
    match s {
        SegmentSpec::Line { start, end } | SegmentSpec::Arc { start, end, .. } => (start, end),
    }
}

// The last sketch coordinate can spell -r as (-1)*r. Strip only
// exact unit factors and signs. Matching values at the current theta
// would also accept endpoints that separate under later edits.
fn signed_coordinate(mut expr: &Expr) -> (bool, &Expr) {
    let mut negative = false;
    loop {
        match expr {
            Expr::Neg { a } => {
                negative = !negative;
                expr = a;
            }
            Expr::Mul { a, b } => {
                let (factor, inner) = match (&**a, &**b) {
                    (Expr::Const { value }, inner) | (inner, Expr::Const { value })
                        if value.abs() == 1. =>
                    {
                        (*value, inner)
                    }
                    _ => break,
                };
                negative ^= factor < 0.;
                expr = inner;
            }
            _ => break,
        }
    }
    (negative, expr)
}

pub(crate) fn same_point(a: &[Expr; 2], b: &[Expr; 2]) -> bool {
    a.iter()
        .zip(b)
        .all(|(x, y)| signed_coordinate(x) == signed_coordinate(y))
}

pub(super) fn derivatives(
    segments: &[SegmentSpec],
    [origin, ex, ey]: [DVec3; 3],
    direction: DVec3,
    brep: &BRepSolid,
    theta: &[f64],
    k: usize,
) -> Option<Vec<SurfDeriv>> {
    let axis = direction.normalize()?;
    let normal = ex.cross(ey).normalize()?;
    let topo = &brep.topology;
    let n = segments.len();
    if !(segments
        .iter()
        .any(|s| matches!(s, SegmentSpec::Line { .. }))
        && topo.faces.len() == n + 2
        && brep.geometry.surfaces.len() == n + 2
        && ex.dot(ey).real.abs() < 1e-12
        && ex.dual().norm() < 1e-12
        && ey.dual().norm() < 1e-12
        && axis.cross(normal).real().norm() < 1e-12
        && axis.dual().norm() < 1e-12)
    {
        return None;
    }
    let point = |[u, v]: &[Expr; 2]| {
        let x = u.eval_dual(theta, k).ok()??;
        let y = v.eval_dual(theta, k).ok()??;
        Some(origin.add(ex.scale(x)).add(ey.scale(y)))
    };
    let mut starts = Vec::with_capacity(n);
    for (i, s) in segments.iter().enumerate() {
        let (a, b) = endpoints(s);
        let next = endpoints(&segments[(i + 1) % n]).0;
        if !same_point(b, next) {
            return None;
        }
        starts.push(point(a)?);
    }
    // The builder may reverse traversal about the original first point.
    // Reflection of sketch Y for negative depth also flips handedness.
    let reflected = axis.dot(normal).real < 0.;
    let traversal = |reverse: bool| {
        let mut out = Vec::with_capacity(n + 2);
        for (i, face) in topo.faces.values().take(n).enumerate() {
            let j = if reverse { n - 1 - i } else { i };
            let (mut a, mut b) = (starts[j], starts[(j + 1) % n]);
            if reverse {
                std::mem::swap(&mut a, &mut b);
            }
            let steps = face.sketch_arc_steps.unwrap_or(1);
            let rim = topo.loop_vertices(face.outer_loop);
            // Wall loop runs along the bottom chain, then back along the top.
            let corners = [a, b, b.add(direction), a.add(direction)];
            if face.surface_index != i
                || rim.len() != 2 * (steps + 1)
                || ![0, steps, steps + 1, 2 * steps + 1]
                    .into_iter()
                    .zip(corners)
                    .all(|(idx, p)| {
                        (topo.vertices[rim[idx]].point.coords() - p.real()).norm() < TOL
                    })
            {
                return None;
            }
            let d = match &segments[j] {
                SegmentSpec::Line { .. }
                    if face.sketch_arc_steps.is_none()
                        && face.orientation == Orientation::Forward =>
                {
                    plane(brep, i, a, b.sub(a).cross(direction).normalize()?)?
                }
                SegmentSpec::Arc { center, ccw, .. } if steps >= 2 => {
                    let cylinder = brep.geometry.surfaces[i]
                        .as_any()
                        .downcast_ref::<CylinderSurface>()?;
                    let c = point(center)?;
                    let forward = *ccw ^ reverse ^ reflected;
                    if !(forward == (face.orientation == Orientation::Forward)
                        && (cylinder.center.coords() - c.real()).norm() < TOL
                        && (*cylinder.axis.as_ref() - axis.real()).norm() < TOL
                        && c.dual().norm().is_finite())
                    {
                        return None;
                    }
                    let rate = |delta: DVec3| {
                        let radial = delta.normalize()?;
                        let dr = radial.real().dot(delta.dual());
                        // For a fixed unit axis, u' = spin (axis × u).
                        // Spin is signed in the actual cylinder frame, even
                        // when the loop or extrusion direction is reversed.
                        let tangent = axis.real().cross(radial.real());
                        let spin = tangent.dot(radial.dual());
                        ((delta.real().norm() - cylinder.radius).abs() < TOL
                            && (radial.dual() - tangent * spin).norm() < 1e-12
                            && dr.is_finite()
                            && spin.is_finite())
                        .then_some((dr, spin))
                    };
                    let start = a.sub(c);
                    let (dr, spin) = rate(start)?;
                    let (end_dr, end_spin) = rate(b.sub(c))?;
                    if !((*cylinder.ref_dir.as_ref() - start.normalize()?.real()).norm() < TOL
                        && (dr - end_dr).abs() < TOL
                        && (spin - end_spin).abs() < 1e-12)
                    {
                        return None;
                    }
                    SurfDeriv {
                        vel: c.dual(),
                        omega: axis.real() * spin,
                        cyl_r: dr,
                        ..Default::default()
                    }
                }
                _ => return None,
            };
            out.push(d);
        }
        out.push(plane(brep, n, starts[0], axis.scale(D::new(-1., 0.)))?);
        out.push(plane(brep, n + 1, starts[0].add(direction), axis)?);
        Some(out)
    };
    match (traversal(false), traversal(true)) {
        (Some(out), None) | (None, Some(out)) => Some(out),
        _ => None,
    }
}

#[test]
fn signed_endpoints_keep_parameter_identity() {
    let x = Expr::param(0);
    let opposite = Expr::Neg {
        a: Box::new(x.clone()),
    };
    let scaled = |v, i| Expr::Mul {
        a: Box::new(Expr::param(i)),
        b: Box::new(Expr::constant(v)),
    };
    assert_eq!(
        signed_coordinate(&opposite),
        signed_coordinate(&scaled(-1., 0))
    );
    assert_eq!(signed_coordinate(&x), signed_coordinate(&scaled(1., 0)));
    for distinct in [scaled(-1., 1), scaled(-1. - f64::EPSILON, 0), x] {
        assert_ne!(signed_coordinate(&opposite), signed_coordinate(&distinct));
    }
}
