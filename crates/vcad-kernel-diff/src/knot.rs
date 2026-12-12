//! Differentiate the Cox-de Boor recurrence within a fixed knot span.
use crate::SurfaceSeed;
use std::borrow::Cow;
use tang::Scalar;
use vcad_kernel_geom::{Surface, SurfaceKind};
use vcad_kernel_nurbs::{BSplineSurface, NurbsSurface};

/// Cartesian poles, with the original weights kept separate so an affine
/// map acts on points and leaves the projective coordinates unchanged.
pub(crate) fn data(
    surface: &dyn Surface,
) -> Result<(Cow<'_, BSplineSurface>, Option<&NurbsSurface>), crate::DiffError> {
    if let Some(n) = surface.as_any().downcast_ref::<NurbsSurface>() {
        if n.control_points
            .iter()
            .any(|cp| !cp.weight.is_finite() || cp.weight <= 0.)
        {
            return Err(
                vcad_kernel_tessellate::frozen::FrozenError::UnsupportedFace {
                    reason: "rational differentiation requires finite positive weights",
                }
                .into(),
            );
        }
        return Ok((Cow::Owned(n.pole_grid()), Some(n)));
    }
    Ok((
        Cow::Borrowed(crate::downcast(surface, SurfaceKind::BSpline)?),
        None,
    ))
}

/// Lifted patch with optional rational weights and moving knots.
#[derive(Debug, Clone)]
pub struct SeededSpline<S> {
    pub(crate) patch: BSplineSurface<S>,
    knots: Option<[Vec<S>; 2]>,
    weights: Option<Vec<S>>,
    scale: f64,
}

impl<S> std::ops::Deref for SeededSpline<S> {
    type Target = BSplineSurface<S>;
    fn deref(&self) -> &Self::Target {
        &self.patch
    }
}

pub(crate) fn supported(k: &[f64], p: usize, i: usize) -> bool {
    p >= 2 && i > p && i < k.len() - p - 1 && k[i - 1] < k[i] && k[i] < k[i + 1]
}

pub(crate) fn unit_seeds(
    b: &BSplineSurface,
    u: f64,
    v: f64,
) -> impl Iterator<Item = ((bool, usize), SurfaceSeed)> + '_ {
    [
        (true, &b.knots_u, b.degree_u),
        (false, &b.knots_v, b.degree_v),
    ]
    .into_iter()
    .flat_map(move |(along_u, k, p)| {
        let x = if along_u { u } else { v };
        (p + 1..k.len() - p - 1).filter_map(move |index| {
            (supported(k, p, index) && x >= k[index - p] && x <= k[index + p]).then_some((
                (along_u, index),
                SurfaceSeed::BSplineKnot {
                    along_u,
                    index,
                    rate: 1.,
                },
            ))
        })
    })
}

// A quadratic simple knot guarantees only a continuous tangent plane.
// Never report a span-selected normal velocity as a two-sided derivative.
pub(crate) fn normal_break<S>(b: &BSplineSurface<S>, u: f64, v: f64, seed: SurfaceSeed) -> bool {
    let SurfaceSeed::BSplineKnot {
        along_u,
        index,
        rate,
    } = seed
    else {
        return false;
    };
    let (k, p, x) = if along_u {
        (&b.knots_u, b.degree_u, u)
    } else {
        (&b.knots_v, b.degree_v, v)
    };
    p == 2
        && rate != 0.
        && k.get(index)
            .is_some_and(|&t| (t - x).abs() <= 1e-11 * (k[k.len() - 1] - k[0] + t.abs()))
}

pub(crate) fn normal_error() -> crate::DiffError {
    vcad_kernel_tessellate::frozen::FrozenError::UnsupportedFace {
        reason: "normal derivative at a moving quadratic knot is not guaranteed",
    }
    .into()
}

// Each entry carries N, dN/dx and d2N/dx2. The coefficients are affine
// in x. For a nonempty selected span every active denominator is positive.
fn basis<S: Scalar>(k: &[f64], values: &[S], p: usize, x: f64) -> (usize, Vec<[S; 3]>) {
    let n = k.len() - p - 1;
    let x = x.clamp(k[p], k[n]);
    let span = (k.partition_point(|&t| t <= x) - 1).min(n - 1);
    let mut a = vec![[S::ZERO; 3]; p + 1];
    a[0][0] = S::from_f64(1.);
    for d in 1..=p {
        let mut carry = [S::ZERO; 3];
        for j in 0..d {
            let left = values[span + 1 + j - d];
            let right = values[span + 1 + j];
            let inv = S::from_f64(1.) / (right - left);
            let alpha = (S::from_f64(x) - left) * inv;
            let [b, db, ddb] = a[j];
            let high = [
                alpha * b,
                alpha * db + inv * b,
                alpha * ddb + S::from_f64(2.) * inv * db,
            ];
            a[j] = std::array::from_fn(|i| carry[i] + a[j][i] - high[i]);
            carry = high;
        }
        a[d] = carry;
    }
    (span - p, a)
}

impl<S: Scalar> SeededSpline<S> {
    pub(crate) fn lift(surface: &dyn Surface) -> Result<Self, crate::DiffError> {
        let (b, rational) = data(surface)?;
        let patch = b.lift::<S>();
        let mut scale = 1.;
        let weights = rational.map(|r| {
            scale = r.control_points.iter().map(|p| p.weight).fold(0., f64::max);
            r.control_points
                .iter()
                .map(|p| S::from_f64(p.weight / scale))
                .collect()
        });
        // Use the same recurrence for rational and moving-knot contributions.
        let knots = weights
            .as_ref()
            .map(|_| [&b.knots_u, &b.knots_v].map(|v| v.iter().map(|&x| S::from_f64(x)).collect()));
        Ok(Self {
            patch,
            weights,
            scale,
            knots,
        })
    }

    pub(crate) fn seed_weight(
        &mut self,
        index: usize,
        rate: f64,
        add: impl FnOnce(&mut S, f64),
    ) -> bool {
        let Some(w) = self.weights.as_mut().and_then(|v| v.get_mut(index)) else {
            return false;
        };
        // Keep the normalization fixed at the evaluation point. Dividing
        // the entire homogeneous jet by this scalar leaves S unchanged.
        let r = rate / self.scale;
        if !r.is_finite() {
            return false;
        }
        add(w, r);
        true
    }

    pub(crate) fn seed(
        &mut self,
        along_u: bool,
        index: usize,
        second: bool,
        add: impl FnOnce(&mut S),
    ) -> bool {
        let b = &self.patch;
        let (k, p) = if along_u {
            (&b.knots_u, b.degree_u)
        } else {
            (&b.knots_v, b.degree_v)
        };
        // A quadratic simple knot is only C1. It has a position rate, but
        // no guaranteed two-sided second derivative at that moving knot.
        if !supported(k, p, index) || (second && p < 3) {
            return false;
        }
        let knots = self.knots.get_or_insert_with(|| {
            [&b.knots_u, &b.knots_v].map(|v| v.iter().map(|&x| S::from_f64(x)).collect())
        });
        add(&mut knots[usize::from(!along_u)][index]);
        true
    }

    /// Evaluate at fixed parameters, including knot and pole motion.
    pub fn eval(&self, u: f64, v: f64) -> tang::Point3<S> {
        if self.knots.is_none() {
            return self.patch.eval(u, v);
        }
        self.eval_derivs(u, v).0
    }

    /// Position and parameter partials up to order two on the active span.
    #[allow(clippy::type_complexity)]
    pub fn eval_derivs(
        &self,
        u: f64,
        v: f64,
    ) -> (
        tang::Point3<S>,
        tang::Vec3<S>,
        tang::Vec3<S>,
        tang::Vec3<S>,
        tang::Vec3<S>,
        tang::Vec3<S>,
    ) {
        let Some([ku, kv]) = &self.knots else {
            return self.patch.eval_derivs(u, v);
        };
        let (iu, bu) = basis(&self.knots_u, ku, self.degree_u, u);
        let (iv, bv) = basis(&self.knots_v, kv, self.degree_v, v);
        if let Some(weights) = &self.weights {
            return vcad_kernel_nurbs::rational_derivatives(&bu, &bv, |i, j| {
                let idx = (iv + j) * self.n_u + iu + i;
                (self.control_points[idx], weights[idx])
            });
        }
        let sum = |a: usize, b: usize| {
            let mut out = tang::Vec3::new(S::ZERO, S::ZERO, S::ZERO);
            for (j, y) in bv.iter().enumerate() {
                for (i, x) in bu.iter().enumerate() {
                    let cp = &self.control_points[(iv + j) * self.n_u + iu + i];
                    let w = x[a] * y[b];
                    out.x += cp.x * w;
                    out.y += cp.y * w;
                    out.z += cp.z * w;
                }
            }
            out
        };
        let t = sum(0, 0);
        (
            tang::Point3::new(t.x, t.y, t.z),
            sum(1, 0),
            sum(0, 1),
            sum(2, 0),
            sum(1, 1),
            sum(0, 2),
        )
    }
}
