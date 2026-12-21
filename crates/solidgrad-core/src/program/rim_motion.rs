//! Local differentiation of recorded plane–cylinder rims. Hold the tool axis,
//! plane normal, canonical sample count and the recorded branch fixed.
//! The plane and cylinder determine two coordinates. The grid or material
//! meridian determines the third. Both witnesses constrain a welded station.

mod capture;
pub(crate) use capture::BoreRestriction;
mod graph;
mod parameters;
pub use graph::{MeshGraph, MeshWithMoments, PlateGraph, PlateWithRims, RimGraph};
pub use parameters::{ParameterPullback, ParameterRim};

use super::history::{Input, RecordedBuild, ResolvedRim};
use solidgrad::solidgrad_booleans::history::{HistoryError, Rim, StationKind};
use solidgrad_brep::BRepSolid;
use solidgrad_diff::{
    constraint_row, row_pullbacks, solve_vertex_velocity, surface_residual, ConstraintRow,
    DiffError, SurfaceSeed,
};
use solidgrad_geom::{CylinderSurface, Plane, Surface};
use solidgrad_math::{Point3, Vec3};
use solidgrad_topo::VertexId;
use thiserror::Error;

/// Rates at the inputs of one difference, in the construction frame.
/// Translation of the tool is the velocity of its axis origin. Its axial
/// component is free while both tool ends remain clear of the plate.
#[derive(Clone, Copy, Debug, Default)]
pub struct RimMotion {
    pub plane: Vec3,
    pub tool: Vec3,
    pub radius: f64,
    /// Rotation about the cylinder's own axis, in radians per unit input.
    pub spin: f64,
}

#[derive(Debug, Error)]
pub enum RimError {
    #[error("rim belongs to a different construction")]
    StaleBuild,
    #[error("unsupported rim placement or primitive at node {0}")]
    UnsupportedNode(usize),
    #[error("unsupported scalar expression at node {0}")]
    UnsupportedExpression(usize),
    #[error("expected {expected} parameter rates, got {got}")]
    DirectionLength { expected: usize, got: usize },
    #[error("unverified through-cut history: {0:?}")]
    History(HistoryError),
    #[error("rim station {0:?} is off its recorded supports")]
    OffSupport(VertexId),
    #[error("singular or ill-conditioned rim at {0:?}")]
    IllConditioned(VertexId),
    #[error("grid and meridian require different velocities at {0:?}")]
    ConflictingSeam(VertexId),
    #[error("full parameter gradient uncertified at {0:?}, use a checked direction")]
    RestrictedGradient(VertexId),
    #[error("expected {expected} rim weight arrays, got {got}")]
    RimCount { expected: usize, got: usize },
    #[error("expected {expected} position cotangents, got {got}")]
    Length { expected: usize, got: usize },
    #[error("unverified frozen through-cut mesh: {0}")]
    InvalidMesh(&'static str),
    #[error("cannot verify continuous moments for this through-cut plate")]
    UnverifiedMoments,
    #[error("non-finite through-cut motion or cotangent")]
    NonFinite,
    #[error(transparent)]
    Solve(#[from] DiffError),
}

impl From<HistoryError> for RimError {
    fn from(e: HistoryError) -> Self {
        Self::History(e)
    }
}

/// A rule can only be bound by the build that owns all the input and
/// output arenas. Even an inherited rim uses its original defining faces.
pub struct RimRule<'a> {
    rim: ResolvedRim<'a>,
    stock: Input,
    cutter: Input,
    plane: &'a Plane,
    cylinder: &'a CylinderSurface,
    output: &'a BRepSolid,
    coincident: Option<VertexId>,
}

impl RecordedBuild<'_> {
    /// Bind the verified histories to the actual construction operands.
    /// Return rules in the order of [RecordedBuild::rims].
    pub fn rim_rules(&self, node: usize) -> Result<Vec<RimRule<'_>>, RimError> {
        let rims = self.rims(node)?;
        let output = self.solids()[node]
            .as_brep()
            .ok_or(HistoryError::InvalidResult)?;
        rims.into_iter()
            .map(|rim| {
                let cut = self.cut(rim.created_at)?;
                let bind = |face| -> Result<(Input, &dyn Surface), HistoryError> {
                    let source = cut
                        .origin(face)
                        .ok_or(HistoryError::IncompleteLineage)?
                        .source;
                    let link = self.input(rim.created_at, source)?;
                    let body = self.solids()[link.operand]
                        .as_brep()
                        .ok_or(HistoryError::InvalidResult)?;
                    let idx = body.topology.faces[source.key()].surface_index;
                    Ok((link, body.geometry.surfaces[idx].as_ref()))
                };
                let (stock, cap) = bind(rim.original.cap)?;
                let (cutter, wall) = bind(rim.original.wall)?;
                let plane = cap
                    .as_any()
                    .downcast_ref::<Plane>()
                    .ok_or(HistoryError::UnsupportedCut)?;
                let cylinder = wall
                    .as_any()
                    .downcast_ref::<CylinderSurface>()
                    .ok_or(HistoryError::UnsupportedCut)?;
                let coincident = rim
                    .stations
                    .iter()
                    .find(|s| s.kind == StationKind::GridAndSeam)
                    .map(|s| s.vertex);
                Ok(RimRule {
                    rim,
                    stock,
                    cutter,
                    plane,
                    cylinder,
                    output,
                    coincident,
                })
            })
            .collect()
    }
}

fn finite(v: Vec3) -> bool {
    v.x.is_finite() && v.y.is_finite() && v.z.is_finite()
}

impl RimMotion {
    fn check(&self, coincident: Option<VertexId>) -> Result<(), RimError> {
        if !finite(self.plane)
            || !finite(self.tool)
            || !self.radius.is_finite()
            || !self.spin.is_finite()
        {
            return Err(RimError::NonFinite);
        }
        // At coincidence the canonical angle is fixed and the meridian
        // rotates. Their difference is exactly spin, independent of all
        // translations, other stations and any downstream weights.
        if let Some(vertex) = coincident {
            if self.spin != 0. {
                return Err(RimError::ConflictingSeam(vertex));
            }
        }
        Ok(())
    }
}

/// Transpose of the local rule, restricted to the admissible motions.
/// A zero cotangent still carries the coincidence constraint.
#[derive(Debug)]
pub struct RimPullback {
    coefficients: RimMotion,
    coincident: Option<VertexId>,
}

impl RimPullback {
    /// Project onto an upstream direction after composing its contributions.
    pub fn contract_checked(&self, motion: RimMotion) -> Result<f64, RimError> {
        motion.check(self.coincident)?;
        let c = &self.coefficients;
        let value = c.plane.dot(motion.plane)
            + c.tool.dot(motion.tool)
            + c.radius * motion.radius
            + c.spin * motion.spin;
        value
            .is_finite()
            .then_some(value)
            .ok_or(RimError::NonFinite)
    }
}

// Unit-length rows for the plate, wall and angular correspondence.
// Each rhs is linear in the local inputs and shares coefficients with
// its transpose. No geometry is perturbed to obtain the coefficients.
struct System {
    normal: Vec3,
    radial: Vec3,
    tangent: Vec3,
    radius_gain: f64,
    spin_gain: f64,
}

impl System {
    fn rows(&self, m: RimMotion) -> [ConstraintRow; 3] {
        [
            ConstraintRow {
                gradient: self.normal,
                rhs: self.normal.dot(m.plane),
            },
            ConstraintRow {
                gradient: self.radial,
                rhs: self.radial.dot(m.tool) + self.radius_gain * m.radius,
            },
            ConstraintRow {
                gradient: self.tangent,
                rhs: self.tangent.dot(m.tool) + self.spin_gain * m.spin,
            },
        ]
    }

    fn accumulate(&self, weight: Vec3, total: &mut RimMotion) {
        #[cfg(feature = "architecture-trace")]
        crate::trace::RIM_TRANSPOSES.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let columns = row_pullbacks(&self.rows(RimMotion::default()));
        let cap = columns[0].dot(weight);
        let wall = columns[1].dot(weight);
        let phase = columns[2].dot(weight);
        total.plane += self.normal * cap;
        total.tool += self.radial * wall + self.tangent * phase;
        total.radius += self.radius_gain * wall;
        total.spin += self.spin_gain * phase;
    }
}

impl<'a> RimRule<'a> {
    /// Stations and final face references. Their order defines both calls.
    pub fn rim(&self) -> &ResolvedRim<'a> {
        &self.rim
    }

    /// Original stock and tool inputs, before any subsequent cuts.
    pub fn inputs(&self) -> (&Input, &Input) {
        (&self.stock, &self.cutter)
    }

    fn system(&self, vertex: VertexId, kind: StationKind) -> Result<System, RimError> {
        let p: &Point3 = &self.output.topology.vertices[vertex].point;
        let supports: [&dyn Surface; 2] = [self.plane, self.cylinder];
        if !supports
            .iter()
            .all(|s| surface_residual(*s, p).is_some_and(|e| e <= Rim::POSITION_TOLERANCE))
        {
            return Err(RimError::OffSupport(vertex));
        }
        let cap = constraint_row(self.plane, &[], p)?;
        let wall = constraint_row(
            self.cylinder,
            &[SurfaceSeed::CylinderRadius { rate: 1. }],
            p,
        )?;
        let arm = self.cylinder.axis.as_ref().cross(*p - self.cylinder.center);
        let radius = arm.norm();
        let scale = wall.gradient.norm();
        if !(radius > self.rim.original.weld_tolerance
            && radius.is_finite()
            && scale.is_finite()
            && scale > 0.)
        {
            return Err(RimError::IllConditioned(vertex));
        }
        let normal = cap.gradient;
        let radial = wall.gradient / scale;
        let tangent = arm / radius;
        // These three normalized gradients should be orthogonal for this
        // branch. Reject rank loss before the minimum-norm solver can drop
        // a row. A sub-weld radius cannot support distinct witnesses.
        let volume = normal.cross(radial).dot(tangent).abs();
        if !volume.is_finite() || volume < 1. - Rim::PARALLEL_TOLERANCE {
            return Err(RimError::IllConditioned(vertex));
        }
        Ok(System {
            normal,
            radial,
            tangent,
            radius_gain: wall.rhs / scale,
            spin_gain: if kind == StationKind::Seam {
                radius
            } else {
                0.
            },
        })
    }

    /// Implicit station velocities, including the material seam.
    pub fn jvp(&self, motion: RimMotion) -> Result<Vec<Vec3>, RimError> {
        motion.check(self.coincident)?;
        self.rim
            .stations
            .iter()
            .map(|s| {
                let rows = self.system(s.vertex, s.kind)?.rows(motion);
                #[cfg(feature = "architecture-trace")]
                crate::trace::RIM_SOLVES.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                let v = solve_vertex_velocity(&rows)?;
                finite(v).then_some(v).ok_or(RimError::NonFinite)
            })
            .collect()
    }

    /// Transpose each station system once. Use [RimPullback::contract_checked]
    /// to apply the resulting covector to an admissible input direction.
    pub fn vjp(&self, weights: &[Vec3]) -> Result<RimPullback, RimError> {
        if weights.len() != self.rim.stations.len() {
            return Err(RimError::Length {
                expected: self.rim.stations.len(),
                got: weights.len(),
            });
        }
        let mut coefficients = RimMotion::default();
        for (station, &weight) in self.rim.stations.iter().zip(weights) {
            if !finite(weight) {
                return Err(RimError::NonFinite);
            }
            self.system(station.vertex, station.kind)?
                .accumulate(weight, &mut coefficients);
        }
        coefficients.check(None)?;
        Ok(RimPullback {
            coefficients,
            coincident: self.coincident,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Program;

    #[test]
    fn degenerate_or_displaced_cap_refused_even_at_zero() {
        let program =
            Program::from_json(include_str!("../../tests/fixtures/shared_tool.json")).unwrap();
        let build = program.build_with_history(&[1.5, 4.]).unwrap();
        // Inject invalid supports into an otherwise verified record. Such
        // a cut should also fail earlier during construction verification.
        let mut rule = build.rim_rules(5).unwrap().pop().unwrap();
        let first = rule.rim.stations[0].vertex;
        let p = rule.output.topology.vertices[first].point;
        let radial = (p - rule.rim.original.circle.center).normalize();
        let weights = vec![Vec3::default(); rule.rim.stations.len()];
        let bad_caps = [
            Plane::from_normal(p, radial),
            Plane::from_normal(p, radial + Vec3::z() * 1e-8),
        ];
        for cap in &bad_caps {
            rule.plane = cap;
            assert!(
                matches!(rule.jvp(RimMotion::default()), Err(RimError::IllConditioned(v)) if v == first)
            );
            assert!(matches!(rule.vjp(&weights), Err(RimError::IllConditioned(v)) if v == first));
        }
        let displaced = Plane::from_normal(p + Vec3::z() * 1e-6, Vec3::z());
        rule.plane = &displaced;
        assert!(
            matches!(rule.jvp(RimMotion::default()), Err(RimError::OffSupport(v)) if v == first)
        );
        assert!(matches!(rule.vjp(&weights), Err(RimError::OffSupport(v)) if v == first));
    }
}
