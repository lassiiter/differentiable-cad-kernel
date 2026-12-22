//! Construction witnesses for the checked all-edge rectangular box fillet.
//! Face keys belong to one operation. Edge and vertex keys in a generator
//! are local to that operation's stock, never stable selections.

use crate::topology::{EdgeInfo, FaceInfo};
use solidgrad_brep::{BRepSolid, BuildScope};
use solidgrad_geom::{CylinderSurface, Plane, SphereSurface};
use solidgrad_math::{Point3, Vec3};
use solidgrad_topo::{EdgeId, FaceId, Orientation, VertexId};
use std::collections::HashSet;

/// The two arenas of a planar fillet rebuild.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Space {
    /// Untrimmed box.
    Stock,
    /// Final rounded box.
    Output,
}

/// Face key with execution and operand identity.
pub type FaceRef = solidgrad_brep::FaceRef<Space>;

/// The entity that generated one retained patch.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Generator {
    /// An inset polygon in the original plane.
    Wall(FaceRef),
    /// A cylindrical strip with origin at the offset edge midpoint.
    Strip {
        /// Original unsplit edge.
        edge: EdgeId,
        /// Start and end in the direction of the cylinder axis.
        ends: [VertexId; 2],
        /// Tangent walls. The first defines the reference meridian.
        walls: [FaceRef; 2],
    },
    /// A spherical octant.
    Corner {
        /// Original sharp corner.
        vertex: VertexId,
        /// Incident walls in final trim order. The first defines the
        /// pole and the second the reference meridian.
        walls: [FaceRef; 3],
    },
}

/// A generated face with its source.
#[derive(Debug, Clone, Copy)]
pub struct Patch {
    /// Face in the output shell.
    pub output: FaceRef,
    /// Source in the stock.
    pub generator: Generator,
}

/// A point shared by a trimmed wall, two strips and one sphere.
#[derive(Debug, Clone, Copy)]
pub struct Trim {
    /// Original wall.
    pub wall: FaceRef,
    /// Original corner on that wall.
    pub corner: VertexId,
    /// Final vertex after the position cache merges all four uses.
    pub output: VertexId,
}

/// Verified ancestry of an all-edge rectangular roundover.
#[derive(Debug, Clone)]
pub struct BoxFilletHistory {
    radius: f64,
    minimum_span: f64,
    patches: Vec<Patch>,
    trims: Vec<Trim>,
}

impl BoxFilletHistory {
    /// Common rolling radius.
    pub fn radius(&self) -> f64 {
        self.radius
    }
    /// Minimum remaining straight length across all stock edges.
    pub fn minimum_span(&self) -> f64 {
        self.minimum_span
    }
    /// All 26 patch origins. Order is not an identity.
    pub fn patches(&self) -> &[Patch] {
        &self.patches
    }
    /// The 24 wall and corner intersections tracked through welding.
    pub fn trims(&self) -> &[Trim] {
        &self.trims
    }
    /// Reject keys from other operations or the stock arena.
    pub fn origin(&self, face: FaceRef) -> Option<Generator> {
        self.patches
            .iter()
            .find(|p| p.output == face)
            .map(|p| p.generator)
    }
    /// Follow a stock corner on one wall to the welded vertex.
    pub fn trim(&self, wall: FaceRef, corner: VertexId) -> Option<VertexId> {
        self.trims
            .iter()
            .find(|t| t.wall == wall && t.corner == corner)
            .map(|t| t.output)
    }
}

/// Missing records never turn a successful geometry build into a refusal.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum HistoryError {
    /// Outside the all-edge box branch, including an unrecorded node.
    Unsupported,
    /// Missing or non-unique source, output or trim.
    Incomplete,
    /// Geometry disagrees with a recorded support or material frame.
    OffSupport,
}

/// Outcome of history verification for a successfully constructed solid.
pub type Record = Result<BoxFilletHistory, HistoryError>;

/// Build through the ordinary planar path with an optional side record.
/// A refused geometry build never returns a partial record.
pub fn fillet_all_edges_recorded(
    stock: &BRepSolid,
    radius: f64,
) -> Result<(BRepSolid, Record), crate::BlendRefusal> {
    let mut draft = BuildScope::new().map(|scope| Draft {
        scope,
        record: BoxFilletHistory {
            radius,
            minimum_span: f64::INFINITY,
            patches: Vec::new(),
            trims: Vec::new(),
        },
    });
    let body = crate::fillet_planar::build(stock, stock, radius, draft.as_mut())?.body;
    let history = if body.topology.rounded_box {
        draft
            .ok_or(HistoryError::Incomplete)
            .and_then(|h| h.record.verify(stock, &body))
    } else {
        Err(HistoryError::Unsupported)
    };
    Ok((body, history))
}

pub(crate) struct Draft {
    scope: BuildScope,
    record: BoxFilletHistory,
}

impl Draft {
    fn patch(&mut self, output: FaceId, generator: Generator) {
        self.record.patches.push(Patch {
            output: self.scope.face(Space::Output, output),
            generator,
        });
    }
    pub(crate) fn wall<S>(&mut self, source: &FaceInfo<S>, output: FaceId, vertices: &[VertexId]) {
        if self.record.patches.is_empty() {
            self.record.patches.reserve_exact(26);
            self.record.trims.reserve_exact(24);
        }
        let wall = self.scope.face(Space::Stock, source.face_id);
        self.patch(output, Generator::Wall(wall));
        if vertices.len() != source.vertex_ids.len() {
            return;
        }
        for (&corner, &output) in source.vertex_ids.iter().zip(vertices) {
            self.record.trims.push(Trim {
                wall,
                corner,
                output,
            });
        }
    }
    pub(crate) fn strip(&mut self, e: &EdgeInfo, output: FaceId) {
        let walls = [e.face_a, e.face_b].map(|k| self.scope.face(Space::Stock, k));
        self.patch(
            output,
            Generator::Strip {
                edge: e.edge_id,
                ends: [e.v_start, e.v_end],
                walls,
            },
        );
    }
    pub(crate) fn corner(&mut self, vertex: VertexId, output: FaceId, vertices: &[VertexId]) {
        // The builder has already ordered the octant around its pole.
        // Follow the exact welded keys, including any winding reversal.
        let &[a, b, c] = vertices else {
            return;
        };
        let wall = |v| {
            self.record
                .trims
                .iter()
                .find(|t| t.output == v && t.corner == vertex)
                .map(|t| t.wall)
        };
        if let [Some(x), Some(y), Some(z)] = [a, b, c].map(wall) {
            self.patch(
                output,
                Generator::Corner {
                    vertex,
                    walls: [x, y, z],
                },
            );
        }
    }
}

fn plane(body: &BRepSolid, wall: FaceRef) -> Result<&Plane, HistoryError> {
    let index = body.topology.faces[wall.key()].surface_index;
    body.geometry.surfaces[index]
        .as_any()
        .downcast_ref()
        .ok_or(HistoryError::OffSupport)
}

impl BoxFilletHistory {
    // Validate the actual output after pairing. Geometry tests check only
    // the recorded links. They cannot assign a different parent on failure.
    fn verify(mut self, stock: &BRepSolid, body: &BRepSolid) -> Record {
        use HistoryError::*;
        let (t, input) = (&body.topology, &stock.topology);
        if self.patches.len() != 26
            || self.trims.len() != 24
            || body.geometry.surfaces.len() != 26
            || t.vertices.len() != 24
            || t.edges.len() != 48
            || t.half_edges.len() != 96
        {
            return Err(Incomplete);
        }
        let mut faces: HashSet<_> = t.solid_faces(body.solid_id).collect();
        let mut surfaces = HashSet::with_capacity(26);
        let mut edges = HashSet::with_capacity(12);
        let mut corners = HashSet::with_capacity(8);
        let mut planes = HashSet::with_capacity(6);
        let mut welded = HashSet::with_capacity(24);
        let radius = self.radius;
        let close = |a: Point3, b: Point3| {
            let tol = 1e-10 * (1. + radius)
                + 64. * f64::EPSILON * a.coords().norm().max(b.coords().norm());
            (a - b).norm() <= tol
        };
        let aligned = |a: Vec3, b: Vec3| (a - b).norm() <= 1e-10;
        let normal = |wall| plane(stock, wall).map(|p| *p.normal_dir.as_ref());
        for trim in &self.trims {
            if !welded.insert(trim.output) || !t.vertices.contains_key(trim.output) {
                return Err(Incomplete);
            }
        }
        for patch in &self.patches {
            let key = patch.output.key();
            let face = &t.faces[key];
            if !faces.remove(&key)
                || !surfaces.insert(face.surface_index)
                || !face.inner_loops.is_empty()
                || face.orientation != Orientation::Forward
            {
                return Err(Incomplete);
            }
            for h in t.loop_half_edges(face.outer_loop) {
                let he = &t.half_edges[h];
                let twin = &t.half_edges[he.twin.ok_or(Incomplete)?];
                if he.edge.is_none()
                    || he.edge != twin.edge
                    || twin.twin != Some(h)
                    || twin.origin != t.half_edge_dest(h)
                {
                    return Err(Incomplete);
                }
            }
            let verts = t.loop_vertices(face.outer_loop);
            let surface = body.geometry.surfaces[face.surface_index].as_any();
            match patch.generator {
                Generator::Wall(wall) => {
                    let src = plane(stock, wall)?;
                    let dst = plane(body, patch.output)?;
                    let orig = input.loop_vertices(input.faces[wall.key()].outer_loop);
                    if !planes.insert(wall)
                        || verts.len() != 4
                        || orig.len() != 4
                        || orig
                            .iter()
                            .zip(&verts)
                            .any(|(&v, &u)| self.trim(wall, v) != Some(u))
                    {
                        return Err(Incomplete);
                    }
                    if !aligned(*src.normal_dir.as_ref(), *dst.normal_dir.as_ref())
                        || !close(dst.origin, t.vertices[verts[0]].point)
                    {
                        return Err(OffSupport);
                    }
                }
                Generator::Strip { edge, ends, walls } => {
                    let [a, b] = walls.map(|w| w.key());
                    let h = input.edges[edge].half_edge;
                    if !edges.insert(edge)
                        || input.edge_faces(edge) != (Some(a), Some(b))
                        || ends != [input.half_edges[h].origin, input.half_edge_dest(h)]
                        || verts.len() != 4
                    {
                        return Err(Incomplete);
                    }
                    for wall in walls {
                        for v in ends {
                            if !verts.contains(&self.trim(wall, v).ok_or(Incomplete)?) {
                                return Err(Incomplete);
                            }
                        }
                    }
                    let [p, q] = ends.map(|v| input.vertices[v].point);
                    let delta = q - p;
                    let span = delta.norm() - 2. * radius;
                    let n = normal(walls[0])?;
                    let center = p + delta * 0.5 - (n + normal(walls[1])?) * radius;
                    let strip = surface
                        .downcast_ref::<CylinderSurface>()
                        .ok_or(OffSupport)?;
                    if !(span > 0.
                        && span.is_finite()
                        && strip.radius == radius
                        && close(strip.center, center)
                        && aligned(*strip.axis.as_ref(), delta.normalize())
                        && aligned(*strip.ref_dir.as_ref(), n))
                    {
                        return Err(OffSupport);
                    }
                    self.minimum_span = self.minimum_span.min(span);
                }
                Generator::Corner { vertex, walls } => {
                    if !corners.insert(vertex)
                        || verts.len() != 3
                        || walls
                            .iter()
                            .zip(&verts)
                            .any(|(&wall, &v)| self.trim(wall, vertex) != Some(v))
                    {
                        return Err(Incomplete);
                    }
                    let [a, b, c] = walls;
                    let normals = [normal(a)?, normal(b)?, normal(c)?];
                    let center = input.vertices[vertex].point
                        - (normals[0] + normals[1] + normals[2]) * radius;
                    let sphere = surface.downcast_ref::<SphereSurface>().ok_or(OffSupport)?;
                    if !(sphere.radius == radius
                        && close(sphere.center, center)
                        && aligned(*sphere.axis.as_ref(), normals[0])
                        && aligned(*sphere.ref_dir.as_ref(), normals[1]))
                    {
                        return Err(OffSupport);
                    }
                    for (v, n) in verts.iter().zip(normals) {
                        if !close(t.vertices[*v].point, center + n * radius) {
                            return Err(OffSupport);
                        }
                    }
                }
            }
        }
        if !faces.is_empty() || (planes.len(), edges.len(), corners.len()) != (6, 12, 8) {
            return Err(Incomplete);
        }
        Ok(self)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn incomplete_or_displaced_trim_cannot_be_reassigned() {
        let stock = solidgrad_primitives::make_cube(10., 10., 10.);
        let (mut body, record) = fillet_all_edges_recorded(&stock, 1.5).unwrap();
        let valid = record.unwrap();
        let mut duplicate = valid.clone();
        duplicate.trims[0].output = duplicate.trims[1].output;
        assert_eq!(
            duplicate.verify(&stock, &body).unwrap_err(),
            HistoryError::Incomplete
        );
        let mut swapped = valid.clone();
        let strip = swapped
            .patches
            .iter_mut()
            .find(|p| matches!(p.generator, Generator::Strip { .. }))
            .unwrap();
        if let Generator::Strip { walls, .. } = &mut strip.generator {
            walls.swap(0, 1);
        }
        assert_eq!(
            swapped.verify(&stock, &body).unwrap_err(),
            HistoryError::Incomplete
        );
        body.topology.vertices[valid.trims[0].output].point.x += 1e-4;
        assert_eq!(
            valid.verify(&stock, &body).unwrap_err(),
            HistoryError::OffSupport
        );
    }
}
