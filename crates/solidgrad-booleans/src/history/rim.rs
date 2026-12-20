//! Follow the split cap's grid half-edges through copying. Gap repair
//! may insert one additional point where the cylinder chart closes.

use super::{FaceRef, Fragment, Space};
use solidgrad_geom::{Circle3d, CylinderSurface, Plane};
use solidgrad_math::Point3;
use solidgrad_primitives::BRepSolid;
use solidgrad_topo::{FaceId, HalfEdgeId, Topology, VertexId};
use std::collections::{BTreeMap, BTreeSet, HashMap};

/// What generated a final vertex of the intersection polygon.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum StationKind {
    /// The cap splitter sampled the canonical grid.
    Grid,
    /// Repair inserted the wall's chart seam into a cap edge.
    Seam,
    /// Both generators share a vertex. They can have different velocities.
    GridAndSeam,
}

/// One station in cap traversal order. All keys belong to the output
/// topology of the enclosing rim's recording.
#[derive(Clone, Copy, Debug)]
pub struct Station {
    /// Origin of the cap half-edge and destination of its wall twin.
    pub vertex: VertexId,
    /// Outgoing edge on the trimmed cap.
    pub cap_edge: HalfEdgeId,
    /// Oppositely directed edge on the reversed cutter band.
    pub wall_edge: HalfEdgeId,
    /// Construction witnesses, independent of the requested motion.
    pub kind: StationKind,
}

/// A bounded plane–cylinder intersection, with its actual splitting circle.
/// Use the enclosing history to resolve each output face to its source.
#[derive(Clone, Debug)]
pub struct Rim {
    /// Retained stock face.
    pub cap: FaceRef,
    /// Reversed cylindrical wall.
    pub wall: FaceRef,
    /// Circle supplied by surface intersection to both splitters.
    pub circle: Circle3d,
    /// Distance along the tool axis from its surface origin.
    pub axial: f64,
    /// Finite tool limits in the same axial parameter.
    pub tool_range: [f64; 2],
    /// Fine merge tolerance passed to sewing, in model units.
    pub weld_tolerance: f64,
    stations: Vec<Station>,
}

impl Rim {
    /// Maximum distance from a verified support or split point in model units.
    pub const POSITION_TOLERANCE: f64 = 1e-8;
    /// Maximum sine of the angle between the axis and a cap normal.
    pub const PARALLEL_TOLERANCE: f64 = 1e-10;
    /// Relative tolerance for the chart meridian, matching cylinder_phase.
    pub const MERIDIAN_TOLERANCE: f64 = 1e-9;

    /// Final loop with each point represented once, including the seam.
    pub fn stations(&self) -> &[Station] {
        &self.stations
    }
}

struct Cap {
    part: FaceId,
    circle: Circle3d,
    grid: Vec<(HalfEdgeId, Point3)>,
}

#[derive(Default)]
pub(crate) struct Cuts {
    caps: Vec<Cap>,
    bands: Vec<(FaceId, Point3, f64)>,
    pub(crate) weld_tolerance: f64,
}

impl Cuts {
    pub(super) fn touches_end(&self, cylinder: &CylinderSurface, limits: [f64; 2]) -> bool {
        self.caps.iter().any(|cap| {
            let v = (cap.circle.center - cylinder.center).dot(cylinder.axis.as_ref());
            limits
                .iter()
                .any(|end| (v - end).abs() <= self.weld_tolerance)
        })
    }

    pub(crate) fn cap(&mut self, t: &Topology, children: &[FaceId], circle: &Circle3d) {
        // The complete-circle splitter emits [disk, perforated cap].
        // It creates the new hole before restoring the cap's older holes.
        let &[_, part] = children else { return };
        let Some(&ring) = t.faces[part].inner_loops.first() else {
            return;
        };
        let grid = t
            .loop_half_edges(ring)
            .map(|h| (h, t.vertices[t.half_edges[h].origin].point))
            .collect();
        self.caps.push(Cap {
            part,
            circle: circle.clone(),
            grid,
        });
    }

    pub(crate) fn band(&mut self, source: FaceId, circle: &Circle3d) {
        self.bands.push((source, circle.center, circle.radius));
    }

    pub(crate) fn copy_grid(&mut self, edges: &HashMap<HalfEdgeId, HalfEdgeId>) {
        for cap in &mut self.caps {
            for (edge, _) in &mut cap.grid {
                let Some(&dst) = edges.get(edge) else {
                    cap.grid.clear();
                    break;
                };
                *edge = dst;
            }
        }
    }

    pub(super) fn verify(
        self,
        mut tool: Cuts,
        fragments: &[Fragment],
        body: &BRepSolid,
        cylinder: &CylinderSurface,
        tool_range: [f64; 2],
    ) -> Option<[Rim; 2]> {
        let wall = fragments.iter().find(|f| f.reversed)?;
        let face = wall.output?;
        let t = &body.topology;
        let wall_loop = t.faces[face.key()].outer_loop;
        let mut seam = BTreeSet::new();
        for h in t.loop_half_edges(wall_loop) {
            let e = &t.half_edges[h];
            let twin = &t.half_edges[e.twin?];
            if twin.loop_id == Some(wall_loop) {
                if twin.twin != Some(h) || twin.origin != t.half_edge_dest(h) {
                    return None;
                }
                seam.insert(e.origin);
            }
        }
        if seam.len() != 2 || tool.bands.len() != 2 {
            return None;
        }
        let caps: [Cap; 2] = self.caps.try_into().ok()?;
        let mut rims = Vec::with_capacity(2);
        let axis = *cylinder.axis.as_ref();
        for Cap { part, circle, grid } in caps {
            let cap = fragments
                .iter()
                .find(|f| f.part.space() == Space::SplitStock && f.part.key() == part)?
                .output?;
            // Both splitters receive clones of the same SSI result. Require
            // identical center and radius on this specific tool face.
            let i = tool
                .bands
                .iter()
                .position(|b| *b == (wall.source.key(), circle.center, circle.radius))?;
            tool.bands.swap_remove(i);
            let plane = body.geometry.surfaces[t.faces[cap.key()].surface_index]
                .as_any()
                .downcast_ref::<Plane>()?;
            let axial = (circle.center - cylinder.center).dot(axis);
            if !(axial > tool_range[0] + self.weld_tolerance
                && axial < tool_range[1] - self.weld_tolerance
                && (circle.center - cylinder.center).cross(axis).norm() <= Rim::POSITION_TOLERANCE
                && (circle.center - plane.origin)
                    .dot(plane.normal_dir.as_ref())
                    .abs()
                    <= Rim::POSITION_TOLERANCE
                && (circle.radius - cylinder.radius).abs() <= Rim::POSITION_TOLERANCE
                && circle.normal.as_ref().cross(axis).norm() <= Rim::PARALLEL_TOLERANCE
                && plane.normal_dir.as_ref().cross(axis).norm() <= Rim::PARALLEL_TOLERANCE)
            {
                return None;
            }
            let stations = verify_stations(t, cap, face, cylinder, grid, &mut seam)?;
            rims.push(Rim {
                cap,
                wall: face,
                circle,
                axial,
                tool_range,
                weld_tolerance: self.weld_tolerance,
                stations,
            });
        }
        rims.sort_by(|a, b| a.axial.total_cmp(&b.axial));
        if rims[1].axial - rims[0].axial <= self.weld_tolerance || rims[0].cap == rims[1].cap {
            return None;
        }
        rims.try_into().ok()
    }
}

// Require a bijection from split grid points to surviving half-edge origins.
// Exactly one extra origin is legal when repair splices in a distinct seam.
fn verify_stations(
    t: &Topology,
    cap: FaceRef,
    wall: FaceRef,
    cylinder: &CylinderSurface,
    grid: Vec<(HalfEdgeId, Point3)>,
    seam: &mut BTreeSet<VertexId>,
) -> Option<Vec<Station>> {
    let axis = *cylinder.axis.as_ref();
    let wall_loop = t.faces[wall.key()].outer_loop;
    let ring = t.half_edges.get(grid.first()?.0)?.loop_id?;
    if !t.faces[cap.key()].inner_loops.contains(&ring) || grid.len() < 3 {
        return None;
    }
    let n = grid.len();
    let mut pending: BTreeMap<_, _> = grid.into_iter().collect();
    if pending.len() != n {
        return None;
    }
    let mut vertices = BTreeSet::new();
    let mut stations = Vec::with_capacity(pending.len() + 1);
    let mut has_seam = false;
    for h in t.loop_half_edges(ring) {
        let e = &t.half_edges[h];
        let wall_edge = e.twin?;
        let twin = &t.half_edges[wall_edge];
        let vertex = e.origin;
        let point = t.vertices[vertex].point;
        if !(point.x.is_finite() && point.y.is_finite() && point.z.is_finite())
            || !vertices.insert(vertex)
            || twin.loop_id != Some(wall_loop)
            || twin.twin != Some(h)
            || twin.origin != t.half_edge_dest(h)
            || t.half_edge_dest(wall_edge) != vertex
        {
            return None;
        }
        let original = pending.remove(&h);
        if original.is_some_and(|p| (p - point).norm() > Rim::POSITION_TOLERANCE) {
            return None;
        }
        let on_seam = seam.remove(&vertex);
        let arm = axis.cross(point - cylinder.center);
        let on_meridian = (arm - cylinder.y_dir() * cylinder.radius).norm()
            <= Rim::MERIDIAN_TOLERANCE * cylinder.radius;
        if on_seam != on_meridian || (on_seam && has_seam) {
            return None;
        }
        has_seam |= on_seam;
        let kind = match (original.is_some(), on_seam) {
            (true, false) => StationKind::Grid,
            (false, true) => StationKind::Seam,
            (true, true) => StationKind::GridAndSeam,
            (false, false) => return None,
        };
        stations.push(Station {
            vertex,
            cap_edge: h,
            wall_edge,
            kind,
        });
    }
    if !pending.is_empty() || !has_seam {
        return None;
    }

    Some(stations)
}
