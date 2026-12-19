//! Frozen material indices for the experimental joined through-cut.
//! Rebuild the analytic shell but never select a new cap triangulation
//! during replay. This is intentionally separate from production fitting.

mod capture;
pub use capture::{Capture, Settings};
mod motion;
mod placement;
mod stock;
pub use motion::{Evaluation, Fields};
pub use placement::{Parameters, Placed, Placement};
pub use stock::{Rounds, Stock, StockInputs, StockPlan, StockProgram, StockState};

use crate::{BooleanOp, Solid};
use std::collections::{HashMap, HashSet};
use vcad_kernel_booleans::joined_bore::{construct, JoinedBore, RIM_STATIONS};
use vcad_kernel_geom::SurfaceKind;
use vcad_kernel_math::{Point3, Vec3};
use vcad_kernel_primitives::BRepSolid;
use vcad_kernel_tessellate::{frozen::invert_uv, TriangleMesh};
use vcad_kernel_topo::Orientation;

/// Two tools in operation order, each given by radius, center X and center Y.
pub type Tools = [[f64; 3]; 2];

/// Fixed stock, through depth, initial drills and rigid placement.
pub struct Program {
    /// Undrilled box, optionally rounded, on the XY plane.
    pub stock: Solid,
    /// Stock thickness along Z.
    pub height: f64,
    /// Original tools in execution order.
    pub base: Tools,
    /// Rotation about X followed by Z in degrees.
    pub angles: [f64; 2],
    /// Translation after rotation.
    pub shift: [f64; 3],
}

/// Why a capture or a trial cannot be used.
#[derive(Debug, PartialEq)]
pub enum Refusal {
    /// Different program instance or resolution.
    Context,
    /// Not a supported transverse, interior joined pair.
    Opening,
    /// Missing material station, unsupported topology or ambiguous identity.
    Layout,
    /// Orientation failed after rounding to the actual mesh precision.
    Inverted(usize),
    /// Incorrect seed shape or nonfinite derivative data.
    Seed,
}

/// Output with one analytic normal per triangle corner in index-buffer order.
pub struct Sample {
    /// The indexed positions and original face tags. No welded shading normals.
    pub mesh: TriangleMesh,
    /// Split normals, including distinct uses of each shared generator.
    pub normals: Vec<Vec3>,
}

use std::sync::Arc;

// The existing short-lived API can borrow a builder, while a solver handle
// shares the same immutable records. No cycle points from a plan to a trial.
enum Source<'a, T> {
    Borrowed(&'a T),
    Shared(Arc<T>),
}

impl<T> std::ops::Deref for Source<'_, T> {
    type Target = T;
    fn deref(&self) -> &T {
        match self {
            Self::Borrowed(t) => t,
            Self::Shared(t) => t,
        }
    }
}

/// Bound to one immutable program for the entire trial sequence.
pub struct Plan<'a> {
    program: Source<'a, Program>,
    segments: u32,
    base: TriangleMesh,
    precise: Vec<Point3>,
    // Contiguous material chains from the two cap wires, in shell order.
    stations: Vec<usize>,
    owners: Owners,
    binding: motion::Binding,
}

impl Program {
    /// Rebuild the placed B-rep independently of any retained mesh.
    pub fn build(&self, tools: Tools) -> Result<Solid, Refusal> {
        Ok(self.place(self.joined(tools)?.body))
    }

    fn joined(&self, tools: Tools) -> Result<JoinedBore, Refusal> {
        if !self.height.is_finite()
            || self.height <= 0.
            || !self.shift.iter().chain(&self.angles).all(|v| v.is_finite())
            || tools
                .iter()
                .any(|t| t[0] <= 0. || !t.iter().all(|v| v.is_finite()))
        {
            return Err(Refusal::Opening);
        }
        let [a, b] =
            tools.map(|[r, x, y]| Solid::cylinder(r, self.height + 2., 48).translate(x, y, -1.));
        let (cut, event) = self
            .stock
            .try_boolean_reported_exact(&a, BooleanOp::Difference)
            .map_err(|_| Refusal::Opening)?;
        if event.is_some() {
            return Err(Refusal::Opening);
        }
        construct(
            cut.as_brep().ok_or(Refusal::Opening)?,
            b.as_brep().ok_or(Refusal::Opening)?,
        )
        .ok_or(Refusal::Opening)
    }

    fn place(&self, body: BRepSolid) -> Solid {
        let [u, v, w] = self.shift;
        Solid::from_brep(body)
            .rotate(self.angles[0], 0., 0.)
            .rotate(0., 0., self.angles[1])
            .translate(u, v, w)
    }

    /// Bind each station once by exact f32 equality. Reject any ambiguity.
    pub fn capture(&self, segments: u32) -> Result<Plan<'_>, Refusal> {
        Self::bind(Source::Borrowed(self), segments)
    }

    fn bind(program: Source<'_, Self>, segments: u32) -> Result<Plan<'_>, Refusal> {
        if !matches!(segments, 24 | 48) {
            return Err(Refusal::Context);
        }
        let part = program.build(program.base)?;
        let brep = part.as_brep().ok_or(Refusal::Opening)?;
        let mut base = part.to_mesh(segments);
        base.normals.clear();
        let points = unique(&base)?;
        let (owners, rim) = wires(brep)?;
        let stations = rim
            .iter()
            .map(|p| points.get(&key(xyz(*p))).copied().ok_or(Refusal::Layout))
            .collect::<Result<Vec<_>, _>>()?;
        let moving: HashSet<_> = stations.iter().copied().collect();
        if moving.len() != stations.len() || base.indices.len() != base.face_ids.len() * 3 {
            return Err(Refusal::Layout);
        }
        // The indexed graph is invariant. Validate closed directed edge
        // incidence, face ownership and genus once, then require an injective
        // position map on each trial.
        let mut directed = HashMap::new();
        let mut used = HashSet::new();
        for (tri, &owner) in base.indices.as_chunks::<3>().0.iter().zip(&base.face_ids) {
            let wall = owners.walls.contains(&owner);
            let cap = owners.caps.contains(&owner);
            for j in 0..3 {
                let a = tri[j];
                let b = tri[(j + 1) % 3];
                let mobile = moving.contains(&(a as usize));
                if a == b
                    || a as usize >= points.len()
                    || directed.insert((a, b), owner).is_some()
                    || (!cap && wall != mobile)
                {
                    return Err(Refusal::Layout);
                }
                used.insert(a);
            }
        }
        if used.len() != points.len()
            || base.face_ids.len() != 2 * points.len()
            || directed
                .keys()
                .any(|&(a, b)| !directed.contains_key(&(b, a)))
        {
            return Err(Refusal::Layout);
        }
        // The cyclic material edges must separate a cap from a wall.
        // An internal diagonal with the same endpoints is insufficient.
        for (ring, cap) in stations.chunks_exact(RIM_STATIONS).zip(owners.caps) {
            for (&i, &j) in ring.iter().zip(ring.iter().cycle().skip(1)) {
                let (i, j) = (i as u32, j as u32);
                if directed.get(&(i, j)) != Some(&cap)
                    || !directed
                        .get(&(j, i))
                        .is_some_and(|id| owners.walls.contains(id))
                {
                    return Err(Refusal::Layout);
                }
            }
        }
        let binding =
            motion::Binding::capture(brep, &base, &owners, &points, &moving, program.angles)?;
        let precise = precise_points(brep, segments, &points)?;
        let plan = Plan {
            precise,
            binding,
            program,
            segments,
            base,
            stations,
            owners,
        };
        plan.check(brep, plan.base.clone())?;
        Ok(plan)
    }
}

fn precise_points(
    brep: &BRepSolid,
    segments: u32,
    points: &HashMap<[u32; 3], usize>,
) -> Result<Vec<Point3>, Refusal> {
    let mut out: Vec<Option<Point3>> = vec![None; points.len()];
    let collect = |out: &mut [Option<Point3>], p: Point3| -> Result<(), Refusal> {
        if let Some(&i) = points.get(&key(xyz(p))) {
            if let Some(q) = out[i] {
                if (p - q).norm() > 1e-9 {
                    return Err(Refusal::Layout);
                }
            } else {
                out[i] = Some(p);
            }
        }
        Ok(())
    };
    for v in brep.topology.vertices.values() {
        collect(&mut out, v.point)?;
    }
    if out.iter().any(Option::is_none) {
        for p in vcad_kernel_tessellate::frozen::joined_samples(brep, segments) {
            collect(&mut out, p)?;
        }
    }
    out.into_iter().map(|p| p.ok_or(Refusal::Layout)).collect()
}

fn xyz(p: Point3) -> [f32; 3] {
    [p.x as f32, p.y as f32, p.z as f32]
}
fn key(p: [f32; 3]) -> [u32; 3] {
    p.map(|v| if v == 0. { 0 } else { v.to_bits() })
}

fn unique(mesh: &TriangleMesh) -> Result<HashMap<[u32; 3], usize>, Refusal> {
    let mut map = HashMap::with_capacity(mesh.num_vertices());
    for (i, &p) in mesh.vertices.as_chunks::<3>().0.iter().enumerate() {
        if p.iter().any(|v| !v.is_finite()) || map.insert(key(p), i).is_some() {
            return Err(Refusal::Layout);
        }
    }
    Ok(map)
}

#[derive(PartialEq)]
struct Owners {
    caps: [u32; 2],
    walls: [u32; 2],
}

// The top wire traverses the material stations in reverse order.
// construct() emits the same cyclic material order for every admitted pair.
fn wires(b: &BRepSolid) -> Result<(Owners, Vec<Point3>), Refusal> {
    let t = &b.topology;
    let mut caps = Vec::new();
    let mut walls = Vec::new();
    let mut points = Vec::new();
    for (i, id) in t.solid_faces(b.solid_id).enumerate() {
        let f = &t.faces[id];
        let kind = b.geometry.surfaces[f.surface_index].surface_type();
        if !f.inner_loops.is_empty() {
            if f.inner_loops.len() != 1 || kind != SurfaceKind::Plane {
                return Err(Refusal::Layout);
            }
            caps.push(i as u32);
            let ring = t.loop_vertices(f.inner_loops[0]);
            if ring.len() != RIM_STATIONS {
                return Err(Refusal::Layout);
            }
            points.extend(ring.iter().map(|&v| t.vertices[v].point));
        } else if f.orientation == Orientation::Reversed && kind == SurfaceKind::Cylinder {
            walls.push(i as u32);
        }
    }
    Ok((
        Owners {
            caps: caps.try_into().map_err(|_| Refusal::Layout)?,
            walls: walls.try_into().map_err(|_| Refusal::Layout)?,
        },
        points,
    ))
}

impl Plan<'_> {
    /// Attempt a step. Only the tool parameters can change. A refusal
    /// never modifies the plan or a previously accepted sample.
    pub fn replay(
        &self,
        program: &Program,
        segments: u32,
        tools: Tools,
    ) -> Result<Sample, Refusal> {
        if !std::ptr::eq(program, &*self.program) || segments != self.segments {
            return Err(Refusal::Context);
        }
        Ok(self.trial(program.build(tools)?)?.0)
    }

    fn trial(&self, part: Solid) -> Result<(Sample, Vec<Point3>), Refusal> {
        let b = part.as_brep().ok_or(Refusal::Opening)?;
        let (owners, rim) = wires(b)?;
        if owners != self.owners || rim.len() != self.stations.len() {
            return Err(Refusal::Layout);
        }
        let mut mesh = self.base.clone();
        for (&i, &p) in self.stations.iter().zip(&rim) {
            mesh.vertices[3 * i..3 * i + 3].copy_from_slice(&xyz(p));
        }
        unique(&mesh)?;
        Ok((self.check(b, mesh)?, rim))
    }

    fn check(&self, b: &BRepSolid, mesh: TriangleMesh) -> Result<Sample, Refusal> {
        let t = &b.topology;
        let faces: Vec<_> = t.solid_faces(b.solid_id).map(|id| &t.faces[id]).collect();
        let point = |i: u32| {
            let p = &mesh.vertices[3 * i as usize..];
            Point3::new(p[0] as f64, p[1] as f64, p[2] as f64)
        };
        let mut normals = Vec::with_capacity(mesh.indices.len());
        for (k, tri) in mesh.indices.as_chunks::<3>().0.iter().enumerate() {
            let face = faces
                .get(mesh.face_ids[k] as usize)
                .ok_or(Refusal::Layout)?;
            let s = b.geometry.surfaces[face.surface_index].as_ref();
            let [a, b, c] = tri.map(point);
            let cross = (b - a).cross(c - a);
            for &id in tri {
                let p = if self.owners.walls.contains(&mesh.face_ids[k])
                    || self.owners.caps.contains(&mesh.face_ids[k])
                {
                    point(id)
                } else {
                    self.precise[id as usize]
                };
                let uv = invert_uv(s, &p).map_err(|_| Refusal::Layout)?;
                let mut n = *s.normal(uv);
                if face.orientation == Orientation::Reversed {
                    n = -n;
                }
                let area = cross.dot(n);
                if !area.is_finite() || area <= 0. {
                    return Err(Refusal::Inverted(k));
                }
                normals.push(n);
            }
        }
        Ok(Sample { mesh, normals })
    }
}
