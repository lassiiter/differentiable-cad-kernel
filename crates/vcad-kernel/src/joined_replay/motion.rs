//! Scatter analytic station velocities to the welded mesh, and transpose
//! that scatter for losses which use split normals at shared positions.
use super::*;
use vcad_kernel_booleans::joined_bore::{Motion, Station};
use vcad_kernel_math::Transform;

const ARC: usize = RIM_STATIONS / 2 + 1;

/// Velocities or cotangents in the indexed sample's own buffer order.
pub struct Fields {
    /// One vector per welded vertex.
    pub positions: Vec<Vec3>,
    /// One vector per index, including repeated uses of the same position.
    pub normals: Vec<Vec3>,
}

/// An immutable, guarded evaluation at one set of ordered tool parameters.
pub struct Evaluation<'a> {
    plan: Source<'a, Plan<'a>>,
    tools: Tools,
    sample: Sample,
    positions: Vec<Point3>,
    stations: Vec<Station>,
}

impl Evaluation<'_> {
    /// Original display mesh together with the unrounded split wall normals.
    pub fn sample(&self) -> &Sample {
        &self.sample
    }

    /// Posed positions at native f64 precision, including the fixed stock.
    pub fn positions(&self) -> &[Point3] {
        &self.positions
    }
}

pub(super) struct Binding {
    // (destination slot, local station). Positions have a single owner.
    vertices: Vec<(usize, usize)>,
    corners: Vec<(usize, usize)>,
    rotate: Transform,
    unrotate: Transform,
}

impl Binding {
    pub(super) fn capture(
        b: &BRepSolid,
        mesh: &TriangleMesh,
        owners: &Owners,
        points: &HashMap<[u32; 3], usize>,
        moving: &HashSet<usize>,
        angles: [f64; 2],
    ) -> Result<Self, Refusal> {
        let t = &b.topology;
        let faces: Vec<_> = t.solid_faces(b.solid_id).collect();
        let mut vertices = Vec::with_capacity(moving.len());
        let mut uses = HashMap::new();
        let mut unique = HashSet::new();
        for (owner, &wall) in owners.walls.iter().enumerate() {
            let id = faces[wall as usize];
            let chain = t.loop_vertices(t.faces[id].outer_loop);
            if chain.len() != 2 * ARC {
                return Err(Refusal::Layout);
            }
            // The builder emits the lower chain backwards, then the upper
            // chain forwards. Keep both endpoint uses for the normal field.
            for (j, v) in chain.into_iter().enumerate() {
                let k = if j < ARC { ARC - 1 - j } else { j - ARC };
                let station = owner * ARC + k;
                let slot = *points
                    .get(&key(xyz(t.vertices[v].point)))
                    .ok_or(Refusal::Layout)?;
                if uses.insert((wall, slot), station).is_some() {
                    return Err(Refusal::Layout);
                }
                // The terminal station is also the next wall's initial
                // station. Its position must receive its force exactly once.
                if k + 1 < ARC {
                    if !unique.insert(slot) {
                        return Err(Refusal::Layout);
                    }
                    vertices.push((slot, station));
                }
            }
        }
        if unique != *moving {
            return Err(Refusal::Layout);
        }
        let mut corners = Vec::new();
        let mut seen = HashSet::new();
        for (corner, &slot) in mesh.indices.iter().enumerate() {
            let face = mesh.face_ids[corner / 3];
            if owners.walls.contains(&face) {
                let id = (face, slot as usize);
                corners.push((corner, *uses.get(&id).ok_or(Refusal::Layout)?));
                seen.insert(id);
            }
        }
        if seen.len() != uses.len() {
            return Err(Refusal::Layout);
        }
        let [x, z] = angles.map(f64::to_radians);
        let rotate = Transform::rotation_z(z).then(&Transform::rotation_x(x));
        let unrotate = Transform::rotation_x(-x).then(&Transform::rotation_z(-z));
        Ok(Self {
            vertices,
            corners,
            rotate,
            unrotate,
        })
    }
}

pub(super) fn finite(v: &Vec3) -> bool {
    v.x.is_finite() && v.y.is_finite() && v.z.is_finite()
}

impl Plan<'_> {
    /// Rebuild and check exactly once. The resulting derivative maps use
    /// only analytic station data and the captured sparse binding.
    pub fn evaluate(
        &self,
        program: &Program,
        segments: u32,
        tools: Tools,
    ) -> Result<Evaluation<'_>, Refusal> {
        Self::evaluate_from(Source::Borrowed(self), program, segments, tools)
    }

    pub(super) fn evaluate_from<'a>(
        plan: Source<'a, Plan<'a>>,
        program: &Program,
        segments: u32,
        tools: Tools,
    ) -> Result<Evaluation<'a>, Refusal> {
        if !std::ptr::eq(program, &*plan.program) || segments != plan.segments {
            return Err(Refusal::Context);
        }
        let joined = program.joined(tools)?;
        let stations: Vec<_> = joined.stations().collect();
        if stations.len() != 2 * ARC {
            return Err(Refusal::Layout);
        }
        let (mut sample, rim) = plan.trial(program.place(joined.body))?;
        let mut positions = plan.precise.clone();
        for (&i, p) in plan.stations.iter().zip(rim) {
            positions[i] = p;
        }
        // Retain the f32 orientation check above. Also certify the exact
        // normals against the actual output triangles before returning them.
        let display = |i: u32| {
            let p = &sample.mesh.vertices[3 * i as usize..];
            Point3::new(p[0] as f64, p[1] as f64, p[2] as f64)
        };
        for &(corner, id) in &plan.binding.corners {
            let n = plan.binding.rotate.apply_vec(&stations[id].normal);
            let tri = corner / 3;
            let [a, b, c] = sample.mesh.indices.as_chunks::<3>().0[tri].map(display);
            let area = (b - a).cross(c - a).dot(n);
            if !area.is_finite() || area <= 0. {
                return Err(Refusal::Inverted(tri));
            }
            sample.normals[corner] = n;
        }
        Ok(Evaluation {
            plan,
            tools,
            sample,
            positions,
            stations,
        })
    }

    pub(super) fn validate(&self, eval: &Evaluation<'_>, tools: Tools) -> Result<(), Refusal> {
        if !std::ptr::eq(self, &*eval.plan) || tools != eval.tools {
            return Err(Refusal::Context);
        }
        Ok(())
    }

    /// Apply the six-input Jacobian at a specific guarded evaluation.
    pub fn push(
        &self,
        eval: &Evaluation<'_>,
        tools: Tools,
        direction: Tools,
    ) -> Result<Fields, Refusal> {
        self.validate(eval, tools)?;
        if !direction.iter().flatten().all(|v| v.is_finite()) {
            return Err(Refusal::Seed);
        }
        let motion = Motion {
            radii: direction.map(|v| v[0]),
            centers: direction.map(|v| Vec3::new(v[1], v[2], 0.)),
        };
        let mut positions = vec![Vec3::zeros(); eval.positions.len()];
        let mut normals = vec![Vec3::zeros(); eval.sample.normals.len()];
        let binding = &self.binding;
        let mut rates = Vec::with_capacity(eval.stations.len());
        for station in &eval.stations {
            let (dp, dn) = station.push(motion);
            let pair = (binding.rotate.apply_vec(&dp), binding.rotate.apply_vec(&dn));
            if !finite(&pair.0) || !finite(&pair.1) {
                return Err(Refusal::Seed);
            }
            rates.push(pair);
        }
        for &(i, s) in &binding.vertices {
            positions[i] = rates[s].0;
        }
        for &(i, s) in &binding.corners {
            normals[i] = rates[s].1;
        }
        Ok(Fields { positions, normals })
    }

    /// Transpose the full position and corner map in one station pass.
    pub fn pull(
        &self,
        eval: &Evaluation<'_>,
        tools: Tools,
        force: &Fields,
    ) -> Result<Tools, Refusal> {
        self.validate(eval, tools)?;
        if force.positions.len() != eval.positions.len()
            || force.normals.len() != eval.sample.normals.len()
            || !force.positions.iter().chain(&force.normals).all(finite)
        {
            return Err(Refusal::Seed);
        }
        let mut weights = vec![(Vec3::zeros(), Vec3::zeros()); eval.stations.len()];
        let binding = &self.binding;
        for &(i, s) in &binding.vertices {
            weights[s].0 += force.positions[i];
        }
        for &(i, s) in &binding.corners {
            weights[s].1 += force.normals[i];
        }
        let mut gradient = [[0.; 3]; 2];
        for (station, (p, n)) in eval.stations.iter().zip(weights) {
            let dual = station.pull(
                binding.unrotate.apply_vec(&p),
                binding.unrotate.apply_vec(&n),
            );
            for (i, row) in gradient.iter_mut().enumerate() {
                row[0] += dual.radii[i];
                row[1] += dual.centers[i].x;
                row[2] += dual.centers[i].y;
            }
        }
        if !gradient.iter().flatten().all(|v| v.is_finite()) {
            return Err(Refusal::Seed);
        }
        Ok(gradient)
    }
}
