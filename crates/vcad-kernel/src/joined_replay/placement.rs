//! Pose edits reuse the original local material coordinates. They never
//! compose a new rotation onto the previous trial's rounded display mesh.
use super::*;
use vcad_kernel_math::Transform;

/// Absolute pose, or its tangent or cotangent, in degrees and millimeters.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Placement {
    /// Rotation about X followed by rotation about Z.
    pub angles: [f64; 2],
    /// World translation after rotation.
    pub shift: [f64; 3],
}

/// Eleven independent inputs, directions or adjoints.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Parameters {
    /// Radius, X and Y for each tool, before placement.
    pub tools: Tools,
    /// Rigid placement of the whole result.
    pub pose: Placement,
}

/// Guarded sample at an explicit pose. Borrows the immutable evaluation
/// of the original tool state, so changing pose requires no Boolean call.
pub struct Placed<'a> {
    pub(super) source: Source<'a, Evaluation<'a>>,
    pose: Placement,
    rotation: Transform,
    inverse: Transform,
    pub(super) positions: Vec<Point3>,
    pub(super) sample: Sample,
}

impl Placed<'_> {
    /// Posed positions in welded vertex order.
    pub fn positions(&self) -> &[Point3] {
        &self.positions
    }
    /// Display mesh with corresponding unrounded split normals.
    pub fn sample(&self) -> &Sample {
        &self.sample
    }
}

fn vector([x, y, z]: [f64; 3]) -> Vec3 {
    Vec3::new(x, y, z)
}

impl Placement {
    fn finite(&self) -> bool {
        self.angles.iter().chain(&self.shift).all(|s| s.is_finite())
    }

    // Angular velocities in the world frame for one degree of each input.
    fn axes(&self) -> [Vec3; 2] {
        let (s, c) = self.angles[1].to_radians().sin_cos();
        let unit = 1_f64.to_radians();
        [Vec3::new(c, s, 0.) * unit, Vec3::z() * unit]
    }
}

impl Plan<'_> {
    /// Repose a checked tool evaluation, validating the final f32 positions
    /// and triangle orientation again. No mutation on failure.
    pub fn place<'a>(
        &'a self,
        source: &'a Evaluation<'a>,
        x: Parameters,
    ) -> Result<Placed<'a>, Refusal> {
        self.place_with(Source::Borrowed(source), x, |_, p| p)
    }

    pub(super) fn place_with<'a>(
        &self,
        source: Source<'a, Evaluation<'a>>,
        x: Parameters,
        local: impl Fn(usize, Point3) -> Point3,
    ) -> Result<Placed<'a>, Refusal> {
        self.validate(&source, x.tools)?;
        if !x.pose.finite() {
            return Err(Refusal::Context);
        }
        let pose = x.pose;
        let [rx, rz] = pose.angles.map(f64::to_radians);
        let [ox, oz] = self.program.angles.map(f64::to_radians);
        // Rz(new) Rx(new) Rx(old)^T Rz(old)^T
        let rotation = if self.program.angles == pose.angles {
            Transform::identity()
        } else {
            Transform::rotation_z(rz)
                .then(&Transform::rotation_x(rx - ox))
                .then(&Transform::rotation_z(-oz))
        };
        let inverse = rotation.inverse().ok_or(Refusal::Context)?;
        let origin = Point3::origin() + vector(self.program.shift);
        let target = Point3::origin() + vector(pose.shift);
        let mut mesh = source.sample().mesh.clone();
        let mut positions = Vec::with_capacity(source.positions().len());
        for (&p, v) in source
            .positions()
            .iter()
            .zip(mesh.vertices.chunks_exact_mut(3))
        {
            let p = local(positions.len(), p);
            let q = if self.program.angles == pose.angles && self.program.shift == pose.shift {
                p
            } else {
                target + rotation.apply_vec(&(p - origin))
            };
            positions.push(q);
            v.copy_from_slice(&xyz(q));
        }
        // Connectivity was certified at capture. Distinct f32 slots
        // preserve all directed incidence pairs after placement.
        unique(&mesh)?;
        let normals: Vec<_> = source
            .sample()
            .normals
            .iter()
            .map(|v| rotation.apply_vec(v))
            .collect();
        let point = |i: u32| {
            let v = &mesh.vertices[3 * i as usize..];
            Vec3::new(v[0] as f64, v[1] as f64, v[2] as f64)
        };
        for (k, tri) in mesh.indices.as_chunks::<3>().0.iter().enumerate() {
            let [a, b, c] = tri.map(point);
            let cross = (b - a).cross(c - a);
            for &n in &normals[k * 3..k * 3 + 3] {
                let s = cross.dot(n);
                if !s.is_finite() || s <= 0. {
                    return Err(Refusal::Inverted(k));
                }
            }
        }
        Ok(Placed {
            source,
            pose,
            rotation,
            inverse,
            positions,
            sample: Sample { mesh, normals },
        })
    }

    /// Directional derivative through both tool motion and rigid placement.
    pub fn push_placed(
        &self,
        state: &Placed<'_>,
        x: Parameters,
        d: Parameters,
    ) -> Result<Fields, Refusal> {
        if x.pose != state.pose {
            return Err(Refusal::Context);
        }
        if !d.pose.finite() {
            return Err(Refusal::Seed);
        }
        let mut fields = self.push(&state.source, x.tools, d.tools)?;
        let [u, v] = x.pose.axes();
        let omega = u * d.pose.angles[0] + v * d.pose.angles[1];
        let origin = Point3::origin() + vector(x.pose.shift);
        for (dp, &p) in fields.positions.iter_mut().zip(&state.positions) {
            *dp = state.rotation.apply_vec(dp) + omega.cross(p - origin) + vector(d.pose.shift);
        }
        for (dn, &n) in fields.normals.iter_mut().zip(&state.sample.normals) {
            *dn = state.rotation.apply_vec(dn) + omega.cross(n);
        }
        if !fields
            .positions
            .iter()
            .chain(&fields.normals)
            .all(motion::finite)
        {
            return Err(Refusal::Seed);
        }
        Ok(fields)
    }

    /// Accumulate angular moments, translation forces and the two local
    /// tool adjoints. A translation never contributes to a normal.
    pub fn pull_placed(
        &self,
        state: &Placed<'_>,
        x: Parameters,
        f: &Fields,
    ) -> Result<Parameters, Refusal> {
        if x.pose != state.pose {
            return Err(Refusal::Context);
        }
        self.validate(&state.source, x.tools)?;
        if f.positions.len() != state.positions.len()
            || f.normals.len() != state.sample.normals.len()
        {
            return Err(Refusal::Seed);
        }
        let mut torque = Vec3::zeros();
        let mut force = Vec3::zeros();
        let origin = Point3::origin() + vector(x.pose.shift);
        let positions = f
            .positions
            .iter()
            .zip(&state.positions)
            .map(|(&dp, &p)| {
                force += dp;
                torque += (p - origin).cross(dp);
                state.inverse.apply_vec(&dp)
            })
            .collect();
        let normals = f
            .normals
            .iter()
            .zip(&state.sample.normals)
            .map(|(&dn, &n)| {
                torque += n.cross(dn);
                state.inverse.apply_vec(&dn)
            })
            .collect();
        let tools = self.pull(&state.source, x.tools, &Fields { positions, normals })?;
        let pose = Placement {
            angles: x.pose.axes().map(|v| torque.dot(v)),
            shift: [force.x, force.y, force.z],
        };
        if !pose.finite() {
            return Err(Refusal::Seed);
        }
        Ok(Parameters { tools, pose })
    }
}
