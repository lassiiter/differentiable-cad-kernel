use solidgrad_math::{Transform, Vec3};

// Columns of a rotation, or angular velocities per authored Euler angle.
#[derive(Clone, Copy)]
pub(super) struct Columns(pub(super) [Vec3; 3]);
impl Columns {
    pub(super) fn apply(self, v: Vec3) -> Vec3 {
        let [x, y, z] = self.0;
        x * v.x + y * v.y + z * v.z
    }
    pub(super) fn transpose(self, v: Vec3) -> Vec3 {
        Vec3::new(self.0[0].dot(v), self.0[1].dot(v), self.0[2].dot(v))
    }
}

pub(super) fn euler(angles: [f64; 3]) -> (Columns, Columns) {
    let [x, y, z] = angles.map(f64::to_radians);
    let rx = Transform::rotation_x(x);
    let r = rx
        .then(&Transform::rotation_y(y))
        .then(&Transform::rotation_z(z));
    let rotation = Columns([Vec3::x(), Vec3::y(), Vec3::z()].map(|n| r.apply_vec(&n)));
    // Spatial angular columns of Rx Ry Rz in radians per degree.
    let axes = Columns(
        [Vec3::x(), rx.apply_vec(&Vec3::y()), rotation.0[2]].map(|axis| axis * 1_f64.to_radians()),
    );
    (rotation, axes)
}
