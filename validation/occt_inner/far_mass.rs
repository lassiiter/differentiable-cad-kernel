//! Translating the same f64 closed box must preserve its mass tensor
//! and shape derivatives. Input vertices are constructed independently
//! of the display and seam tessellators.
use vcad_kernel::vcad_kernel_math::{Point3, Vec3};
use vcad_kernel_diff::{
    contract_sensitivity, mass_properties_with_derivative, mesh_volume, volume_gradient,
    volume_with_derivative, volume_with_second_derivative, SeamMesh, SeamMeshSecond,
};

fn main() {
    let faces = vec![
        [0, 2, 1],
        [0, 3, 2],
        [4, 5, 6],
        [4, 6, 7],
        [0, 1, 5],
        [0, 5, 4],
        [2, 3, 7],
        [2, 7, 6],
        [1, 2, 6],
        [1, 6, 5],
        [3, 0, 4],
        [3, 4, 7],
    ];
    for angle in [0_f64, 37.] {
        let (s, c) = angle.to_radians().sin_cos();
        let rot = |x, y, z| Vec3::new(c * x - s * y, s * x + c * y, z);
        for t in [0., 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9] {
            let o = Point3::new(t, -2. * t, 3. * t);
            let corners = [
                [0., 0., 0.],
                [1., 0., 0.],
                [1., 1., 0.],
                [0., 1., 0.],
                [0., 0., 1.],
                [1., 0., 1.],
                [1., 1., 1.],
                [0., 1., 1.],
            ];
            let pos = corners
                .map(|[x, y, z]| o + rot(x * 4., y * 3., z * 2.))
                .to_vec();
            for k in 0..3 {
                let vel = corners
                    .map(|[x, y, z]| match k {
                        0 => rot(x, 0., 0.),
                        1 => Vec3::new(2., -3., 1.),
                        _ => rot(x, -0.5 * y, 2. * z) + Vec3::new(-1., 0.25, 3.),
                    })
                    .to_vec();
                let acc = corners
                    .map(|[_, y, _]| {
                        if k == 2 {
                            rot(0., y, 0.)
                        } else {
                            Vec3::zeros()
                        }
                    })
                    .to_vec();
                let m = SeamMesh {
                    positions: pos.clone(),
                    velocities: vel.clone(),
                    triangles: faces.clone(),
                    recipes: vec![],
                };
                let m2 = SeamMeshSecond {
                    positions: pos.clone(),
                    velocities: vel,
                    accelerations: acc,
                    triangles: faces.clone(),
                    recipes: vec![],
                };
                let (p, d) = mass_properties_with_derivative(&m, 2.5);
                let (v, dv) = volume_with_derivative(&m);
                let (v2, dv2, a) = volume_with_second_derivative(&m2);
                let g = volume_gradient(&pos, &faces);
                let rev = contract_sensitivity(&m, &g);
                let volume = mesh_volume(&pos, &faces);
                let pack = |p: vcad_kernel_diff::MassProperties<f64>| {
                    let mut x = vec![p.volume, p.mass, p.centroid.x, p.centroid.y, p.centroid.z];
                    x.extend(p.inertia_centroid.into_iter().flatten());
                    x.extend(p.inertia_origin.into_iter().flatten());
                    x
                };
                let mut grad = Vec::new();
                for q in g {
                    grad.extend([q.x, q.y, q.z]);
                }
                println!(
                    "[{angle},{t},{k},{:?},{:?},{:?},{grad:?}]",
                    pack(p),
                    pack(d),
                    [volume, v, dv, v2, dv2, a, rev]
                );
            }
        }
    }
}
