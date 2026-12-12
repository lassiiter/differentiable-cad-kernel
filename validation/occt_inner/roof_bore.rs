//! Round through-cut API, native trim motion and fresh central differences.
use vcad_kernel::vcad_kernel_step::write_step_to_buffer;
use vcad_kernel::vcad_kernel_tessellate::{
    frozen::{capture_plan, evaluate_plan, mesh_volume},
    tessellate_brep_with, TessellationParams,
};
use vcad_kernel::{
    vcad_kernel_math::{Point3, Vec3},
    vcad_kernel_primitives::{make_cube, BRepSolid},
    Solid,
};
use vcad_kernel_diff::{
    evaluate_with_pullback, evaluate_with_second_derivative, evaluate_with_sensitivity,
    volume_with_second_derivative, ParamSeeding, SecondOrderSeeding, SurfaceSeed,
};
use vcad_kernel_nurbs::BSplineSurface;

pub(crate) fn build([z, x, y, radius]: [f64; 4], angle: f64) -> BRepSolid {
    let mut b = make_cube(12., 10., 8.);
    let mut net = Vec::new();
    for j in 0..4 {
        for i in 0..4 {
            let h = if (1..=2).contains(&i) && (1..=2).contains(&j) {
                16. * z / 9.
            } else {
                0.
            };
            net.push(Point3::new(4. * i as f64, 10. * j as f64 / 3., 8. + h));
        }
    }
    let k = vec![0., 0., 0., 0., 1., 1., 1., 1.];
    b.geometry.surfaces[1] = Box::new(BSplineSurface::new(net, 4, 4, k.clone(), k, 3, 3));
    let pose = |s: Solid| s.rotate(angle, 0., 0.).translate(2., -3., 1.);
    let c = pose(Solid::from_brep(b))
        .difference(&pose(Solid::cylinder(radius, 18., 64).translate(x, y, -1.)));
    if let Some(reason) = c.why_not_brep() {
        println!("fallback={reason:?}");
    }
    if let Some(b) = c.as_brep() {
        println!("faces={}", b.topology.faces.len());
    }
    assert_eq!(c.why_not_brep(), None);
    let b = c.as_brep().unwrap().clone();
    assert_eq!(b.topology.faces.len(), 7);
    assert!(b
        .topology
        .half_edges
        .values()
        .all(|e| e.twin.is_some() && e.loop_id.is_some()));
    b
}

pub(crate) fn seed(a: f64, k: usize) -> ParamSeeding {
    let (s, c) = a.to_radians().sin_cos();
    let dz = Vec3::new(0., -s, c);
    let dy = Vec3::new(0., c, s);
    let dx = Vec3::x();
    let mut seed = ParamSeeding::new();
    if k == 0 {
        for index in [5, 6, 9, 10] {
            seed.seed(
                1,
                SurfaceSeed::BSplineControlPoint {
                    index,
                    velocity: dz * (16. / 9.),
                },
            );
        }
    } else {
        seed.seed(
            6,
            if k == 3 {
                SurfaceSeed::CylinderRadius { rate: 1. }
            } else {
                SurfaceSeed::Translate {
                    velocity: if k == 1 { dx } else { dy },
                }
            },
        );
    }
    seed
}

fn main() {
    let mut args = std::env::args().skip(1);
    let output = args.next().unwrap();
    let n = args.next().unwrap().parse().unwrap();
    let a: f64 = args.next().unwrap().parse().unwrap();
    let p: [f64; 4] = std::array::from_fn(|_| args.next().unwrap().parse().unwrap());
    let b = build(p, a);
    let stations = b.topology.trim_stations.len();
    std::fs::write(output, write_step_to_buffer(&b).unwrap()).unwrap();
    let params = TessellationParams::from_segments(n);
    let plan = capture_plan(&b, &params).unwrap();
    let count = plan.nodes.len();
    let mut edges = std::collections::BTreeMap::new();
    let mut gv = vec![Vec3::zeros(); count];
    for tri in &plan.triangles {
        for i in 0..3 {
            let [j, k, l] = [i, (i + 1) % 3, (i + 2) % 3].map(|t| tri[t] as usize);
            edges.entry((j.min(k), j.max(k))).or_insert([0, 0])[usize::from(j > k)] += 1;
            gv[j] += plan.base_positions[k]
                .coords()
                .cross(plan.base_positions[l].coords())
                / 6.;
        }
    }
    let bad = edges.values().filter(|e| **e != [1, 1]).count();
    let v = mesh_volume(&plan.base_positions, &plan.triangles);
    let weights: Vec<_> = (0..count)
        .map(|i| {
            let r = i as f64;
            Vec3::new((0.7 * r).cos(), r.sin(), (3. * r).cos())
        })
        .collect();
    let pull = evaluate_with_pullback(&b, &plan, &weights).unwrap();
    let volume = evaluate_with_pullback(&b, &plan, &gv).unwrap();
    let display = tessellate_brep_with(&b, params);
    let mut displayed = 0.;
    for t in display.indices.chunks_exact(3) {
        let [a, b, c] = [0, 1, 2].map(|i| {
            let p = &display.vertices[3 * t[i] as usize..];
            Vec3::new(p[0] as f64, p[1] as f64, p[2] as f64)
        });
        displayed += a.dot(b.cross(c)) / 6.;
    }
    let open = display.boundary_edges().len();
    let excess = display.non_manifold_edges().len();
    println!("nodes={count} stations={stations} bad={bad} volume={v} displayed={displayed} open={open} excess={excess}");
    for k in 0..4 {
        let seed = seed(a, k);
        let m = evaluate_with_sensitivity(&b, &plan, &seed).unwrap();
        let dot = |x: &[Vec3]| weights.iter().zip(x).map(|(a, b)| a.dot(*b)).sum::<f64>();
        let rev = pull.contract_checked(&seed).unwrap();
        let dv = volume.contract_checked(&seed).unwrap();
        let forward = dot(&m.velocities);
        let second =
            evaluate_with_second_derivative(&b, &plan, &SecondOrderSeeding::linear(seed)).unwrap();
        let (_, d1, d2) = volume_with_second_derivative(&second);
        for h in [0.0005, 0.00025] {
            let [lo, hi] = [-h, h].map(|step| {
                let mut q = p;
                q[k] += step;
                let moved = build(q, a);
                let frozen = evaluate_plan(&moved, &plan).unwrap();
                let fresh = capture_plan(&moved, &params).unwrap();
                let fv = mesh_volume(&fresh.base_positions, &fresh.triangles);
                let vol = mesh_volume(&frozen.positions, &plan.triangles);
                // Face slots follow the shell's order, with the base at
                // zero, roof at one and the cylindrical wall at six.
                let changed = (0..7).fold(0u32, |mask, i| {
                    let a = plan
                        .triangles
                        .iter()
                        .zip(&plan.triangle_faces)
                        .filter(|(_, f)| **f == i);
                    let b = fresh
                        .triangles
                        .iter()
                        .zip(&fresh.triangle_faces)
                        .filter(|(_, f)| **f == i);
                    if a.eq(b) {
                        mask
                    } else {
                        mask | (1 << i)
                    }
                });
                let same = fresh.triangles == plan.triangles;
                let drift = if same {
                    assert_eq!(fresh.base_positions.len(), frozen.positions.len());
                    frozen
                        .positions
                        .iter()
                        .zip(&fresh.base_positions)
                        .map(|(a, b)| (*a - *b).norm())
                        .fold(0., f64::max)
                } else {
                    -1.
                };
                (frozen.positions, vol, fv, same, drift, changed)
            });
            let vel: Vec<_> =
                hi.0.iter()
                    .zip(&lo.0)
                    .map(|(u, v)| (*u - *v) / (2. * h))
                    .collect();
            let acc: Vec<_> =
                hi.0.iter()
                    .zip(&lo.0)
                    .zip(&plan.base_positions)
                    .map(|((u, v), p)| ((*u - *p) + (*v - *p)) / (h * h))
                    .collect();
            let err = |x: &[Vec3], y: &[Vec3]| {
                x.iter()
                    .zip(y)
                    .map(|(a, b)| (*a - *b).norm())
                    .fold(0., f64::max)
            };
            println!("k={k} h={h} rev={rev} fwd={forward} fd={} velocity={} acceleration={} dv={dv} d1={d1} d2={d2} vol_fd={} acc_fd={} fresh_fd={} same={} faces={} drift={}",dot(&vel),err(&vel,&m.velocities),err(&acc,&second.accelerations),(hi.1-lo.1)/(2.*h),(hi.1+lo.1-2.*v)/(h*h),(hi.2-lo.2)/(2.*h),hi.3&&lo.3,hi.5|lo.5,if hi.3&&lo.3 {hi.4.max(lo.4)} else {-1.});
        }
    }
}
