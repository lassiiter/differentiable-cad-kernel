//! Signed distances from points to a triangle mesh.
//!
//! Adapted from `clearance.rs` in vcad's `vcad-kernel-tessellate`, which is labeled MIT.
//! Copyright 2026 Municipal Robotics Corporation. Changed by Tristan Lassiter. See NOTICE.

type Tri = [[f64; 3]; 3];

/// Distances from points to a mesh. Positions and queries use world coordinates.
/// The BVH uses offsets from one mesh vertex to avoid rounding projection
/// results back into a large world frame before measuring distances.
pub struct MeshQuery {
    origin: [f64; 3],
    bvh: TriBvh,
    indices: Vec<[u32; 3]>,
}

/// A closest point on the tessellation and the active distance derivative.
/// At ties (e.g. the medial axis) the chosen triangle gives just one
/// branch. At zero distance the gradient is absent.
#[derive(Debug, Clone, Copy)]
pub struct DistanceSample {
    /// Negative in material. Requires a closed, consistently wound mesh.
    pub distance: f64,
    /// Closest point in world coordinates.
    pub point: [f64; 3],
    /// Indices into the original frozen positions.
    pub vertices: [u32; 3],
    /// Barycentric coordinates of the closest point on these vertices.
    pub weights: [f64; 3],
    /// Partial derivative of signed distance with respect to the query point.
    pub gradient: Option<[f64; 3]>,
}

impl MeshQuery {
    /// Refuses empty, nonfinite, out-of-range and zero-area triangles. This does
    /// not certify that the mesh is closed or wound outward.
    pub fn new(positions: &[[f64; 3]], triangles: &[[u32; 3]]) -> Option<Self> {
        if u32::try_from(triangles.len()).is_err() {
            return None;
        }
        let origin = *positions.get(triangles.first()?[0] as usize)?;
        let mut tris = Vec::with_capacity(triangles.len());
        for face in triangles {
            let mut t = [[0.0; 3]; 3];
            for (p, &i) in t.iter_mut().zip(face) {
                *p = sub(*positions.get(i as usize)?, origin);
            }
            let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
            let area = dot(n, n).sqrt();
            if area == 0.0 || !area.is_finite() {
                return None;
            }
            tris.push(t);
        }
        let (bvh, order) = TriBvh::from_triangles(&tris);
        let indices = order.iter().map(|&i| triangles[i as usize]).collect();
        Some(Self {
            origin,
            bvh,
            indices,
        })
    }

    fn local(&self, p: [f64; 3]) -> [f64; 3] {
        [0, 1, 2].map(|k| p[k] - self.origin[k])
    }

    /// Signed distance to the triangle mesh. For multiple overlapping
    /// components this considers all triangles, including buried faces.
    /// Returns None if there is no finite closest point.
    pub fn sample(&self, point: [f64; 3]) -> Option<DistanceSample> {
        let p = self.local(point);
        if p.iter().any(|x| !x.is_finite()) {
            return None;
        }
        let hit = nearest_triangle(p, &self.bvh);
        let vertices = *self.indices.get(hit.slot)?;
        let distance = if point_in_mesh_winding(p, &self.bvh) {
            -hit.distance
        } else {
            hit.distance
        };
        let gradient =
            (distance != 0.).then(|| [0, 1, 2].map(|k| (p[k] - hit.point[k]) / distance));
        Some(DistanceSample {
            distance,
            point: [0, 1, 2].map(|k| hit.point[k] + self.origin[k]),
            vertices,
            weights: hit.weights,
            gradient,
        })
    }
}

const LEAF_SIZE: usize = 4;

struct BvhNode {
    min: [f64; 3],
    max: [f64; 3],
    /// Child node indices for internal nodes.
    left: u32,
    right: u32,
    /// Triangle range for leaves; `count == 0` marks an internal node.
    start: u32,
    count: u32,
}

impl BvhNode {
    fn is_leaf(&self) -> bool {
        self.count > 0
    }
}

struct TriBvh {
    tris: Vec<Tri>,
    nodes: Vec<BvhNode>,
}

impl TriBvh {
    /// The permutation maps each BVH slot back to the input triangle.
    fn from_triangles(tris: &[Tri]) -> (Self, Vec<u32>) {
        let num_tris = tris.len();
        debug_assert!(num_tris > 0 && num_tris <= u32::MAX as usize);
        let mut order: Vec<u32> = (0..num_tris as u32).collect();
        let mut nodes = Vec::new();
        // Reserve slot 0 for the root so recursion can reference it by index.
        nodes.push(BvhNode {
            min: [0.0; 3],
            max: [0.0; 3],
            left: 0,
            right: 0,
            start: 0,
            count: 0,
        });
        build_node(tris, &mut order, 0, num_tris, &mut nodes, 0);

        // Reorder triangles so each leaf references a contiguous range.
        let sorted: Vec<Tri> = order.iter().map(|&i| tris[i as usize]).collect();
        (
            TriBvh {
                tris: sorted,
                nodes,
            },
            order,
        )
    }
}

/// Recursively build the node at `nodes[slot]` over `order[start..start+count]`.
fn build_node(
    tris: &[Tri],
    order: &mut [u32],
    start: usize,
    count: usize,
    nodes: &mut Vec<BvhNode>,
    slot: usize,
) {
    let mut min = [f64::INFINITY; 3];
    let mut max = [f64::NEG_INFINITY; 3];
    for &i in &order[start..start + count] {
        for p in &tris[i as usize] {
            for ax in 0..3 {
                min[ax] = min[ax].min(p[ax]);
                max[ax] = max[ax].max(p[ax]);
            }
        }
    }

    if count <= LEAF_SIZE {
        nodes[slot] = BvhNode {
            min,
            max,
            left: 0,
            right: 0,
            start: start as u32,
            count: count as u32,
        };
        return;
    }

    // Median split on the axis with the largest centroid spread.
    let centroid = |i: u32| -> [f64; 3] {
        let t = &tris[i as usize];
        [
            (t[0][0] + t[1][0] + t[2][0]) / 3.0,
            (t[0][1] + t[1][1] + t[2][1]) / 3.0,
            (t[0][2] + t[1][2] + t[2][2]) / 3.0,
        ]
    };
    let mut cmin = [f64::INFINITY; 3];
    let mut cmax = [f64::NEG_INFINITY; 3];
    for &i in &order[start..start + count] {
        let c = centroid(i);
        for ax in 0..3 {
            cmin[ax] = cmin[ax].min(c[ax]);
            cmax[ax] = cmax[ax].max(c[ax]);
        }
    }
    let mut axis = 0;
    let mut spread = cmax[0] - cmin[0];
    for ax in 1..3 {
        if cmax[ax] - cmin[ax] > spread {
            spread = cmax[ax] - cmin[ax];
            axis = ax;
        }
    }

    let mid = count / 2;
    order[start..start + count].select_nth_unstable_by(mid, |&i, &j| {
        centroid(i)[axis]
            .partial_cmp(&centroid(j)[axis])
            .unwrap_or(std::cmp::Ordering::Equal)
    });

    let left = nodes.len();
    nodes.push(BvhNode {
        min: [0.0; 3],
        max: [0.0; 3],
        left: 0,
        right: 0,
        start: 0,
        count: 0,
    });
    let right = nodes.len();
    nodes.push(BvhNode {
        min: [0.0; 3],
        max: [0.0; 3],
        left: 0,
        right: 0,
        start: 0,
        count: 0,
    });
    build_node(tris, order, start, mid, nodes, left);
    build_node(tris, order, start + mid, count - mid, nodes, right);

    nodes[slot] = BvhNode {
        min,
        max,
        left: left as u32,
        right: right as u32,
        start: 0,
        count: 0,
    };
}

/// Closest point on triangle `abc` to `p` (Ericson, Real-Time Collision
/// Detection 5.1.5) and its barycentric coordinates.
fn triangle_projection(p: [f64; 3], a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> ([f64; 3], [f64; 3]) {
    let ab = sub(b, a);
    let ac = sub(c, a);
    let ap = sub(p, a);
    let d1 = dot(ab, ap);
    let d2 = dot(ac, ap);
    if d1 <= 0.0 && d2 <= 0.0 {
        return (a, [1., 0., 0.]);
    }

    let bp = sub(p, b);
    let d3 = dot(ab, bp);
    let d4 = dot(ac, bp);
    if d3 >= 0.0 && d4 <= d3 {
        return (b, [0., 1., 0.]);
    }

    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        let v = d1 / (d1 - d3);
        return (add(a, scale(ab, v)), [1. - v, v, 0.]);
    }

    let cp = sub(p, c);
    let d5 = dot(ab, cp);
    let d6 = dot(ac, cp);
    if d6 >= 0.0 && d5 <= d6 {
        return (c, [0., 0., 1.]);
    }

    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        let w = d2 / (d2 - d6);
        return (add(a, scale(ac, w)), [1. - w, 0., w]);
    }

    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0 {
        let w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        return (add(b, scale(sub(c, b), w)), [0., 1. - w, w]);
    }

    let denom = 1.0 / (va + vb + vc);
    let v = vb * denom;
    let w = vc * denom;
    (add(add(a, scale(ab, v)), scale(ac, w)), [1. - v - w, v, w])
}

/// Fixed skew ray directions for parity voting — mutually spread and away
/// from the coordinate axes so tessellated geometry rarely aligns with more
/// than one of them.
const PARITY_DIRS: [[f64; 3]; 6] = [
    [
        0.485_071_250_072_666,
        0.727_606_875_108_999,
        0.485_071_250_072_665,
    ],
    [-0.573_29, 0.616_71, 0.539_53],
    [0.259_11, -0.836_43, 0.483_27],
    [0.627_81, 0.330_92, -0.704_49],
    [-0.446_02, -0.529_11, 0.721_84],
    [0.716_93, -0.485_22, -0.500_31],
];

/// Whether `p` is inside a closed mesh, by the number of times the mesh winds
/// around it. Rays that graze a triangle edge are ignored, and several must agree.
fn point_in_mesh_winding(p: [f64; 3], bvh: &TriBvh) -> bool {
    let mut inside_votes = 0usize;
    let mut outside_votes = 0usize;
    let mut grazing_fallback: Option<bool> = None;
    for dir in PARITY_DIRS {
        let (inside, suspect) = winding_ray(p, dir, bvh);
        if suspect {
            grazing_fallback.get_or_insert(inside);
            continue;
        }
        if inside {
            inside_votes += 1;
        } else {
            outside_votes += 1;
        }
        if inside_votes >= 2 {
            return true;
        }
        if outside_votes >= 2 {
            return false;
        }
    }
    match inside_votes.cmp(&outside_votes) {
        std::cmp::Ordering::Greater => true,
        std::cmp::Ordering::Less => false,
        std::cmp::Ordering::Equal => grazing_fallback.unwrap_or(false),
    }
}

/// One winding cast: `(nonzero_winding, saw_a_grazing_hit)`.
fn winding_ray(p: [f64; 3], dir: [f64; 3], bvh: &TriBvh) -> (bool, bool) {
    let mut winding = 0i32;
    let mut suspect = false;
    let mut stack = vec![0u32];
    while let Some(idx) = stack.pop() {
        let n = &bvh.nodes[idx as usize];
        if !ray_hits_aabb(p, dir, n.min, n.max) {
            continue;
        }
        if n.is_leaf() {
            for tri in &bvh.tris[n.start as usize..(n.start + n.count) as usize] {
                match ray_triangle_crossing(p, dir, tri) {
                    RayHit::Cross(det) => winding += if det > 0.0 { 1 } else { -1 },
                    RayHit::Graze => suspect = true,
                    RayHit::Miss => {}
                }
            }
        } else {
            stack.push(n.left);
            stack.push(n.right);
        }
    }
    (winding != 0, suspect)
}

enum RayHit {
    Miss,
    /// The Möller–Trumbore determinant, which is positive where the ray
    /// enters through the outward side and negative where it leaves.
    Cross(f64),
    Graze,
}

/// Möller–Trumbore with grazing detection: `Cross` only for hits decisively
/// interior to the triangle and ahead of the origin; anything within
/// `EDGE_EPS` (barycentric) of an edge or vertex — where adjacent triangles
/// can double-count or both miss — is `Graze`.
fn ray_triangle_crossing(orig: [f64; 3], dir: [f64; 3], tri: &Tri) -> RayHit {
    const EDGE_EPS: f64 = 1e-7;
    let e1 = sub(tri[1], tri[0]);
    let e2 = sub(tri[2], tri[0]);
    let h = cross(dir, e2);
    let det = dot(e1, h);
    if det.abs() < 1e-12 {
        // Parallel: a coplanar graze surfaces as edge hits on the neighbors.
        return RayHit::Miss;
    }
    let f = 1.0 / det;
    let s = sub(orig, tri[0]);
    let u = f * dot(s, h);
    if !(-EDGE_EPS..=1.0 + EDGE_EPS).contains(&u) {
        return RayHit::Miss;
    }
    let q = cross(s, e1);
    let v = f * dot(dir, q);
    if v < -EDGE_EPS || u + v > 1.0 + EDGE_EPS {
        return RayHit::Miss;
    }
    let t = f * dot(e2, q);
    if t <= 1e-9 {
        return RayHit::Miss;
    }
    if u < EDGE_EPS || v < EDGE_EPS || u + v > 1.0 - EDGE_EPS {
        return RayHit::Graze;
    }
    RayHit::Cross(det)
}

/// Slab test for a ray with `t ∈ (0, ∞)`.
fn ray_hits_aabb(orig: [f64; 3], dir: [f64; 3], min: [f64; 3], max: [f64; 3]) -> bool {
    let mut t_min = 0.0f64;
    let mut t_max = f64::INFINITY;
    for ax in 0..3 {
        if dir[ax].abs() < 1e-15 {
            if orig[ax] < min[ax] || orig[ax] > max[ax] {
                return false;
            }
            continue;
        }
        let inv = 1.0 / dir[ax];
        let (t0, t1) = ((min[ax] - orig[ax]) * inv, (max[ax] - orig[ax]) * inv);
        let (t0, t1) = if t0 <= t1 { (t0, t1) } else { (t1, t0) };
        t_min = t_min.max(t0);
        t_max = t_max.min(t1);
        if t_min > t_max {
            return false;
        }
    }
    true
}

struct Hit {
    distance: f64,
    point: [f64; 3],
    slot: usize,
    weights: [f64; 3],
}

fn nearest_triangle(p: [f64; 3], bvh: &TriBvh) -> Hit {
    let mut best_sq = f64::INFINITY;
    let mut best = Hit {
        distance: f64::INFINITY,
        point: [0.; 3],
        slot: usize::MAX,
        weights: [0.; 3],
    };
    fn recurse(p: [f64; 3], bvh: &TriBvh, idx: u32, best_sq: &mut f64, best: &mut Hit) {
        let n = &bvh.nodes[idx as usize];
        if point_aabb_dist_sq(p, n.min, n.max) >= *best_sq {
            return;
        }
        if n.is_leaf() {
            for slot in n.start as usize..(n.start + n.count) as usize {
                let tri = bvh.tris[slot];
                let (c, weights) = triangle_projection(p, tri[0], tri[1], tri[2]);
                let d2 = dist_sq(p, c);
                if d2 < *best_sq {
                    *best_sq = d2;
                    best.point = c;
                    best.slot = slot;
                    best.weights = weights;
                }
            }
        } else {
            let dl = point_aabb_dist_sq(
                p,
                bvh.nodes[n.left as usize].min,
                bvh.nodes[n.left as usize].max,
            );
            let dr = point_aabb_dist_sq(
                p,
                bvh.nodes[n.right as usize].min,
                bvh.nodes[n.right as usize].max,
            );
            if dl <= dr {
                recurse(p, bvh, n.left, best_sq, best);
                recurse(p, bvh, n.right, best_sq, best);
            } else {
                recurse(p, bvh, n.right, best_sq, best);
                recurse(p, bvh, n.left, best_sq, best);
            }
        }
    }
    recurse(p, bvh, 0, &mut best_sq, &mut best);
    best.distance = best_sq.sqrt();
    best
}

fn point_aabb_dist_sq(p: [f64; 3], min: [f64; 3], max: [f64; 3]) -> f64 {
    let mut d2 = 0.0;
    for ax in 0..3 {
        let gap = (min[ax] - p[ax]).max(p[ax] - max[ax]).max(0.0);
        d2 += gap * gap;
    }
    d2
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn add(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn scale(a: [f64; 3], s: f64) -> [f64; 3] {
    [a[0] * s, a[1] * s, a[2] * s]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn dist_sq(a: [f64; 3], b: [f64; 3]) -> f64 {
    let d = sub(a, b);
    dot(d, d)
}

#[cfg(test)]
mod tests {
    use super::*;

    const QUADS: [[u32; 4]; 6] = [
        [0, 2, 3, 1],
        [4, 5, 7, 6],
        [0, 1, 5, 4],
        [2, 6, 7, 3],
        [0, 4, 6, 2],
        [1, 3, 7, 5],
    ];

    /// A 4 by 5 by 6 box with a corner at `at`.
    fn cube(at: [f64; 3]) -> (Vec<[f64; 3]>, Vec<[u32; 3]>) {
        let corner = |i: usize| {
            let far = [4.0, 5.0, 6.0];
            std::array::from_fn(|k| at[k] + if i >> k & 1 == 1 { far[k] } else { 0.0 })
        };
        let halves = |[a, b, c, d]: [u32; 4]| [[a, b, c], [a, c, d]];
        let tris = QUADS.into_iter().flat_map(halves).collect();
        ((0..8).map(corner).collect(), tris)
    }

    #[test]
    fn distant_samples_keep_their_distance() {
        let (points, tris) = cube([1e9, -2e9, 3e9]);
        let q = MeshQuery::new(&points, &tris).unwrap();
        for delta in [-0.25, 0.25] {
            let hit = q
                .sample([1e9 + 4.0 + delta, -2e9 + 1.0, 3e9 + 2.0])
                .unwrap();
            assert!((hit.distance - delta).abs() < 1e-12);
            assert!((hit.gradient.unwrap()[0] - 1.0).abs() < 1e-12);
            assert!((hit.weights.iter().sum::<f64>() - 1.0).abs() < 1e-12);
        }
        let contact = q.sample([1e9, -2e9, 3e9]).unwrap();
        assert!(contact.distance == 0.0 && contact.gradient.is_none());
        assert!(q.sample([f64::NAN; 3]).is_none());
    }

    #[test]
    fn distance_rates_match_rebuilt_queries() {
        let (points, tris) = cube([0.0; 3]);
        for p in [
            [4.7, 1.2, 2.1],
            [3.8, 1.2, 2.1],
            [4.4, 5.3, 1.7],
            [4.4, 5.3, 6.1],
        ] {
            let distance = |points: &[[f64; 3]], p| {
                let q = MeshQuery::new(points, &tris).unwrap();
                q.sample(p).unwrap().distance
            };
            let hit = MeshQuery::new(&points, &tris).unwrap().sample(p).unwrap();
            let (g, h) = (hit.gradient.unwrap(), 1e-5);
            for k in 0..3 {
                let moved = |d: f64| {
                    let mut x = p;
                    x[k] += d;
                    distance(&points, x)
                };
                assert!(((moved(h) - moved(-h)) / (2.0 * h) - g[k]).abs() < 1e-8);
                for (v, w) in hit.vertices.iter().zip(hit.weights) {
                    let moved = |d: f64| {
                        let mut all = points.clone();
                        all[*v as usize][k] += d;
                        distance(&all, p)
                    };
                    assert!(((moved(h) - moved(-h)) / (2.0 * h) + w * g[k]).abs() < 1e-8);
                }
            }
        }
    }

    #[test]
    fn malformed_meshes_are_refused() {
        let (points, tris) = cube([0.0; 3]);
        for face in [[0, 1, 0], [0, u32::MAX, 2]] {
            let mut bad = tris.clone();
            bad.push(face);
            assert!(MeshQuery::new(&points, &bad).is_none());
        }
        let mut bad = points.clone();
        bad[0][2] = f64::INFINITY;
        assert!(MeshQuery::new(&bad, &tris).is_none());
        assert!(MeshQuery::new(&points, &[]).is_none());
    }
}
