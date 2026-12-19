//! Intersection of a straight circular through-bore with a polynomial
//! height patch. Compose the tensor product with rational quarter arcs
//! in Bernstein form, retaining exact trims independently of sampling.
use super::{pair, Block, Frame, CLEAR, EPS};
use vcad_kernel_geom::{CylinderSurface, Plane};
use vcad_kernel_math::Point3;
use vcad_kernel_nurbs::{BSplineSurface, NurbsCurve, SplineTrace, WeightedPoint};
use vcad_kernel_primitives::BRepSolid;
use vcad_kernel_topo::{FaceId, HalfEdgeId, LoopId, Orientation};

const N: usize = 96;
pub(super) const RIM: usize = 4 * N;

/// Certify the complete support of the old bore, independently of
/// chord spacing. Both trims must still border that same periodic wall.
pub(super) fn separated(
    frame: &Frame,
    stock: &BRepSolid,
    host: &Block,
    [base, rim]: [LoopId; 2],
    low: [f64; 3],
    high: [f64; 3],
    cylinder: Option<&Bore>,
) -> Option<FaceId> {
    let t = &stock.topology;
    // Resolve the owning wall from this rim, even with several cylinders.
    let edge = t.loop_half_edges(rim).next()?;
    let id = t.loops[t.half_edges[t.half_edges[edge].twin?].loop_id?].face?;
    let wall = &t.faces[id];
    if t.loop_len(wall.outer_loop) != 2 * RIM + 2 {
        return None;
    }
    let c = stock.geometry.surfaces[wall.surface_index]
        .as_any()
        .downcast_ref::<CylinderSurface>()?;
    if wall.orientation != Orientation::Reversed
        || c.axis.as_ref().cross(frame.axes[2]).norm() > 1e-12
        || !c.radius.is_finite()
        || c.radius <= CLEAR
    {
        return None;
    }
    let center = frame.local(c.center);
    for id in [base, rim] {
        if t.loop_len(id) != RIM {
            return None;
        }
        for edge in t.loop_half_edges(id) {
            let he = &t.half_edges[edge];
            let [x, y, z] = frame.local(t.vertices[he.origin].point);
            let r = (x - center[0]).hypot(y - center[1]);
            if t.half_edges[he.twin?].loop_id != Some(wall.outer_loop)
                || !r.is_finite()
                || (r - c.radius).abs() > EPS
                || !z.is_finite()
                || (id == base && (z - host.low[2]).abs() > EPS)
            {
                return None;
            }
        }
    }
    if let Some(tool) = cylinder {
        let distance = (tool.center[0] - center[0]).hypot(tool.center[1] - center[1]);
        return (distance > c.radius + tool.surface.radius + CLEAR).then_some(id);
    }
    (0..2)
        .any(|i| low[i] > center[i] + c.radius + CLEAR || high[i] < center[i] - c.radius - CLEAR)
        .then_some(id)
}

pub(super) struct Bore {
    pub(super) surface: CylinderSurface,
    center: [f64; 2],
    pub(super) low: [f64; 3],
    pub(super) high: [f64; 3],
}

pub(super) fn recognize(frame: &Frame, tool: &BRepSolid) -> Option<Bore> {
    let (surface, v0, v1, lateral) = crate::cyl_cyl::detect_simple_cylinder(tool)?;
    let t = &tool.topology;
    let z = frame.axes[2];
    let axis = *surface.axis.as_ref();
    let radius = surface.radius;
    if !radius.is_finite()
        || radius <= CLEAR
        || axis.cross(z).norm() > 1e-12
        || t.solids.len() != 1
        || t.shells.len() != 1
        || t.vertices.len() != 2
        || t.edges.len() != 3
        || t.loop_len(t.faces[lateral].outer_loop) != 4
        || t.faces[lateral].orientation != Orientation::Forward
    {
        return None;
    }
    let mut ends = [false; 2];
    for (id, f) in &t.faces {
        if !f.inner_loops.is_empty() {
            return None;
        }
        if id == lateral {
            continue;
        }
        let he = t.loop_half_edges(f.outer_loop).next()?;
        if t.loop_len(f.outer_loop) != 1
            || t.half_edges[t.half_edges[he].twin?].loop_id? != t.faces[lateral].outer_loop
        {
            return None;
        }
        let p = t.vertices[t.half_edges[he].origin].point;
        let cap = tool.geometry.surfaces[f.surface_index]
            .as_any()
            .downcast_ref::<Plane>()?;
        let n = *cap.normal_dir.as_ref()
            * if f.orientation == Orientation::Forward {
                1.
            } else {
                -1.
            };
        let i = usize::from(n.dot(axis) > 0.);
        let center = surface.center + axis * [v0, v1][i];
        if (n - axis * (2. * i as f64 - 1.)).norm() > EPS
            || cap.signed_distance(&center).abs() > EPS
            || cap.signed_distance(&p).abs() > EPS
            || ((p - center).norm() - radius).abs() > EPS
        {
            return None;
        }
        ends[i] = true;
    }
    if !ends.iter().all(|&v| v) {
        return None;
    }
    let [x, y, h] = frame.local(surface.center);
    let (a, b) = (h + v0 * axis.dot(z), h + v1 * axis.dot(z));
    if ![x, y, a, b].iter().all(|v| v.is_finite()) {
        return None;
    }
    Some(Bore {
        surface,
        center: [x, y],
        low: [x - radius, y - radius, a.min(b)],
        high: [x + radius, y + radius, a.max(b)],
    })
}

fn choose(n: usize, k: usize) -> f64 {
    (1..=k).fold(1., |v, i| v * (n + 1 - i) as f64 / i as f64)
}

fn product(a: &[f64], b: &[f64]) -> Vec<f64> {
    let (p, q) = (a.len() - 1, b.len() - 1);
    let mut out = vec![0.; p + q + 1];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            out[i + j] += x * y * choose(p, i) * choose(q, j) / choose(p + q, i + j);
        }
    }
    out
}

const DEN: [f64; 3] = [1., std::f64::consts::FRAC_1_SQRT_2, 1.];

// Homogeneous Bernstein polynomials D^p B_i^p(X / D).
fn basis(p: usize, values: [f64; 3]) -> Vec<Vec<f64>> {
    let x = std::array::from_fn::<_, 3, _>(|i| DEN[i] * values[i]);
    let other = std::array::from_fn::<_, 3, _>(|i| DEN[i] - x[i]);
    (0..=p)
        .map(|i| {
            (0..p).fold(vec![choose(p, i)], |a, k| {
                product(&a, if k < i { &x } else { &other })
            })
        })
        .collect()
}

fn section(b: &BSplineSurface, arc: [[f64; 2]; 3]) -> SplineTrace<HalfEdgeId> {
    let u = basis(b.degree_u, arc.map(|q| q[0]));
    let v = basis(b.degree_v, arc.map(|q| q[1]));
    let degree = 2 * (b.degree_u + b.degree_v);
    let mut net = vec![[0.; 4]; degree + 1];
    for (j, y) in v.iter().enumerate() {
        for (i, x) in u.iter().enumerate() {
            let p = b.control_points[j * b.n_u + i];
            for (q, w) in net.iter_mut().zip(product(x, y)) {
                for (r, c) in q.iter_mut().zip([p.x, p.y, p.z, 1.]) {
                    *r += c * w;
                }
            }
        }
    }
    let poles = net
        .into_iter()
        .map(|[x, y, z, w]| WeightedPoint::new(Point3::new(x / w, y / w, z / w), w))
        .collect();
    let knots = [vec![0.; degree + 1], vec![1.; degree + 1]].concat();
    SplineTrace {
        curve: NurbsCurve::new(poles, knots, degree),
        range: (0., 1.),
        chain: vec![],
    }
}

pub(super) fn cut(
    stock: &BRepSolid,
    roof: FaceId,
    frame: &Frame,
    host: &Block,
    b: &BSplineSurface,
    bore: Bore,
) -> Option<BRepSolid> {
    // STEP readers support bounded degrees. Keep the product and
    // coefficient magnitudes modest even on higher-order inputs.
    if b.degree_u + b.degree_v > 10 {
        return None;
    }
    let mut result = stock.clone();
    let t = &mut result.topology;
    // As in the rectangular branch, only append after proving
    // separation. Topology edits clear the previous station table.
    let previous = std::mem::take(&mut t.trim_stations);
    let shell = t.solids[result.solid_id].outer_shell;
    let z = frame.axes[2];
    let sense = frame.axes[0].cross(frame.axes[1]).dot(z).signum();
    let offsets = [[1., 0.], [0., -sense], [-1., 0.], [0., sense]];
    let uv = |q: [f64; 2]| {
        std::array::from_fn(|i| (bore.center[i] + bore.surface.radius * q[i]) / host.high[i])
    };
    // Walk clockwise around the roof opening. Reverse the lower loop
    // for the bottom face. One generator closes the periodic wall.
    let mut top = Vec::new();
    let mut low = Vec::new();
    let mut traces = Vec::new();
    for i in 0..4 {
        let (a, c) = (offsets[i], offsets[(i + 1) % 4]);
        let tangent = [a[0] + c[0], a[1] + c[1]];
        let trace = section(b, [uv(a), uv(tangent), uv(c)]);
        for j in 0..N {
            let p = trace.sample(j, N);
            top.push(t.add_vertex(p));
            low.push(t.add_vertex(p + z * (host.low[2] - frame.local(p)[2])));
        }
        traces.push(trace);
    }
    let mut upper = Vec::new();
    let mut lower = Vec::new();
    let mut up = Vec::new();
    let mut down = Vec::new();
    for i in 0..top.len() {
        let j = (i + 1) % top.len();
        let (a, x) = pair(t, top[i], top[j]);
        let (y, c) = pair(t, low[i], low[j]);
        traces[i / N].chain.push(a);
        upper.push(a);
        lower.push(c);
        up.push(x);
        down.push(y);
    }
    for trace in traces {
        result.geometry.add_curve_3d(Box::new(trace));
    }
    lower.reverse();
    for (id, edges) in [(roof, upper), (host.bottom, lower)] {
        let hole = t.add_loop(&edges);
        t.add_inner_loop(id, hole);
    }
    let (rise, fall) = pair(t, low[0], top[0]);
    up.reverse();
    down.push(rise);
    down.extend(up);
    down.push(fall);
    let outer = t.add_loop(&down);
    let side = result.geometry.add_surface(Box::new(bore.surface));
    let wall = t.add_face(outer, side, Orientation::Reversed);
    t.faces[wall].shell = Some(shell);
    t.shells[shell].faces.push(wall);
    t.trim_stations = previous;
    Some(result)
}
