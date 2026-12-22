//! Union, difference and intersection of solids whose surfaces cross cleanly.

use crate::curve::Curve;
use crate::error::{Error, Result};
use crate::intersect::{crossings, intersect, Bound, Hit};
use crate::primitive::CURVE_TOL;
use crate::solid::{Coedge, Edge, Face, Solid, Vertex};
use crate::surface::Surface;
use crate::vec3::{add, cross, dot, norm, solve3, P};
use std::collections::HashMap;
use std::rc::Rc;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Op {
    Union,
    Difference,
    Intersection,
}

impl Op {
    /// Whether the kept part of solid `i` lies inside the other solid.
    fn keeps_inside(self, i: usize) -> bool {
        match self {
            Op::Union => false,
            Op::Difference => i == 1,
            Op::Intersection => true,
        }
    }
    fn flips(self, i: usize) -> bool {
        self == Op::Difference && i == 1
    }
}

/// An edge of one operand crossing a face of the other.
struct Pierce {
    side: usize,
    edge: usize,
    face: usize,
    t: f64,
    vertex: usize,
}

/// Points closer than this to a boundary are not decided.
const NEAR: f64 = 1e-7;

pub fn boolean(a: &Solid, b: &Solid, op: Op) -> Result<Solid> {
    let size = a.bounds.union(&b.bounds).diagonal();
    let near = NEAR * size;
    let input = share_surfaces(a, b);
    let mut out = Solid {
        surfaces: input[0].surfaces.clone(),
        vertices: vec![],
        edges: vec![],
        faces: vec![],
        bounds: match op {
            Op::Union => a.bounds.union(&b.bounds),
            Op::Difference => a.bounds,
            Op::Intersection => a.bounds.overlap(&b.bounds, 0.0).unwrap_or(a.bounds),
        },
    };
    let pierces = pierce(&input, &mut out.vertices, size)?;

    // Coedges kept on each source face.
    let mut kept = [0, 1].map(|i| vec![Vec::<Coedge>::new(); input[i].faces.len()]);
    section(&input, op, &pierces, &mut out, &mut kept, size)?;
    for (i, kept) in kept.iter_mut().enumerate() {
        keep_edges(&input, i, op, &pierces, &mut out, kept, near)?;
    }
    out.clear_poles()?;
    for i in 0..2 {
        for (f, coedges) in input[i].faces.iter().zip(&kept[i]) {
            let sense = if op.flips(i) { -f.sense } else { f.sense };
            let s = &out.surfaces[f.surface].shape;
            let mut base = false;
            if s.v_range().1.is_some() {
                let p = s.point(0.0, s.v_range().0);
                base = input[i].face_contains(f, &p, near)?
                    && input[1 - i].contains(&p, near)? == op.keeps_inside(i);
            }
            let loops = link(&out, coedges)?;
            let whole = Face {
                surface: f.surface,
                sense,
                loops,
                base,
                bounds: f.bounds,
            };
            split_face(&mut out, whole)?;
        }
    }
    compact(&mut out);
    out.check()?;
    Ok(out)
}

/// Put both solids on one surface table.
fn share_surfaces(a: &Solid, b: &Solid) -> [Solid; 2] {
    let (mut a, mut b) = (a.clone(), b.clone());
    let n = a.surfaces.len();
    a.surfaces.append(&mut b.surfaces);
    b.surfaces = a.surfaces.clone();
    b.edges.iter_mut().for_each(|e| e.on = e.on.map(|s| s + n));
    b.vertices
        .iter_mut()
        .for_each(|v| v.on = v.on.map(|s| s + n));
    b.faces.iter_mut().for_each(|f| f.surface += n);
    [a, b]
}

/// Find every vertex the operation creates.
fn pierce(input: &[Solid; 2], vertices: &mut Vec<Vertex>, size: f64) -> Result<Vec<Pierce>> {
    let near = NEAR * size;
    let mut out = Vec::new();
    for side in 0..2 {
        let (this, other) = (&input[side], &input[1 - side]);
        for (edge, e) in this.edges.iter().enumerate() {
            let (c, sa, sb) = this.bound(e);
            let path = Bound {
                curve: &c,
                a: sa,
                b: sb,
            };
            for (face, f) in other.faces.iter().enumerate() {
                let s = &other.surfaces[f.surface].shape;
                let range = clear_start(&path, e, s, near)?;
                for hit in crossings(&path, range, s, &f.bounds, size)? {
                    let Hit { t, at, clean } = hit;
                    if !other.face_contains(f, &at.p, near)? {
                        continue;
                    }
                    if !clean {
                        return Err(Error::Touching {
                            what: "an edge grazes a face",
                            at: at.p,
                        });
                    }
                    let on = [e.on[0], e.on[1], f.surface];
                    let p = meet(on.map(|i| &this.surfaces[i].shape), at.p)?;
                    let t = if e.ends.is_none() {
                        t.rem_euclid(c.length())
                    } else {
                        t
                    };
                    out.push(Pierce {
                        side,
                        edge,
                        face,
                        t,
                        vertex: vertices.len(),
                    });
                    vertices.push(Vertex { p, on });
                }
            }
        }
    }
    Ok(out)
}

/// A closed edge may start anywhere, so start it away from the surface.
fn clear_start(path: &Bound, e: &Edge, s: &Surface, near: f64) -> Result<(f64, f64)> {
    let len = path.curve.length();
    if e.ends.is_none() {
        for k in [0.0, 0.137, 0.291, 0.618] {
            let p = path.curve.eval(path.a, path.b, k * len)?.p;
            if s.project(&p).distance.abs() > near {
                return Ok((k * len, (k + 1.0) * len));
            }
        }
    }
    Ok(e.range)
}

/// Polish the common point of three surfaces.
fn meet(s: [&Surface; 3], mut x: P) -> Result<P> {
    for _ in 0..6 {
        let q = s.map(|s| s.project(&x));
        let rows = [q[0].normal, q[1].normal, q[2].normal];
        let step = solve3(&rows, q.map(|q| -q.distance)).ok_or(Error::Tangent { at: x })?;
        x = add(&x, &step);
        if norm(&step) < 1e-15 * (1.0 + norm(&x)) {
            break;
        }
    }
    Ok(x)
}

/// Stretches of a curve between marked parameters.
fn stretches(curve: &Curve, range: (f64, f64), mut marks: Vec<(f64, usize)>) -> Vec<Stretch> {
    marks.sort_by(|a, b| a.0.total_cmp(&b.0));
    if marks.is_empty() {
        return vec![Stretch {
            range,
            ends: [None; 2],
        }];
    }
    let mut out: Vec<Stretch> = marks
        .windows(2)
        .map(|w| Stretch {
            range: (w[0].0, w[1].0),
            ends: [Some(w[0].1), Some(w[1].1)],
        })
        .collect();
    let (first, last) = (marks[0], marks[marks.len() - 1]);
    if curve.closed {
        let range = (last.0, first.0 + curve.length());
        out.push(Stretch {
            range,
            ends: [Some(last.1), Some(first.1)],
        });
    } else {
        out.push(Stretch {
            range: (range.0, first.0),
            ends: [None, Some(first.1)],
        });
        out.push(Stretch {
            range: (last.0, range.1),
            ends: [Some(last.1), None],
        });
    }
    out
}

struct Stretch {
    range: (f64, f64),
    ends: [Option<usize>; 2],
}

/// Ask a yes/no question at a few places along a stretch until one is clear.
fn along_stretch(range: (f64, f64), mut ask: impl FnMut(f64) -> Result<bool>) -> Result<bool> {
    let mut last = Err(Error::Inconsistent("nothing to classify"));
    for k in [0.5, 0.37, 0.71, 0.13] {
        last = ask(range.0 + k * (range.1 - range.0));
        if !matches!(last, Err(Error::Touching { .. })) {
            break;
        }
    }
    last
}

/// Add the new edges where faces of the two solids meet.
fn section(
    input: &[Solid; 2],
    op: Op,
    pierces: &[Pierce],
    out: &mut Solid,
    kept: &mut [Vec<Vec<Coedge>>; 2],
    size: f64,
) -> Result<()> {
    let near = NEAR * size;
    let has =
        |s: &Solid, f: usize, e: usize| s.faces[f].loops.iter().flatten().any(|c| c.edge == e);
    for (i, fa) in input[0].faces.iter().enumerate() {
        for (j, fb) in input[1].faces.iter().enumerate() {
            let Some(room) = fa.bounds.overlap(&fb.bounds, 1e-3 * size) else {
                continue;
            };
            let sa = &out.surfaces[fa.surface].shape;
            let sb = &out.surfaces[fb.surface].shape;
            let curves = intersect(sa, sb, &room, size, CURVE_TOL * size)?;
            let mut marks = vec![Vec::new(); curves.len()];
            for p in pierces {
                let (mine, theirs) = if p.side == 0 { (i, j) } else { (j, i) };
                if p.face != theirs || !has(&input[p.side], mine, p.edge) {
                    continue;
                }
                let at = out.vertices[p.vertex].p;
                let mut placed = false;
                for (c, m) in curves.iter().zip(&mut marks) {
                    if let Some(t) = c.locate(sa, sb, &at, 1e-8 * size)? {
                        m.push((t, p.vertex));
                        placed = true;
                        break;
                    }
                }
                if !placed {
                    return Err(Error::Inconsistent("vertex is on no traced curve"));
                }
            }
            for (curve, m) in curves.into_iter().zip(marks) {
                let curve = Rc::new(curve);
                for s in stretches(&curve, (0.0, curve.length()), m) {
                    let real = along_stretch(s.range, |t| {
                        let p = curve.eval(sa, sb, t)?.p;
                        // An uncut open branch may lie beyond one face only.
                        Ok(input[0].face_contains(fa, &p, near)?
                            && input[1].face_contains(fb, &p, near)?)
                    })?;
                    if !real {
                        continue;
                    }
                    let ends = match s.ends {
                        [Some(a), Some(b)] => Some([a, b]),
                        [None, None] if curve.closed => None,
                        _ => return Err(Error::Inconsistent("section leaves a face uncut")),
                    };
                    let x = curve.eval(sa, sb, s.range.0)?;
                    let n = [input[0].outward(fa, &x.p), input[1].outward(fb, &x.p)];
                    let edge = out.edges.len();
                    for (side, face) in [(0, i), (1, j)] {
                        // The kept part lies on one side of the other face.
                        let left = dot(&cross(&n[side], &x.tangent), &n[1 - side]) > 0.0;
                        let forward = left ^ op.keeps_inside(side) ^ op.flips(side);
                        kept[side][face].push(Coedge { edge, forward });
                    }
                    let on = [fa.surface, fb.surface];
                    out.edges.push(Edge {
                        on,
                        curve: curve.clone(),
                        range: s.range,
                        ends,
                    });
                }
            }
        }
    }
    Ok(())
}

/// Cut the edges of one operand and keep the pieces that survive.
fn keep_edges(
    input: &[Solid; 2],
    side: usize,
    op: Op,
    pierces: &[Pierce],
    out: &mut Solid,
    kept: &mut [Vec<Coedge>],
    near: f64,
) -> Result<()> {
    let (this, other) = (&input[side], &input[1 - side]);
    let mut old: HashMap<usize, usize> = HashMap::new();
    for (i, e) in this.edges.iter().enumerate() {
        let marks: Vec<_> = pierces
            .iter()
            .filter(|p| p.side == side && p.edge == i)
            .map(|p| (p.t, p.vertex))
            .collect();
        for s in stretches(&e.curve, e.range, marks) {
            let inside = along_stretch(s.range, |t| other.contains(&this.sample(e, t)?.p, near))?;
            if inside != op.keeps_inside(side) {
                continue;
            }
            let ends = e
                .ends
                .or(s.ends[0].zip(s.ends[1]).map(|_| [0, 0]))
                .map(|own| {
                    std::array::from_fn(|k| {
                        s.ends[k].unwrap_or_else(|| {
                            *old.entry(own[k]).or_insert_with(|| {
                                out.vertices.push(this.vertices[own[k]].clone());
                                out.vertices.len() - 1
                            })
                        })
                    })
                });
            let edge = out.edges.len();
            out.edges.push(Edge {
                on: e.on,
                curve: e.curve.clone(),
                range: s.range,
                ends,
            });
            for (f, list) in this.faces.iter().zip(kept.iter_mut()) {
                for c in f.loops.iter().flatten().filter(|c| c.edge == i) {
                    list.push(Coedge {
                        edge,
                        forward: c.forward ^ op.flips(side),
                    });
                }
            }
        }
    }
    Ok(())
}

/// Join coedges end to start into closed loops.
fn link(out: &Solid, coedges: &[Coedge]) -> Result<Vec<Vec<Coedge>>> {
    let end = |c: &Coedge, last: bool| {
        out.edges[c.edge]
            .ends
            .map(|e| e[(c.forward == last) as usize])
    };
    let mut loops = Vec::new();
    let mut leaving: HashMap<usize, Coedge> = HashMap::new();
    for c in coedges {
        match end(c, false) {
            None => loops.push(vec![*c]),
            Some(v) => {
                if leaving.insert(v, *c).is_some() {
                    let at = out.vertices[v].p;
                    return Err(Error::Touching {
                        what: "a face pinches to a point",
                        at,
                    });
                }
            }
        }
    }
    // Follow input order so that results do not depend on hashing.
    for c in coedges {
        let Some(first) = end(c, false).filter(|v| leaving.contains_key(v)) else {
            continue;
        };
        let mut ring = Vec::new();
        let mut at = first;
        loop {
            let c = leaving
                .remove(&at)
                .ok_or(Error::Inconsistent("open face boundary"))?;
            at = end(&c, true).unwrap();
            ring.push(c);
            if at == first {
                break;
            }
        }
        loops.push(ring);
    }
    Ok(loops)
}

/// Divide a set of loops on one surface into connected faces.
fn split_face(out: &mut Solid, whole: Face) -> Result<()> {
    if whole.loops.is_empty() {
        if whole.base {
            out.faces.push(whole);
        }
        return Ok(());
    }
    let s = out.surfaces[whole.surface].shape.clone();
    let coedges: Vec<Coedge> = whole.loops.iter().flatten().copied().collect();
    let owner: Vec<usize> = whole
        .loops
        .iter()
        .enumerate()
        .flat_map(|(i, l)| l.iter().map(move |_| i))
        .collect();
    let n = whole.loops.len();
    // Group `n` is the part that contains the base of the surface.
    let mut group: Vec<usize> = (0..=n).collect();
    let mut opens_up = vec![false; n];
    for (i, l) in whole.loops.iter().enumerate() {
        let (winding, area, us) = sweep(out, &s, l)?;
        let wraps = s.period().is_some_and(|p| winding.abs() > 0.5 * p);
        opens_up[i] = whole.sense * if wraps { winding } else { area } > 0.0;
        if opens_up[i] {
            continue;
        }
        // The face lies below this loop. Whatever is met first going down
        // bounds the same piece.
        for u in us {
            let rungs = out.rungs(&s, whole.sense, &coedges, u)?;
            let Some(k) = rungs.iter().position(|r| owner[r.coedge] == i) else {
                continue;
            };
            if rungs[k].up > 0.0 {
                return Err(Error::Inconsistent("loop faces the wrong way"));
            }
            let next = if k > 0 { owner[rungs[k - 1].coedge] } else { n };
            let (from, to) = (group[i], group[next]);
            group
                .iter_mut()
                .filter(|g| **g == from)
                .for_each(|g| *g = to);
        }
    }
    let mut ids = group.clone();
    ids.sort();
    ids.dedup();
    for id in ids {
        let base = id == group[n];
        if base && !whole.base {
            if (0..n).any(|i| group[i] == id) {
                return Err(Error::Inconsistent("face has no outer boundary"));
            }
            continue;
        }
        let members: Vec<usize> = (0..n).filter(|&i| group[i] == id).collect();
        let outer = members.iter().filter(|&&i| opens_up[i]).count();
        if outer != !base as usize {
            return Err(Error::Inconsistent("face boundary does not nest"));
        }
        let loops: Vec<_> = members.iter().map(|&i| whole.loops[i].clone()).collect();
        // A flat face lies within its edges. A curved one can bulge past them.
        let bounds = if s.period().is_none() {
            out.edge_bounds(&loops)
        } else {
            whole.bounds
        };
        out.faces.push(Face {
            loops,
            base,
            bounds,
            ..whole
        });
    }
    Ok(())
}

/// Net turn in `u`, signed area in `(u, v)`, and probe lines near the lowest
/// point first, then elsewhere along the loop.
fn sweep(out: &Solid, s: &Surface, l: &[Coedge]) -> Result<(f64, f64, Vec<f64>)> {
    let mut uv: Vec<[f64; 2]> = Vec::new();
    for c in l {
        let e = &out.edges[c.edge];
        let mut ts = out.spans_on(e, s)?;
        let mids: Vec<f64> = ts.windows(2).map(|w| 0.5 * (w[0] + w[1])).collect();
        ts.extend(mids);
        ts.sort_by(f64::total_cmp);
        if !c.forward {
            ts.reverse();
        }
        for t in ts {
            let q = s.project(&out.sample(e, t)?.p);
            let u = uv
                .last()
                .map_or(q.u, |last| last[0] + s.u_delta(q.u, last[0]));
            uv.push([u, q.v]);
        }
    }
    let winding = uv[uv.len() - 1][0] - uv[0][0];
    let area = uv
        .windows(2)
        .map(|w| 0.5 * (w[0][0] * w[1][1] - w[1][0] * w[0][1]))
        .sum();
    let low = (0..uv.len())
        .min_by(|&a, &b| uv[a][1].total_cmp(&uv[b][1]))
        .unwrap();
    // Skip steps that barely move in `u`: a line there would run along an edge.
    let lo = uv.iter().map(|p| p[0]).fold(f64::INFINITY, f64::min);
    let hi = uv.iter().map(|p| p[0]).fold(f64::NEG_INFINITY, f64::max);
    let mut us = Vec::new();
    for k in [0, uv.len() / 3, uv.len() / 2, 2 * uv.len() / 3] {
        for back in [false, true] {
            let step = |i: usize| {
                let w = if back {
                    low + k + uv.len() - 1 - i
                } else {
                    low + k + i
                };
                let (a, b) = (uv[w % uv.len()][0], uv[(w + 1) % uv.len()][0]);
                ((b - a).abs() > 1e-3 * (hi - lo)).then_some(a + 0.483 * (b - a))
            };
            us.extend((0..uv.len()).find_map(step));
        }
    }
    Ok((winding, area, us))
}

/// Drop surfaces that no face, edge or vertex uses.
fn compact(s: &mut Solid) {
    let mut used = vec![false; s.surfaces.len()];
    s.faces.iter().for_each(|f| used[f.surface] = true);
    s.edges
        .iter()
        .for_each(|e| e.on.iter().for_each(|&i| used[i] = true));
    s.vertices
        .iter()
        .for_each(|v| v.on.iter().for_each(|&i| used[i] = true));
    let mut next = 0;
    let to: Vec<usize> = used
        .iter()
        .map(|&u| {
            next += u as usize;
            next.wrapping_sub(1)
        })
        .collect();
    let mut keep = used.iter();
    s.surfaces.retain(|_| *keep.next().unwrap());
    s.faces.iter_mut().for_each(|f| f.surface = to[f.surface]);
    s.edges.iter_mut().for_each(|e| e.on = e.on.map(|i| to[i]));
    s.vertices
        .iter_mut()
        .for_each(|v| v.on = v.on.map(|i| to[i]));
}
