//! Measure the production exact cut and, when enabled, the staged boundary builder.
use serde::Deserialize;
use serde_json::{json, Value};
use std::{
    io::{self, BufRead},
    time::Instant,
};
use vcad_kernel::{BooleanOp, Solid};
use vcad_kernel_fillet::{BlendKey, BlendSection, EdgeQuery};
use vcad_kernel_math::{Point3, Vec3};

#[cfg(feature = "joined-bore-study")]
#[path = "joined_bores/fresh.rs"]
mod fresh;

#[cfg(feature = "joined-bore-study")]
#[path = "joined_bores/replay.rs"]
mod replay;

#[cfg(feature = "joined-bore-study")]
#[path = "joined_bores/gradients.rs"]
mod gradients;
#[cfg(feature = "joined-bore-study")]
#[path = "joined_bores/owned.rs"]
mod owned;
#[cfg(feature = "joined-bore-study")]
#[path = "joined_bores/placement.rs"]
mod placement;
#[cfg(feature = "joined-bore-study")]
#[path = "joined_bores/stock.rs"]
mod stock;

#[derive(Clone, Deserialize)]
struct Case {
    scope: String,
    x: [f64; 12],
    shift: [f64; 3],
    path: String,
    #[cfg(feature = "joined-bore-study")]
    #[serde(default)]
    read_back: bool,
    #[cfg(feature = "joined-bore-study")]
    #[serde(default)]
    check_mesh: bool,
    #[cfg(feature = "joined-bore-study")]
    #[serde(default)]
    trials: Option<Vec<vcad_kernel::joined_replay::Tools>>,
    #[cfg(feature = "joined-bore-study")]
    #[serde(default)]
    gradient: Option<vcad_kernel::joined_replay::Tools>,
    #[cfg(feature = "joined-bore-study")]
    #[serde(default)]
    timing: bool,
    #[cfg(feature = "joined-bore-study")]
    #[serde(default)]
    placement: Option<[f64; 5]>,
    #[cfg(feature = "joined-bore-study")]
    #[serde(default)]
    dimensions: Option<[f64; 4]>,
    #[cfg(feature = "joined-bore-study")]
    #[serde(default)]
    owned: bool,
}

impl Case {
    fn stock(&self) -> Solid {
        let x = self.x;
        let cube = Solid::cube(x[0], x[1], x[2]);
        let query = match self.scope.as_str() {
            "plain" => return cube,
            "all" => return cube.fillet(x[3]).unwrap(),
            // Use the same vertical segment selected by dcad's midpoint query.
            "one" => EdgeQuery::Endpoints {
                a: Point3::origin(),
                b: Point3::new(0., 0., x[2]),
            },
            "vertical" => EdgeQuery::Direction {
                axis: Vec3::new(0., 0., 1.),
                tol_deg: 0.01,
            },
            _ => panic!("unknown stock"),
        };
        cube.edge_blend(
            &query,
            &[BlendKey {
                t: 0.,
                section: BlendSection {
                    size: x[3],
                    shape: 1.,
                },
            }],
        )
        .unwrap()
    }

    fn measure(&self) -> Value {
        #[cfg(feature = "joined-bore-study")]
        if let Some(edited) = self.dimensions {
            if self.owned {
                return owned::measure(self, edited);
            }
            return stock::measure(self, edited);
        }
        #[cfg(feature = "joined-bore-study")]
        if let Some(edited) = self.gradient {
            if let Some(pose) = self.placement {
                return placement::measure(self, edited, pose);
            }
            return gradients::measure(self, edited, self.timing);
        }
        #[cfg(feature = "joined-bore-study")]
        if let Some(trials) = &self.trials {
            return replay::measure(self, trials);
        }
        let x = self.x;
        let tool =
            |i: usize| Solid::cylinder(x[i], x[2] + 2., 48).translate(x[i + 1], x[i + 2], -1.);
        let (a, event) = self
            .stock()
            .try_boolean_reported_exact(&tool(4), BooleanOp::Difference)
            .unwrap();
        assert!(event.is_none());
        let b = tool(9);
        let t = Instant::now();
        let result = a.try_boolean_reported_exact(&b, BooleanOp::Difference);
        let us = t.elapsed().as_secs_f64() * 1e6;
        let mut row = json!({"us":us,"refusal":result.err().map(|e|e.to_string())});
        #[cfg(feature = "joined-bore-study")]
        {
            let t = Instant::now();
            let body = vcad_kernel_booleans::joined_bore::construct(
                a.as_brep().unwrap(),
                b.as_brep().unwrap(),
            );
            row["study_us"] = json!(t.elapsed().as_secs_f64() * 1e6);
            row["built"] = json!(body.is_some());
            if let Some(join) = body {
                if self.path.is_empty() && !self.read_back {
                    return motion(&join);
                }
                let body = join.body;
                let topo = &body.topology;
                let paired = topo.half_edges.iter().all(|(id, h)| {
                    h.twin.is_some_and(|other| {
                        let twin = &topo.half_edges[other];
                        twin.twin == Some(id)
                            && h.edge.is_some()
                            && h.edge == twin.edge
                            && twin.origin == topo.half_edge_dest(id)
                    })
                });
                let loops: Vec<_> = topo
                    .faces
                    .values()
                    .filter(|f| !f.inner_loops.is_empty())
                    .map(|f| f.inner_loops.len())
                    .collect();
                let reversed = topo
                    .faces
                    .values()
                    .filter(|f| {
                        f.orientation == vcad_kernel_topo::Orientation::Reversed
                            && body.geometry.surfaces[f.surface_index]
                                .as_any()
                                .is::<vcad_kernel_geom::CylinderSurface>()
                    })
                    .count();
                row["shell"] = json!({"paired":paired,"reversed":reversed,"independent": topo.rounded_bore.is_some() || !topo.additional_rounded_bores.is_empty(),"inner":loops,"shells":topo.shells.len(),"faces":topo.faces.len(),"vertices":topo.vertices.len(),"edges":topo.edges.len(),"half_edges":topo.half_edges.len()});
                let [u, v, w] = self.shift;
                let part = Solid::from_brep(body)
                    .rotate(x[7], 0., 0.)
                    .rotate(0., 0., x[8])
                    .translate(u, v, w);
                if self.read_back {
                    return fresh::sample(&part, self.check_mesh);
                }
                let t = Instant::now();
                row["step_error"] = json!(part.to_step(&self.path).err().map(|e| e.to_string()));
                row["step_us"] = json!(t.elapsed().as_secs_f64() * 1e6);
                for n in [24, 48] {
                    let m = part.to_mesh(n);
                    let mut info = display(&m);
                    use vcad_kernel_tessellate::{tessellate_brep_by_face, TessellationParams};
                    let faces = tessellate_brep_by_face(
                        part.as_brep().unwrap(),
                        &TessellationParams::from_segments(n),
                    );
                    info["by_face_cos"] = json!(faces
                        .iter()
                        .map(|(_, _, m)| display(m)["min_cos"].as_f64().unwrap())
                        .fold(1_f64, f64::min));
                    row[n.to_string()] = info;
                }
            }
        }
        #[cfg(not(feature = "joined-bore-study"))]
        {
            let _ = (&self.path, &self.shift);
            row["built"] = json!(false);
        }
        row
    }
}
fn main() {
    for line in io::stdin().lock().lines() {
        let case: Case = serde_json::from_str(&line.unwrap()).unwrap();
        println!("{}", case.measure());
    }
}

#[cfg(feature = "joined-bore-study")]
fn display(m: &vcad_kernel_tessellate::TriangleMesh) -> Value {
    use std::collections::{BTreeMap, BTreeSet};
    let q = vcad_kernel_booleans::mesh_report(m);
    let mut vs = BTreeSet::new();
    let mut directed = BTreeMap::new();
    let mut lowest = 1.0_f64;
    let get = |v: &[f32], i: u32| {
        let i = 3 * i as usize;
        Vec3::new(v[i] as f64, v[i + 1] as f64, v[i + 2] as f64)
    };
    let key = |i: u32| {
        let p = get(&m.vertices, i);
        [p.x, p.y, p.z].map(|v| if v == 0. { 0 } else { v.to_bits() })
    };
    for tri in m.indices.as_chunks::<3>().0 {
        let [p, r, s] = tri.map(|i| get(&m.vertices, i));
        let cross = (r - p).cross(s - p);
        for k in 0..3 {
            let i = tri[k];
            let a = key(i);
            let b = key(tri[(k + 1) % 3]);
            vs.insert(a);
            *directed.entry((a, b)).or_insert(0) += 1;
            if m.normals.len() != m.vertices.len() || cross.norm() == 0. {
                lowest = -1.;
            } else {
                let n = get(&m.normals, i);
                lowest = lowest.min(if n.norm() > 0. {
                    n.normalize().dot(cross.normalize())
                } else {
                    -1.
                });
            }
        }
    }
    let bad = directed
        .iter()
        .filter(|&(&(a, b), &n)| a == b || n != 1 || directed.get(&(b, a)) != Some(&1))
        .count();
    json!({"open":q.open_edges,"overused":q.overused_edges,"volume":q.signed_volume,
           "triangles":q.triangles,"unique":vs.len(),"unmatched":bad,"min_cos":lowest})
}

#[cfg(feature = "joined-bore-study")]
fn motion(join: &vcad_kernel_booleans::joined_bore::JoinedBore) -> Value {
    use vcad_kernel_booleans::joined_bore::Motion;
    let zero = Vec3::new(0., 0., 0.);
    let vec = |v: Vec3| [v.x, v.y, v.z];
    let mut out = Vec::new();
    for (index, s) in join.stations().enumerate() {
        let mut rates = Vec::new();
        for i in 0..6 {
            let mut d = Motion {
                radii: [0.; 2],
                centers: [zero; 2],
            };
            match i % 3 {
                0 => d.radii[i / 3] = 1.,
                1 => d.centers[i / 3] = Vec3::x(),
                _ => d.centers[i / 3] = Vec3::y(),
            }
            let (dp, dn) = s.push(d);
            rates.push([vec(dp), vec(dn)]);
        }
        let weight = |j: usize| (((index * 17 + j * 31) % 103) as f64 - 51.) / 512.;
        let back = s.pull(
            Vec3::new(weight(0), weight(1), weight(2)),
            Vec3::new(weight(3), weight(4), weight(5)),
        );
        let [a, b] = back.centers;
        out.push(
            json!({"point":vec(s.point-Point3::origin()),"normal":vec(s.normal),"rates":rates,
                "pull":[back.radii[0],a.x,a.y,back.radii[1],b.x,b.y]}),
        );
    }
    json!(out)
}

#[cfg(all(test, feature = "joined-bore-study"))]
mod tests {
    use super::*;
    use vcad_kernel_booleans::joined_bore::{construct, Motion};

    #[test]
    fn reject_nontransverse_or_incomplete_openings() {
        let tool = Solid::cylinder(1., 10., 48);
        let a = Solid::cube(12., 10., 8.).difference(&tool.translate(5., 5., -1.));
        let stock = a.as_brep().unwrap();
        for b in [
            tool.translate(7., 5., -1.),
            tool.translate(7.1, 5., -1.),
            tool.translate(5., 5., -1.),
            Solid::cylinder(0.5, 10., 48).translate(5.1, 5., -1.),
            tool.translate(6.9, 5., 1.),
            tool.rotate(2., 0., 0.).translate(6.9, 5., -1.),
            Solid::cylinder(3.5, 10., 48).translate(9., 5., -1.),
        ] {
            assert!(construct(stock, b.as_brep().unwrap()).is_none());
        }
    }

    #[test]
    fn shared_junctions_match_after_rotating_stock_and_reversing_tool() {
        let place = |s: Solid| s.rotate(28., -33., 11.).translate(-1., 2., 4.);
        let tool = Solid::cylinder(1., 10., 48);
        let first = place(Solid::cube(12., 10., 8.).difference(&tool.translate(5., 5., -1.)));
        for gap in [-0.5, -0.01, -0.00001] {
            let b = place(tool.rotate(180., 0., 0.).translate(7. + gap, 5., 9.));
            let joined = construct(first.as_brep().unwrap(), b.as_brep().unwrap()).unwrap();
            let s: Vec<_> = joined.stations().collect();
            let half = s.len() / 2;
            let d = Motion {
                radii: [0.25, -0.43],
                centers: [Vec3::x(), Vec3::y()],
            };
            for (i, j) in [(0, s.len() - 1), (half - 1, half)] {
                assert!((s[i].point - s[j].point).norm() < 1e-10);
                assert!((s[i].push(d).0 - s[j].push(d).0).norm() < 1e-8);
                assert!((s[i].normal - s[j].normal).norm() > 1.);
            }
            for q in &s {
                let (v, n) = q.push(d);
                let p = q.pull(Vec3::z(), Vec3::y());
                let rhs = p.radii[0] * d.radii[0]
                    + p.radii[1] * d.radii[1]
                    + p.centers[0].x
                    + p.centers[1].y;
                assert!((v.z + n.y - rhs).abs() < 1e-10);
            }
        }
    }
}

#[cfg(all(test, feature = "joined-bore-study"))]
#[test]
fn joined_caps_retain_indexed_triangles_under_tool_edits() {
    let stock = Solid::cube(12., 10., 8.);
    let make = |a: f64, u: f64, y: f64| {
        let first = stock.difference(&Solid::cylinder(a, 10., 48).translate(5., 5., -1.));
        let tool = Solid::cylinder(1., 10., 48).translate(u, y, -1.);
        let join = vcad_kernel_booleans::joined_bore::construct(
            first.as_brep().unwrap(),
            tool.as_brep().unwrap(),
        )
        .unwrap();
        Solid::from_brep(join.body)
    };
    for gap in [-0.00001, -0.01, -0.5] {
        let u = 7. + gap;
        let nominal = make(1., u, 5.);
        for trial in [
            make(1. - 1e-6, u, 5.),
            make(1., u + 1e-6, 5.),
            make(1., u, 5. - 1e-6),
        ] {
            for n in [24, 48] {
                let a = nominal.to_mesh(n);
                let b = trial.to_mesh(n);
                let q = vcad_kernel_booleans::mesh_report(&b);
                assert_eq!((q.open_edges, q.overused_edges), (0, 0));
                assert_eq!(a.vertices.len(), b.vertices.len());
                assert!(
                    a.indices == b.indices && a.face_ids == b.face_ids,
                    "cap connectivity changed at gap {gap}, resolution {n}"
                );
            }
        }
    }
}
