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

#[derive(Deserialize)]
struct Case {
    scope: String,
    x: [f64; 12],
    shift: [f64; 3],
    path: String,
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
            if let Some(body) = body {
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
                let t = Instant::now();
                row["step_error"] = json!(part.to_step(&self.path).err().map(|e| e.to_string()));
                row["step_us"] = json!(t.elapsed().as_secs_f64() * 1e6);
                for n in [24, 48] {
                    let m = part.to_mesh(n);
                    row[n.to_string()] = display(&m);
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
