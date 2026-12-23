//! Choosing faces and edges of a part by what they are and where they lie.
//!
//! A pick starts with every face or edge and narrows that down step by step, so
//! `[Kind(plane), Farthest(z)]` is the highest of the flat faces.

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use solidgrad_kernel::{EdgeInfo, FaceInfo, Fold, Kind, Path, Solid};

use crate::error::CoreError;
use crate::evaluate::Part;
use crate::expr::{collect_vec3, Expr};

type Vec3 = [f64; 3];

/// Names that programs use, with the core's name for the surface.
pub type Names = BTreeMap<String, String>;

/// How far apart places may be, as a share of the part, to count as level.
const LEVEL: f64 = 1e-7;

/// Steps that each keep some of the faces that are left.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[serde(transparent)]
pub struct FacePick(pub Vec<FaceStep>);

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(tag = "by", rename_all = "snake_case")]
pub enum FaceStep {
    /// All faces on the surfaces with these names.
    Named {
        names: Vec<String>,
    },
    /// `plane`, `cylinder`, `cone`, `sphere`, `torus`, `helix` or `spline`.
    Kind {
        kind: String,
    },
    /// Flat faces whose outward normal is within an angle of a direction.
    Facing {
        direction: [Expr; 3],
        tol_deg: Expr,
    },
    /// Round faces with this radius.
    Radius {
        radius: Expr,
        tol: Expr,
    },
    /// Round faces that go around material, or around a hole.
    Hollow {
        hollow: bool,
    },
    /// Those whose centres are farthest in a direction.
    Farthest {
        direction: [Expr; 3],
    },
    /// The one that passes nearest to a point.
    Near {
        point: [Expr; 3],
    },
    Largest,
    /// Those that share an edge with a face of another pick.
    Beside {
        faces: FacePick,
    },
    /// Adds the faces of another pick.
    Or {
        faces: FacePick,
    },
    /// Takes the faces of another pick away.
    Except {
        faces: FacePick,
    },
}

/// Steps that each keep some of the edges that are left.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[serde(transparent)]
pub struct EdgePick(pub Vec<EdgeStep>);

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(tag = "by", rename_all = "snake_case")]
pub enum EdgeStep {
    /// `line`, `circle` or `other`.
    Kind {
        kind: String,
    },
    /// `convex`, `concave` or `smooth`.
    Fold {
        fold: String,
    },
    /// Straight edges within an angle of a direction, either way.
    Along {
        direction: [Expr; 3],
        tol_deg: Expr,
    },
    /// Circles and arcs with this radius.
    Radius {
        radius: Expr,
        tol: Expr,
    },
    Farthest {
        direction: [Expr; 3],
    },
    Near {
        point: [Expr; 3],
    },
    Longest,
    /// Edges of the picked faces.
    Of {
        faces: FacePick,
    },
    /// Edges with a face of each pick on either side.
    Between {
        a: FacePick,
        b: FacePick,
    },
    Or {
        edges: EdgePick,
    },
    Except {
        edges: EdgePick,
    },
}

impl FacePick {
    pub fn collect_params(&self, used: &mut BTreeSet<usize>) {
        for step in &self.0 {
            match step {
                FaceStep::Facing { direction, tol_deg } => {
                    collect_vec3(direction, used);
                    tol_deg.collect_params(used);
                }
                FaceStep::Radius { radius, tol } => {
                    radius.collect_params(used);
                    tol.collect_params(used);
                }
                FaceStep::Farthest { direction: v } | FaceStep::Near { point: v } => {
                    collect_vec3(v, used)
                }
                FaceStep::Beside { faces }
                | FaceStep::Or { faces }
                | FaceStep::Except { faces } => faces.collect_params(used),
                FaceStep::Named { .. }
                | FaceStep::Kind { .. }
                | FaceStep::Hollow { .. }
                | FaceStep::Largest => {}
            }
        }
    }
}

impl EdgePick {
    pub fn collect_params(&self, used: &mut BTreeSet<usize>) {
        for step in &self.0 {
            match step {
                EdgeStep::Along { direction, tol_deg } => {
                    collect_vec3(direction, used);
                    tol_deg.collect_params(used);
                }
                EdgeStep::Radius { radius, tol } => {
                    radius.collect_params(used);
                    tol.collect_params(used);
                }
                EdgeStep::Farthest { direction: v } | EdgeStep::Near { point: v } => {
                    collect_vec3(v, used)
                }
                EdgeStep::Of { faces } => faces.collect_params(used),
                EdgeStep::Between { a, b } => {
                    a.collect_params(used);
                    b.collect_params(used);
                }
                EdgeStep::Or { edges } | EdgeStep::Except { edges } => edges.collect_params(used),
                EdgeStep::Kind { .. } | EdgeStep::Fold { .. } | EdgeStep::Longest => {}
            }
        }
    }
}

pub fn kind_name(kind: Kind) -> &'static str {
    match kind {
        Kind::Plane => "plane",
        Kind::Cylinder => "cylinder",
        Kind::Cone => "cone",
        Kind::Sphere => "sphere",
        Kind::Torus => "torus",
        Kind::Helix => "helix",
        Kind::Spline => "spline",
    }
}

pub fn path_name(kind: Path) -> &'static str {
    match kind {
        Path::Line => "line",
        Path::Circle => "circle",
        Path::Other => "other",
    }
}

pub fn fold_name(fold: Fold) -> &'static str {
    match fold {
        Fold::Convex => "convex",
        Fold::Concave => "concave",
        Fold::Smooth => "smooth",
    }
}

/// A solid whose faces and edges can be picked.
pub struct Picker<'a> {
    solid: &'a Solid,
    /// Where the solid's origin is.
    at: Vec3,
    theta: &'a [f64],
    names: &'a Names,
    pub faces: Vec<FaceInfo>,
    pub edges: Vec<EdgeInfo>,
}

fn bad(what: impl Into<String>) -> CoreError {
    CoreError::CadBuild(what.into())
}

fn parsed<T: serde::de::DeserializeOwned>(json: &str) -> Result<T, CoreError> {
    serde_json::from_str(json).map_err(|e| CoreError::InvalidSpec(e.to_string()))
}

fn known(value: &str, all: &[&str]) -> Result<(), CoreError> {
    if all.contains(&value) {
        return Ok(());
    }
    let all = all.join(", ");
    Err(CoreError::InvalidSpec(format!(
        "`{value}` is not one of {all}"
    )))
}

fn dot(a: &Vec3, b: &Vec3) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// The angle between two unit vectors, also when it is tiny.
fn angle(a: &Vec3, b: &Vec3) -> f64 {
    let off = [0, 1, 2].map(|k| {
        let (i, j) = ((k + 1) % 3, (k + 2) % 3);
        a[i] * b[j] - a[j] * b[i]
    });
    dot(&off, &off).sqrt().atan2(dot(a, b))
}

/// Keep the entries with the greatest score, up to `slack`.
fn keep_greatest(left: &mut Vec<usize>, score: impl Fn(usize) -> f64, slack: f64) {
    let most = left
        .iter()
        .map(|&i| score(i))
        .fold(f64::NEG_INFINITY, f64::max);
    left.retain(|&i| score(i) >= most - slack);
}

impl<'a> Picker<'a> {
    pub fn new(
        solid: &'a Solid,
        at: Vec3,
        theta: &'a [f64],
        names: &'a Names,
    ) -> Result<Self, CoreError> {
        let fail = |e: solidgrad_kernel::Error| bad(e.to_string());
        Ok(Picker {
            solid,
            at,
            theta,
            names,
            faces: solid.describe_faces().map_err(fail)?,
            edges: solid.describe_edges().map_err(fail)?,
        })
    }

    fn point(&self, p: &[Expr; 3]) -> Result<Vec3, CoreError> {
        let mut out = [0.0; 3];
        for k in 0..3 {
            out[k] = p[k].eval(self.theta)? - self.at[k];
        }
        Ok(out)
    }

    fn direction(&self, d: &[Expr; 3]) -> Result<Vec3, CoreError> {
        let mut out = [0.0; 3];
        for k in 0..3 {
            out[k] = d[k].eval(self.theta)?;
        }
        let most = out.iter().fold(0.0, |a: f64, x| a.max(x.abs()));
        if !(most > 0.0 && most.is_finite()) {
            return Err(bad("a direction must be finite and not zero"));
        }
        let out = out.map(|x| x / most);
        let len = dot(&out, &out).sqrt();
        Ok(out.map(|x| x / len))
    }

    fn level(&self) -> f64 {
        LEVEL * self.solid.bounds.diagonal()
    }

    /// The name that programs use for a face.
    fn face_name(&self, i: usize) -> &str {
        let own = &self.faces[i].name;
        let known = self.names.iter().find(|(_, x)| *x == own);
        known.map_or(own, |(name, _)| name)
    }

    /// JSON that describes the faces found by a pick in JSON.
    pub fn list_faces(&self, pick: &str) -> Result<String, CoreError> {
        let world = |p: &Vec3| -> Vec3 { std::array::from_fn(|k| p[k] + self.at[k]) };
        let row = |i: usize| {
            let f = &self.faces[i];
            json!({
                "index": i,
                "name": self.face_name(i),
                "kind": kind_name(f.kind),
                "area": f.area,
                "center": world(&f.center),
                "normal": f.normal,
                "axis": f.axis.map(|[p, z]| [world(&p), z]),
                "radius": f.radius,
                "hollow": f.hollow,
                "edges": f.edges,
            })
        };
        let found = self.faces(&parsed(pick)?)?.into_iter();
        Ok(Value::from_iter(found.map(row)).to_string())
    }

    /// JSON that describes the edges found by a pick in JSON.
    pub fn list_edges(&self, pick: &str) -> Result<String, CoreError> {
        let world = |p: &Vec3| -> Vec3 { std::array::from_fn(|k| p[k] + self.at[k]) };
        let row = |i: usize| {
            let e = &self.edges[i];
            json!({
                "index": i,
                "faces": e.faces,
                "between": e.faces.map(|f| self.face_name(f)),
                "kind": path_name(e.kind),
                "fold": fold_name(e.fold),
                "length": e.length,
                "center": world(&e.center),
                "direction": e.direction,
                "radius": e.radius,
                "ends": e.ends.map(|p| p.map(|p| world(&p))),
            })
        };
        let found = self.edges(&parsed(pick)?)?.into_iter();
        Ok(Value::from_iter(found.map(row)).to_string())
    }

    /// The faces that a pick leaves, in order. That can be none.
    pub fn faces(&self, pick: &FacePick) -> Result<Vec<usize>, CoreError> {
        let mut left: Vec<usize> = (0..self.faces.len()).collect();
        for step in &pick.0 {
            match step {
                FaceStep::Named { names } => {
                    let mut own = Vec::new();
                    for name in names {
                        let surface = self.names.get(name).unwrap_or(name);
                        if !self.faces.iter().any(|f| f.name == *surface) {
                            return Err(bad(format!("there is no face `{name}`")));
                        }
                        own.push(surface);
                    }
                    left.retain(|&i| own.contains(&&self.faces[i].name));
                }
                FaceStep::Kind { kind } => {
                    let all = [
                        "plane", "cylinder", "cone", "sphere", "torus", "helix", "spline",
                    ];
                    known(kind, &all)?;
                    left.retain(|&i| kind_name(self.faces[i].kind) == kind);
                }
                FaceStep::Facing { direction, tol_deg } => {
                    let way = self.direction(direction)?;
                    let most = tol_deg.eval(self.theta)?.to_radians();
                    let near = |n: Vec3| angle(&n, &way) <= most;
                    left.retain(|&i| self.faces[i].normal.is_some_and(near));
                }
                FaceStep::Radius { radius, tol } => {
                    let (r, tol) = (radius.eval(self.theta)?, tol.eval(self.theta)?);
                    let near = |x: f64| (x - r).abs() <= tol;
                    left.retain(|&i| self.faces[i].radius.is_some_and(near));
                }
                FaceStep::Hollow { hollow } => left.retain(|&i| {
                    let f = &self.faces[i];
                    !matches!(f.kind, Kind::Plane | Kind::Spline) && f.hollow == *hollow
                }),
                FaceStep::Farthest { direction } => {
                    let way = self.direction(direction)?;
                    let far = |i: usize| dot(&self.faces[i].center, &way);
                    keep_greatest(&mut left, far, self.level());
                }
                FaceStep::Near { point } => {
                    let p = self.point(point)?;
                    let far = |i: usize| self.solid.distance_to_face(i, &p);
                    left = self.nearest(left, far, "two faces are equally near to the point")?;
                }
                FaceStep::Largest => {
                    let most = left.iter().map(|&i| self.faces[i].area).fold(0.0, f64::max);
                    keep_greatest(&mut left, |i| self.faces[i].area, LEVEL * most);
                }
                FaceStep::Beside { faces } => {
                    let of = self.faces(faces)?;
                    let beside = |i: usize| {
                        self.edges.iter().any(|e| {
                            let [a, b] = e.faces;
                            a == i && of.contains(&b) || b == i && of.contains(&a)
                        })
                    };
                    left.retain(|&i| !of.contains(&i) && beside(i));
                }
                FaceStep::Or { faces } => {
                    left.extend(self.faces(faces)?);
                    left.sort();
                    left.dedup();
                }
                FaceStep::Except { faces } => {
                    let out = self.faces(faces)?;
                    left.retain(|i| !out.contains(i));
                }
            }
        }
        Ok(left)
    }

    /// The edges that a pick leaves, in order. That can be none.
    pub fn edges(&self, pick: &EdgePick) -> Result<Vec<usize>, CoreError> {
        let mut left: Vec<usize> = (0..self.edges.len()).collect();
        for step in &pick.0 {
            match step {
                EdgeStep::Kind { kind } => {
                    known(kind, &["line", "circle", "other"])?;
                    left.retain(|&i| path_name(self.edges[i].kind) == kind);
                }
                EdgeStep::Fold { fold } => {
                    known(fold, &["convex", "concave", "smooth"])?;
                    left.retain(|&i| fold_name(self.edges[i].fold) == fold);
                }
                EdgeStep::Along { direction, tol_deg } => {
                    let way = self.direction(direction)?;
                    let most = tol_deg.eval(self.theta)?.to_radians();
                    left.retain(|&i| {
                        let e = &self.edges[i];
                        let turn = |d: Vec3| angle(&d, &way).min(angle(&d.map(|x| -x), &way));
                        e.kind == Path::Line && e.direction.is_some_and(|d| turn(d) <= most)
                    });
                }
                EdgeStep::Radius { radius, tol } => {
                    let (r, tol) = (radius.eval(self.theta)?, tol.eval(self.theta)?);
                    let near = |x: f64| (x - r).abs() <= tol;
                    left.retain(|&i| self.edges[i].radius.is_some_and(near));
                }
                EdgeStep::Farthest { direction } => {
                    let way = self.direction(direction)?;
                    let far = |i: usize| dot(&self.edges[i].center, &way);
                    keep_greatest(&mut left, far, self.level());
                }
                EdgeStep::Near { point } => {
                    let p = self.point(point)?;
                    let far = |i: usize| self.solid.distance_to_edge(i, &p);
                    left = self.nearest(left, far, "two edges are equally near to the point")?;
                }
                EdgeStep::Longest => {
                    keep_greatest(&mut left, |i| self.edges[i].length, self.level())
                }
                EdgeStep::Of { faces } => {
                    let of = self.faces(faces)?;
                    let on = |i: usize| self.edges[i].faces.iter().any(|f| of.contains(f));
                    left.retain(|&i| on(i));
                }
                EdgeStep::Between { a, b } => {
                    let (a, b) = (self.faces(a)?, self.faces(b)?);
                    left.retain(|&i| {
                        let [f, g] = &self.edges[i].faces;
                        a.contains(f) && b.contains(g) || a.contains(g) && b.contains(f)
                    });
                }
                EdgeStep::Or { edges } => {
                    left.extend(self.edges(edges)?);
                    left.sort();
                    left.dedup();
                }
                EdgeStep::Except { edges } => {
                    let out = self.edges(edges)?;
                    left.retain(|i| !out.contains(i));
                }
            }
        }
        Ok(left)
    }

    fn nearest(
        &self,
        left: Vec<usize>,
        far: impl Fn(usize) -> solidgrad_kernel::Result<f64>,
        tie: &'static str,
    ) -> Result<Vec<usize>, CoreError> {
        if left.is_empty() {
            return Ok(left);
        }
        let all: Result<Vec<_>, _> = left.into_iter().map(|i| Ok((far(i)?, i))).collect();
        let hit = all.and_then(|all| self.solid.nearest(all, tie));
        Ok(vec![hit.map_err(|e| bad(e.to_string()))?])
    }
}

/// The faces of a part that node `i` picks, at least one.
pub(crate) fn faces(
    i: usize,
    part: &Part,
    pick: &FacePick,
    theta: &[f64],
    names: &Names,
) -> Result<Vec<usize>, CoreError> {
    let found = part.picker(theta, names).and_then(|p| p.faces(pick));
    chosen(i, "face", found)
}

/// The sharp edges of a part that node `i` picks, at least one.
pub(crate) fn sharp_edges(
    i: usize,
    part: &Part,
    pick: &EdgePick,
    theta: &[f64],
    names: &Names,
) -> Result<Vec<usize>, CoreError> {
    let found = part.picker(theta, names).and_then(|p| {
        let mut found = p.edges(pick)?;
        found.retain(|&e| p.edges[e].fold != Fold::Smooth);
        Ok(found)
    });
    chosen(i, "sharp edge", found)
}

fn chosen(
    i: usize,
    what: &str,
    found: Result<Vec<usize>, CoreError>,
) -> Result<Vec<usize>, CoreError> {
    match found {
        Ok(found) if found.is_empty() => Err(bad(format!("node {i}: no {what} matches the pick"))),
        Err(CoreError::CadBuild(e)) => Err(bad(format!("node {i}: {e}"))),
        done => done,
    }
}
