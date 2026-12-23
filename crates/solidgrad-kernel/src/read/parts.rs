//! The solids of a STEP file with their names, units and places.

use super::file::{File, Value};
use super::path::{Axes, Space};
use super::{fail, ReadError, ReadResult};
use crate::scalar::Var;
use crate::solid::Solid;
use crate::surface::Placement;
use crate::vec3::{add, cross, dot, norm, scale, sub, Bounds, P};
use std::collections::{HashMap, HashSet};
use std::f64::consts::PI;
use std::sync::Arc;

/// One solid of a file. A part that an assembly uses many times is there for each use.
#[derive(Clone, Debug)]
pub struct Part {
    /// The name of its product, or of the solid itself.
    pub name: String,
    /// The solid near the origin, or why it cannot be read.
    pub solid: Result<Arc<Solid>, ReadError>,
    /// Where it stands, in millimetres.
    pub place: Placement,
}

/// A turn, a scale and a shift.
#[derive(Clone, Copy)]
struct Move {
    turn: [P; 3],
    size: f64,
    shift: P,
}

const STAY: Move = Move {
    turn: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
    size: 1.0,
    shift: [0.0; 3],
};

impl Move {
    fn turned(&self, p: &P) -> P {
        [0, 1, 2].map(|i| dot(&self.turn[i], p))
    }
    fn point(&self, p: &P) -> P {
        add(&scale(&self.turned(p), &self.size), &self.shift)
    }
    /// This move, then another.
    fn then(&self, next: &Move) -> Move {
        let columns = [0, 1, 2].map(|k| next.turned(&[0, 1, 2].map(|i| self.turn[i][k])));
        Move {
            turn: [0, 1, 2].map(|i| [0, 1, 2].map(|k| columns[k][i])),
            size: self.size * next.size,
            shift: next.point(&self.shift),
        }
    }
    /// From one set of axes to another.
    fn between(a: &Axes, b: &Axes, size: f64) -> Move {
        let turn = [0, 1, 2]
            .map(|i| [0, 1, 2].map(|k| a.x[k] * b.x[i] + a.y[k] * b.y[i] + a.z[k] * b.z[i]));
        let there = Move {
            turn,
            size,
            shift: [0.0; 3],
        };
        Move {
            shift: sub(&b.at, &there.point(&a.at)),
            ..there
        }
    }
    fn placement(&self) -> Placement {
        let [x, y, z] = &self.turn;
        Placement {
            turn: self.turn.map(|r| r.map(Var::from)),
            mirror: dot(&cross(x, y), z) < 0.0,
            scale: self.size.into(),
            shift: self.shift.map(Var::from),
        }
    }
}

/// How the shapes of a file hang together.
struct Tree<'a> {
    file: &'a File<'a>,
    /// Representations that stand for the same shape, by the first of them.
    same: HashMap<u64, u64>,
    /// What each of those holds: another one and where it goes.
    holds: HashMap<u64, Vec<(u64, Move)>>,
    /// Names of the products that they show.
    names: HashMap<u64, String>,
    built: HashMap<u64, (Result<Arc<Solid>, ReadError>, P)>,
    out: Vec<Part>,
}

/// Every solid of a STEP file.
///
/// Fails if the text is no STEP file, or if it has no solids. A solid that cannot be read
/// says so itself, and the others are there all the same.
pub fn read_step(text: &str) -> Result<Vec<Part>, ReadError> {
    let file = File::new(text)?;
    let mut tree = Tree {
        file: &file,
        same: HashMap::new(),
        holds: HashMap::new(),
        names: HashMap::new(),
        built: HashMap::new(),
        out: vec![],
    };
    tree.connect()?;
    let shows: Vec<u64> = file
        .order
        .iter()
        .copied()
        .filter(|r| tree.is_shape(*r))
        .collect();
    let held: HashSet<u64> = tree.holds.values().flatten().map(|h| h.0).collect();
    let mut roots: Vec<u64> = Vec::new();
    for r in &shows {
        let r = tree.root(*r);
        if !held.contains(&r) && !roots.contains(&r) {
            roots.push(r);
        }
    }
    let mut members: HashMap<u64, Vec<u64>> = HashMap::new();
    for r in shows {
        members.entry(tree.root(r)).or_default().push(r);
    }
    for r in roots {
        tree.visit(r, &STAY, &members, &mut vec![])?;
    }
    if tree.out.is_empty() {
        // Solids that no shape lists.
        for id in &file.order {
            if is_solid(file.kind(*id)) {
                tree.solid(*id, None, "", &STAY)?;
            }
        }
    }
    if tree.out.is_empty() {
        return fail(None, "the file has no solids");
    }
    Ok(tree.out)
}

fn is_solid(kind: &str) -> bool {
    ["MANIFOLD_SOLID_BREP", "BREP_WITH_VOIDS", "FACETED_BREP"]
        .iter()
        .any(|k| kind.eq_ignore_ascii_case(k))
}

impl Tree<'_> {
    fn is_shape(&self, id: u64) -> bool {
        let kind = self.file.kind(id).to_ascii_uppercase();
        kind.ends_with("SHAPE_REPRESENTATION") && kind != "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION"
    }

    fn root(&self, mut id: u64) -> u64 {
        while let Some(next) = self.same.get(&id) {
            id = *next;
        }
        id
    }

    fn connect(&mut self) -> ReadResult<()> {
        let file = self.file;
        let of_kind = |names: &[&str]| -> Vec<u64> {
            let is = |id: &u64| names.iter().any(|n| file.kind(*id).eq_ignore_ascii_case(n));
            file.order.iter().copied().filter(is).collect()
        };
        for id in of_kind(&["SHAPE_REPRESENTATION_RELATIONSHIP"]) {
            let e = file.get(id)?;
            let (a, b) = (self.root(e.link(2)?), self.root(e.link(3)?));
            if a != b {
                self.same.insert(b, a);
            }
        }
        // The shape of each product.
        let mut shows: HashMap<u64, u64> = HashMap::new();
        for id in of_kind(&["SHAPE_DEFINITION_REPRESENTATION"]) {
            let e = file.get(id)?;
            let (of, shape) = (file.get(e.link(0)?)?, self.root(e.link(1)?));
            let Some(Value::Ref(product)) = of.values().get(2) else {
                continue;
            };
            if file
                .kind(*product)
                .to_ascii_uppercase()
                .starts_with("PRODUCT_DEFINITION")
            {
                shows.insert(*product, shape);
                if let Some(name) = self.product(*product) {
                    self.names.entry(shape).or_insert(name);
                }
            }
        }
        for id in of_kind(&["CONTEXT_DEPENDENT_SHAPE_REPRESENTATION"]) {
            let e = file.get(id)?;
            let link = file.get(e.link(0)?)?;
            let Ok(ends) = link.part("REPRESENTATION_RELATIONSHIP") else {
                continue;
            };
            let how = link.part("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION")?;
            let how = file.get(how[0].link(link.id)?)?;
            if how.name() != "ITEM_DEFINED_TRANSFORMATION" {
                return fail(
                    Some(how.id),
                    "an assembly places a part in a way that cannot be read",
                );
            }
            let shapes = [ends[2].link(link.id)?, ends[3].link(link.id)?];
            let items = [how.link(2)?, how.link(3)?];
            // The use of the part says which of the two is the whole.
            let use_ = file.get(file.get(e.link(1)?)?.link(2)?)?;
            let whole = use_.link(3).ok().and_then(|p| shows.get(&p));
            let part = use_.link(4).ok().and_then(|p| shows.get(&p));
            let [a, b] = shapes.map(|s| self.root(s));
            let turned = whole == Some(&a) && part == Some(&b) && a != b;
            let [from, to] = if turned { [1, 0] } else { [0, 1] };
            let axes = |k: usize| self.space(shapes[k])?.axes(items[k]);
            let place = Move::between(&axes(from)?, &axes(to)?, 1.0);
            let (part, whole) = if turned { (b, a) } else { (a, b) };
            self.holds.entry(whole).or_default().push((part, place));
        }
        Ok(())
    }

    fn product(&self, definition: u64) -> Option<String> {
        let d = self.file.get(definition).ok()?;
        let formation = self.file.get(d.link(2).ok()?).ok()?;
        let product = self.file.get(formation.link(2).ok()?).ok()?;
        let named = [product.text(1), product.text(0)];
        named.into_iter().find(|n| !n.trim().is_empty())
    }

    /// The units in which a representation gives its numbers.
    fn space(&self, shape: u64) -> ReadResult<Space<'_>> {
        let mut out = Space {
            file: self.file,
            length: 1.0,
            angle: 1.0,
            center: [0.0; 3],
        };
        let e = self.file.get(shape)?;
        let Some(Value::Ref(context)) = e.values().get(2) else {
            return Ok(out);
        };
        let context = self.file.get(*context)?;
        let Ok(units) = context.part("GLOBAL_UNIT_ASSIGNED_CONTEXT") else {
            return Ok(out);
        };
        for unit in units.first().unwrap_or(&Value::Nothing).links(context.id)? {
            let u = self.file.get(unit)?;
            if u.has("LENGTH_UNIT") {
                out.length = 1e3 * self.unit(unit, 0)?;
            } else if u.has("PLANE_ANGLE_UNIT") {
                out.angle = self.unit(unit, 0)?;
            }
        }
        Ok(out)
    }

    /// A unit in metres or radians.
    fn unit(&self, id: u64, depth: usize) -> ReadResult<f64> {
        let u = self.file.get(id)?;
        if let Ok(si) = u.part("SI_UNIT") {
            let prefix = si.first().map_or("", Value::word);
            let powers = [
                ("", 0),
                ("KILO", 3),
                ("HECTO", 2),
                ("DECA", 1),
                ("DECI", -1),
                ("CENTI", -2),
                ("MILLI", -3),
                ("MICRO", -6),
                ("NANO", -9),
            ];
            return match powers.iter().find(|p| p.0 == prefix) {
                Some(p) => Ok(10_f64.powi(p.1)),
                None => fail(Some(id), format!("the unit prefix {prefix} is not known")),
            };
        }
        if let (Ok(own), true) = (u.part("CONVERSION_BASED_UNIT"), depth < 8) {
            let measure = self
                .file
                .get(own.get(1).unwrap_or(&Value::Nothing).link(id)?)?;
            // Of several types, the one with the values is not the last.
            let values = measure.records.iter().map(|r| &r.1).find(|v| v.len() == 2);
            let Some([value, unit]) = values.map(|v| &v[..]) else {
                return fail(Some(id), "a unit has no size");
            };
            let size = value.number(id)? * self.unit(unit.link(id)?, depth + 1)?;
            // Many files round the size of a degree.
            let degree = PI / 180.0;
            return Ok(if (size - degree).abs() < 1e-5 * degree {
                degree
            } else {
                size
            });
        }
        fail(Some(id), "a unit cannot be read")
    }

    fn visit(
        &mut self,
        shape: u64,
        place: &Move,
        members: &HashMap<u64, Vec<u64>>,
        within: &mut Vec<u64>,
    ) -> ReadResult<()> {
        if within.contains(&shape) || within.len() > 100 {
            return fail(Some(shape), "an assembly contains itself");
        }
        within.push(shape);
        let name = self.names.get(&shape).cloned().unwrap_or_default();
        for m in members.get(&shape).into_iter().flatten() {
            let e = self.file.get(*m)?;
            for item in e.links(1)? {
                let kind = self.file.kind(item).to_ascii_uppercase();
                if is_solid(&kind) || kind == "SHELL_BASED_SURFACE_MODEL" {
                    self.solid(item, Some(*m), &name, place)?;
                } else if kind == "MAPPED_ITEM" {
                    let e = self.file.get(item)?;
                    let map = self.file.get(e.link(1)?)?;
                    let (from, source) = (map.link(0)?, map.link(1)?);
                    let a = self.space(source)?.axes(from)?;
                    let (b, size) = self.target(*m, e.link(2)?)?;
                    let there = Move::between(&a, &b, size).then(place);
                    self.visit(self.root(source), &there, members, within)?;
                }
            }
        }
        for (part, there) in self.holds.get(&shape).cloned().unwrap_or_default() {
            self.visit(part, &there.then(place), members, within)?;
        }
        within.pop();
        Ok(())
    }

    /// Where a copy goes, and its scale.
    fn target(&self, shape: u64, id: u64) -> ReadResult<(Axes, f64)> {
        let space = self.space(shape)?;
        let e = self.file.get(id)?;
        if e.name() != "CARTESIAN_TRANSFORMATION_OPERATOR_3D" {
            return Ok((space.axes(id)?, 1.0));
        }
        // Name, name, description, three axes, origin and scale, or fewer names.
        let all = e.values();
        let n = all.len();
        let axis = |i: usize| match all.get(i) {
            Some(Value::Ref(d)) => space.direction(*d).map(Some),
            _ => Ok(None),
        };
        if n < 6 {
            return fail(Some(id), "a copy has no place");
        }
        let x = axis(n - 5)?.unwrap_or([1.0, 0.0, 0.0]);
        let y = axis(n - 4)?.unwrap_or([0.0, 1.0, 0.0]);
        let at = space.point(all[n - 3].link(id)?)?;
        let size = all[n - 2].number(id).unwrap_or(1.0);
        let z = axis(n - 1)?.unwrap_or_else(|| cross(&x, &y));
        let square = [dot(&x, &y), dot(&y, &z), dot(&x, &z)];
        if norm(&square) > 1e-6 || size <= 0.0 {
            return fail(Some(id), "a copy is stretched");
        }
        Ok((Axes { at, x, y, z }, size))
    }

    fn solid(
        &mut self,
        id: u64,
        shape: Option<u64>,
        product: &str,
        place: &Move,
    ) -> ReadResult<()> {
        if !self.built.contains_key(&id) {
            let made = self.build(id, shape);
            let made = match made {
                Ok((solid, at)) => (Ok(Arc::new(solid)), at),
                Err(e) => (Err(e), [0.0; 3]),
            };
            self.built.insert(id, made);
        }
        let (solid, at) = self.built[&id].clone();
        let own = self.file.get(id)?.text(0);
        let name = [product.trim(), own.trim()]
            .into_iter()
            .find(|n| !n.is_empty());
        self.out.push(Part {
            name: name.unwrap_or("part").into(),
            solid,
            place: Move { shift: at, ..STAY }.then(place).placement(),
        });
        Ok(())
    }

    /// A solid and where its origin is in the file.
    fn build(&self, id: u64, shape: Option<u64>) -> ReadResult<(Solid, P)> {
        let e = self.file.get(id)?;
        let mut space = match shape {
            Some(s) => self.space(s)?,
            None => Space {
                file: self.file,
                length: 1.0,
                angle: 1.0,
                center: [0.0; 3],
            },
        };
        if e.name() == "FACETED_BREP" {
            return fail(
                Some(id),
                "faces given by their corners alone cannot be read yet",
            );
        }
        let (outer, inner) = match e.name() {
            "SHELL_BASED_SURFACE_MODEL" => (e.links(1)?, vec![]),
            "BREP_WITH_VOIDS" => (vec![e.link(1)?], e.links(2)?),
            _ => (vec![e.link(1)?], vec![]),
        };
        space.center = self.middle(&space, outer[0])?;
        let mut out: Option<Solid> = None;
        let shells = outer
            .iter()
            .map(|s| (s, false))
            .chain(inner.iter().map(|s| (s, true)));
        for (k, (shell, cavity)) in shells.enumerate() {
            let feature = if k == 0 {
                "step".into()
            } else {
                format!("step{}", k + 1)
            };
            let made = space.shell(*shell)?.solid(&feature, cavity)?;
            match &mut out {
                None => out = Some(made),
                Some(all) => all.append(made),
            }
        }
        match out {
            Some(s) => Ok((s, space.center)),
            None => fail(Some(id), "a solid has no faces"),
        }
    }

    /// A point close to a shell that is far from the origin, or else the origin.
    fn middle(&self, space: &Space, shell: u64) -> ReadResult<P> {
        let mut b = Bounds::empty();
        let mut any = false;
        for f in self.file.get(shell)?.links(1).unwrap_or_default() {
            let face = self.file.get(f)?;
            for bound in face.links(1).unwrap_or_default() {
                let ring = self.file.get(self.file.get(bound)?.link(1)?)?;
                for o in ring.links(1).unwrap_or_default() {
                    let edge = self.file.get(self.file.get(o)?.link(3)?)?;
                    b.include(&space.vertex(edge.link(1)?)?, 0.0);
                    any = true;
                }
            }
        }
        let c = b.center();
        let far = any && norm(&c) > b.diagonal();
        Ok(if far { c } else { [0.0; 3] })
    }
}

impl Solid {
    /// Add the parts of a solid that has none in common with this one.
    fn append(&mut self, mut o: Solid) {
        let (s, v, e) = (self.surfaces.len(), self.vertices.len(), self.edges.len());
        for x in &mut o.vertices {
            x.on.iter_mut().for_each(|i| *i += s);
        }
        for x in &mut o.edges {
            x.on = x.on.map(|i| i + s);
            x.between = x.between.map(|i| i + s);
            x.ends = x.ends.map(|ends| ends.map(|i| i + v));
        }
        for x in &mut o.faces {
            x.surface += s;
            x.loops.iter_mut().flatten().for_each(|c| c.edge += e);
            x.outline = Default::default();
        }
        self.surfaces.append(&mut o.surfaces);
        self.vertices.append(&mut o.vertices);
        self.edges.append(&mut o.edges);
        self.faces.append(&mut o.faces);
        self.bounds = self.bounds.union(&o.bounds);
        self.fit = self.fit.max(o.fit);
    }
}
