//! STEP AP214 assembly import.
//!
//! Reads `PRODUCT_DEFINITION` hierarchy, `NEXT_ASSEMBLY_USAGE_OCCURRENCE`
//! parent-child relationships, and `REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION`
//! transforms to build a [`StepAssembly`] containing named parts and instances.

use std::collections::{HashMap, HashSet};
use std::path::Path;

use crate::entities::{parse_any_axis_placement, EntityArgs};
use crate::error::StepError;
use crate::reader::read_solid_from_file;
use solidgrad_step_parser::{Parser, StepFile};
use solidgrad_primitives::BRepSolid;

// ---------------------------------------------------------------------------
// Public output types
// ---------------------------------------------------------------------------

/// A 3-D placement parsed from `AXIS2_PLACEMENT_3D` in the parent frame.
///
/// The placement is given as:
/// - `origin`: translation of the child's local origin in the parent frame
/// - `x_axis`: X-axis direction in the parent frame
/// - `z_axis`: Z-axis direction (normal) in the parent frame
///
/// Y-axis = Z × X (right-hand rule).
#[derive(Debug, Clone)]
pub struct StepPlacement {
    /// Origin of the child coordinate frame in the parent frame (mm).
    pub origin: [f64; 3],
    /// X-axis direction in the parent frame (unit vector).
    pub x_axis: [f64; 3],
    /// Z-axis direction in the parent frame (unit vector).
    pub z_axis: [f64; 3],
}

impl Default for StepPlacement {
    fn default() -> Self {
        Self {
            origin: [0.0, 0.0, 0.0],
            x_axis: [1.0, 0.0, 0.0],
            z_axis: [0.0, 0.0, 1.0],
        }
    }
}

impl StepPlacement {
    /// Compute the Y-axis from Z × X.
    pub fn y_axis(&self) -> [f64; 3] {
        let z = self.z_axis;
        let x = self.x_axis;
        [
            z[1] * x[2] - z[2] * x[1],
            z[2] * x[0] - z[0] * x[2],
            z[0] * x[1] - z[1] * x[0],
        ]
    }

    /// Build a column-major 4×4 homogeneous transform matrix.
    ///
    /// Column order: `[x_col, y_col, z_col, translation_col]`.
    pub fn to_mat4(&self) -> [[f64; 4]; 4] {
        let x = self.x_axis;
        let y = self.y_axis();
        let z = self.z_axis;
        let o = self.origin;
        [
            [x[0], x[1], x[2], 0.0],
            [y[0], y[1], y[2], 0.0],
            [z[0], z[1], z[2], 0.0],
            [o[0], o[1], o[2], 1.0],
        ]
    }
}

/// A geometry part extracted from a STEP assembly.
///
/// One `StepPart` is created per `PRODUCT_DEFINITION` that has associated
/// `MANIFOLD_SOLID_BREP` geometry.
#[derive(Debug)]
pub struct StepPart {
    /// Identifier of the `PRODUCT_DEFINITION` entity (as a decimal string).
    pub id: String,
    /// Human-readable name from the associated `PRODUCT` entity.
    pub name: String,
    /// B-rep solids that belong to this part definition.
    pub solids: Vec<BRepSolid>,
}

/// An instance of a part placed in a STEP assembly.
///
/// Each `StepInstance` corresponds to one `REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION`
/// (or identity-transform `SHAPE_REPRESENTATION_RELATIONSHIP`) that relates
/// the parent and child shape representations.
#[derive(Debug)]
pub struct StepInstance {
    /// Numeric identifier (from `NEXT_ASSEMBLY_USAGE_OCCURRENCE` or synthetic counter).
    pub id: String,
    /// Human-readable name from the NAUO entity.
    pub name: String,
    /// `StepPart.id` of the part being placed.
    pub part_id: String,
    /// `StepPart.id` of the parent part. `None` means this is a root-level instance.
    pub parent_id: Option<String>,
    /// Local-to-parent placement transform.
    ///
    /// Both placement items contribute. Their order follows the relationship's
    /// representations, which can name either the child or the parent first.
    pub transform: StepPlacement,
}

/// The result of reading a STEP file as an assembly.
///
/// For single-body part files (no `PRODUCT_DEFINITION` hierarchy), this
/// degenerates to one part per `MANIFOLD_SOLID_BREP` with identity instances.
#[derive(Debug)]
pub struct StepAssembly {
    /// All geometry parts in the assembly.
    pub parts: Vec<StepPart>,
    /// All instances (placements of parts, potentially nested).
    pub instances: Vec<StepInstance>,
}

// ---------------------------------------------------------------------------
// Public entry points
// ---------------------------------------------------------------------------

/// Read a STEP file as an assembly from a path.
///
/// Falls back to flat part-per-solid mode for files without `PRODUCT_DEFINITION`
/// hierarchy.
pub fn read_step_assembly(path: impl AsRef<Path>) -> Result<StepAssembly, StepError> {
    let data = std::fs::read(path)?;
    read_step_assembly_from_buffer(&data)
}

/// Read a STEP file as an assembly from a byte buffer.
///
/// Falls back to flat part-per-solid mode for files without `PRODUCT_DEFINITION`
/// hierarchy.
pub fn read_step_assembly_from_buffer(data: &[u8]) -> Result<StepAssembly, StepError> {
    let step_file = Parser::parse(data)?;
    let reader = AssemblyReader::new(&step_file);
    reader.read()
}

/// One placed copy of a solid: which `MANIFOLD_SOLID_BREP` it is and where
/// the assembly puts it.
#[derive(Debug, Clone)]
pub struct SolidOccurrence {
    /// STEP entity id of the solid (matches `SolidImportReport::solid_id`).
    pub solid_id: u64,
    /// Local-to-world transform, row-major (`m[r][c]`, translation in the
    /// last column), in millimetres.
    pub transform: [[f64; 4]; 4],
    /// `PRODUCT` name of the part the solid belongs to.
    pub part_name: String,
    /// Name of the innermost assembly occurrence placing it (the part name
    /// when the file has no assembly).
    pub instance_name: String,
}

pub(crate) const IDENTITY: [[f64; 4]; 4] = [
    [1.0, 0.0, 0.0, 0.0],
    [0.0, 1.0, 0.0, 0.0],
    [0.0, 0.0, 1.0, 0.0],
    [0.0, 0.0, 0.0, 1.0],
];

fn mat_mul(a: &[[f64; 4]; 4], b: &[[f64; 4]; 4]) -> [[f64; 4]; 4] {
    let mut m = [[0.0; 4]; 4];
    for (r, row) in m.iter_mut().enumerate() {
        for (c, v) in row.iter_mut().enumerate() {
            *v = (0..4).map(|k| a[r][k] * b[k][c]).sum();
        }
    }
    m
}

/// Row-major local transform of a placement in mm.
fn placement_matrix(p: &StepPlacement) -> [[f64; 4]; 4] {
    let (x, y, z, o) = (p.x_axis, p.y_axis(), p.z_axis, p.origin);
    [
        [x[0], y[0], z[0], o[0]],
        [x[1], y[1], z[1], o[1]],
        [x[2], y[2], z[2], o[2]],
        [0.0, 0.0, 0.0, 1.0],
    ]
}

fn basis(frame: &crate::entities::AxisPlacement) -> Option<[solidgrad_math::Vec3; 3]> {
    let z = *frame.z_axis().as_ref();
    let y = z.cross(*frame.x_axis().as_ref());
    let length = y.norm();
    if !length.is_finite() || length < 1e-12 {
        return None;
    }
    let y = y.normalize();
    Some([y.cross(z), y, z])
}

/// OCCT uses a nonidentity axis alongside standalone B-rep items as
/// their placement. Only interpret direct product representations here.
/// Assembly frame items instead belong to their relationship transforms.
fn standalone_placement(
    file: &StepFile,
    reps: &[u64],
    bodies: &HashMap<u64, Vec<u64>>,
    scale: f64,
) -> Result<StepPlacement, StepError> {
    let mut placement = None;
    for &id in reps {
        let Some(rep) = file.get(id) else { continue };
        if rep.type_name != "ADVANCED_BREP_SHAPE_REPRESENTATION" || !bodies.contains_key(&id) {
            continue;
        }
        let items = rep.entity_ref_list(1)?;
        for item in items {
            if file.get(item).map(|e| e.type_name.as_str()) != Some("AXIS2_PLACEMENT_3D") {
                continue;
            }
            let frame = parse_any_axis_placement(file, item)?;
            let [x, _, z] = basis(&frame).ok_or_else(|| {
                StepError::InvalidGeometry(format!("degenerate STEP placement #{item}"))
            })?;
            let pose = StepPlacement {
                origin: [
                    frame.location.x * scale,
                    frame.location.y * scale,
                    frame.location.z * scale,
                ],
                x_axis: [x.x, x.y, x.z],
                z_axis: [z.x, z.y, z.z],
            };
            if !pose.origin.iter().all(|v| v.is_finite()) {
                return Err(StepError::InvalidGeometry(format!(
                    "nonfinite STEP placement #{item}"
                )));
            }
            if placement_matrix(&pose) == IDENTITY {
                continue;
            }
            if placement.is_some() || reps.len() != 1 {
                return Err(StepError::UnsupportedEntity(format!(
                    "ambiguous standalone STEP placement in representation #{id}"
                )));
            }
            placement = Some(pose);
        }
    }
    Ok(placement.unwrap_or_default())
}

/// The two representation frames of one transformed relationship.
struct PlacementLink {
    reps: [u64; 2],
    items: [u64; 2],
}

impl PlacementLink {
    fn resolve(
        &self,
        file: &StepFile,
        parent: &[u64],
        child: &[u64],
        scale: f64,
    ) -> Option<StepPlacement> {
        let [a, b] = self.reps;
        let [parent_item, child_item] = if parent.contains(&a) && child.contains(&b) {
            self.items
        } else if child.contains(&a) && parent.contains(&b) {
            [self.items[1], self.items[0]]
        } else {
            return None;
        };
        let src = parse_any_axis_placement(file, child_item).ok()?;
        let dst = parse_any_axis_placement(file, parent_item).ok()?;

        // OCCT expresses the destination in the source frame. Project the
        // reference direction into the plane normal to Z before using the
        // transpose as the inverse of the source rotation.
        let axes = basis(&src)?;
        let [x, _, z] = basis(&dst)?;
        Some(StepPlacement {
            origin: axes.map(|v| v.dot(dst.location - src.location) * scale),
            x_axis: axes.map(|v| v.dot(x)),
            z_axis: axes.map(|v| v.dot(z)),
        })
    }
}

/// Every placed copy of every solid in a parsed STEP file, with world
/// transforms composed through nested sub-assemblies. Structure only: no
/// B-rep is built, so this is cheap next to the flat read. A solid that
/// several assembly occurrences use appears once per occurrence (a KiCad
/// board's resistors, an assembly's screws).
pub fn solid_occurrences(file: &StepFile) -> Result<Vec<SolidOccurrence>, StepError> {
    let reader = AssemblyReader {
        file,
        geometry: false,
    };
    let (asm, part_solids) = reader.read_structure()?;
    let part_idx: HashMap<&str, usize> = asm
        .parts
        .iter()
        .enumerate()
        .map(|(i, p)| (p.id.as_str(), i))
        .collect();
    let mut children: HashMap<&str, Vec<&StepInstance>> = HashMap::new();
    let mut is_child: HashSet<&str> = HashSet::new();
    let mut flat_roots: Vec<&StepInstance> = Vec::new();
    for inst in &asm.instances {
        match &inst.parent_id {
            Some(parent) => {
                children.entry(parent.as_str()).or_default().push(inst);
                is_child.insert(inst.part_id.as_str());
            }
            None => flat_roots.push(inst),
        }
    }
    for v in children.values_mut() {
        v.sort_by(|a, b| a.id.cmp(&b.id));
    }

    let mut out = Vec::new();
    // (part index, world transform, instance name, depth)
    let mut stack: Vec<(usize, [[f64; 4]; 4], String, usize)> = Vec::new();
    for inst in &flat_roots {
        if let Some(&i) = part_idx.get(inst.part_id.as_str()) {
            let m = placement_matrix(&inst.transform);
            stack.push((i, m, inst.name.clone(), 0));
        }
    }
    if !children.is_empty() {
        for (i, p) in asm.parts.iter().enumerate() {
            if !is_child.contains(p.id.as_str()) {
                stack.push((i, IDENTITY, p.name.clone(), 0));
            }
        }
    }
    stack.reverse();
    while let Some((i, world, inst_name, depth)) = stack.pop() {
        let part = &asm.parts[i];
        for &solid_id in &part_solids[i] {
            out.push(SolidOccurrence {
                solid_id,
                transform: world,
                part_name: part.name.clone(),
                instance_name: if inst_name.is_empty() {
                    part.name.clone()
                } else {
                    inst_name.clone()
                },
            });
        }
        // A malformed file can make a part its own ancestor; real
        // assemblies are nowhere near this deep.
        if depth >= 32 {
            continue;
        }
        if let Some(kids) = children.get(part.id.as_str()) {
            for inst in kids.iter().rev() {
                if let Some(&k) = part_idx.get(inst.part_id.as_str()) {
                    let m = mat_mul(&world, &placement_matrix(&inst.transform));
                    stack.push((k, m, inst.name.clone(), depth + 1));
                }
            }
        }
    }
    Ok(out)
}

// ---------------------------------------------------------------------------
// Internal assembly reader
// ---------------------------------------------------------------------------

struct AssemblyReader<'a> {
    file: &'a StepFile,
    /// Build each part's B-rep solids. Off for [`solid_occurrences`], which
    /// only needs the structure (solid entity ids and placements) — reading
    /// every solid a second time doubled the import cost of an assembly.
    geometry: bool,
}

impl<'a> AssemblyReader<'a> {
    fn new(file: &'a StepFile) -> Self {
        Self {
            file,
            geometry: true,
        }
    }

    fn read(self) -> Result<StepAssembly, StepError> {
        self.read_structure().map(|(asm, _)| asm)
    }

    /// The assembly plus, per part (same order as `parts`), the STEP entity
    /// ids of its solids.
    fn read_structure(self) -> Result<(StepAssembly, Vec<Vec<u64>>), StepError> {
        let mut part_solid_ids: Vec<Vec<u64>> = Vec::new();
        // ---------------------------------------------------------------
        // Step 1: gather product names
        // PRODUCT(name, id, description, (contexts))
        //   arg[0] = name (string)
        // ---------------------------------------------------------------
        let mut product_name: HashMap<u64, String> = HashMap::new();
        for e in self.file.entities_of_type("PRODUCT") {
            if let Some(name) = e.args.first().and_then(|v| v.as_string()) {
                product_name.insert(e.id, name.to_owned());
            }
        }

        // ---------------------------------------------------------------
        // Step 2: PRODUCT_DEFINITION_FORMATION  →  product
        // PRODUCT_DEFINITION_FORMATION(id, description, product_ref)
        //   arg[2] = product entity ref
        // ---------------------------------------------------------------
        let mut formation_to_product: HashMap<u64, u64> = HashMap::new();
        for e in self.file.entities_of_type("PRODUCT_DEFINITION_FORMATION") {
            if let Ok(prod_id) = e.entity_ref(2) {
                formation_to_product.insert(e.id, prod_id);
            }
        }

        // ---------------------------------------------------------------
        // Step 3: PRODUCT_DEFINITION  →  name (via formation → product)
        // PRODUCT_DEFINITION(id, description, formation_ref, context_ref)
        //   arg[2] = PRODUCT_DEFINITION_FORMATION ref
        // ---------------------------------------------------------------
        let mut pd_name: HashMap<u64, String> = HashMap::new();
        for e in self.file.entities_of_type("PRODUCT_DEFINITION") {
            if let Ok(form_id) = e.entity_ref(2) {
                if let Some(&prod_id) = formation_to_product.get(&form_id) {
                    let name = product_name
                        .get(&prod_id)
                        .cloned()
                        .unwrap_or_else(|| format!("part_{}", e.id));
                    pd_name.insert(e.id, name);
                } else {
                    pd_name.insert(e.id, format!("part_{}", e.id));
                }
            }
        }

        // ---------------------------------------------------------------
        // Step 4: PRODUCT_DEFINITION_SHAPE  →  product_definition
        // PRODUCT_DEFINITION_SHAPE(id, description, product_def_or_relationship)
        //   arg[2] = PRODUCT_DEFINITION ref (or PRODUCT_DEFINITION_RELATIONSHIP)
        // ---------------------------------------------------------------
        let mut pd_shape_to_pd: HashMap<u64, u64> = HashMap::new();
        for e in self.file.entities_of_type("PRODUCT_DEFINITION_SHAPE") {
            if let Ok(pd_id) = e.entity_ref(2) {
                // Only register if the reference points to a PRODUCT_DEFINITION
                if self
                    .file
                    .get(pd_id)
                    .map(|e2| e2.type_name == "PRODUCT_DEFINITION")
                    .unwrap_or(false)
                {
                    pd_shape_to_pd.insert(e.id, pd_id);
                }
            }
        }

        // ---------------------------------------------------------------
        // Step 5: shape representation  →  PRODUCT_DEFINITION
        // SHAPE_DEFINITION_REPRESENTATION(shape_def_prop, shape_rep)
        //   arg[0] = PRODUCT_DEFINITION_SHAPE ref
        //   arg[1] = shape representation ref
        // ---------------------------------------------------------------
        let mut shape_rep_to_pd: HashMap<u64, u64> = HashMap::new();
        let mut pd_to_shape_reps: HashMap<u64, Vec<u64>> = HashMap::new();

        for e in self
            .file
            .entities_of_type("SHAPE_DEFINITION_REPRESENTATION")
        {
            if let (Ok(pds_id), Ok(rep_id)) = (e.entity_ref(0), e.entity_ref(1)) {
                if let Some(&pd_id) = pd_shape_to_pd.get(&pds_id) {
                    shape_rep_to_pd.insert(rep_id, pd_id);
                    pd_to_shape_reps.entry(pd_id).or_default().push(rep_id);
                }
            }
        }

        // ---------------------------------------------------------------
        // Step 6: shape representation  →  MANIFOLD_SOLID_BREP ids
        //
        // ADVANCED_BREP_SHAPE_REPRESENTATION(name, items_list, context)
        //   arg[1] = list of items (MANIFOLD_SOLID_BREP or AXIS2_PLACEMENT_3D refs)
        // SHAPE_REPRESENTATION has the same structure.
        // ---------------------------------------------------------------
        let mut shape_rep_to_solids: HashMap<u64, Vec<u64>> = HashMap::new();

        for type_name in &[
            "ADVANCED_BREP_SHAPE_REPRESENTATION",
            "SHAPE_REPRESENTATION",
            "MANIFOLD_SURFACE_SHAPE_REPRESENTATION",
        ] {
            for e in self.file.entities_of_type(type_name) {
                if let Ok(items) = e.entity_ref_list(1) {
                    let solid_ids: Vec<u64> = items
                        .into_iter()
                        .flat_map(|item_id| crate::reader::body_ids_of_item(self.file, item_id))
                        .collect();
                    if !solid_ids.is_empty() {
                        shape_rep_to_solids.insert(e.id, solid_ids);
                    }
                }
            }
        }

        // ---------------------------------------------------------------
        // Step 6b: follow SHAPE_REPRESENTATION_RELATIONSHIP links.
        //
        // An assembly component's anchored SHAPE_REPRESENTATION carries only
        // placements; its geometry hangs off an
        // ADVANCED_BREP_SHAPE_REPRESENTATION linked by a plain (identity)
        // SHAPE_REPRESENTATION_RELATIONSHIP. Creo, SolidWorks and NX all write
        // component geometry this way, so a walk that stops at the anchored rep
        // sees an assembly of empty parts. Transformed relationships (RRWT) are
        // deliberately excluded here — those are placements of *other*
        // components, and following them would graft a child's geometry onto
        // its parent.
        // ---------------------------------------------------------------
        let mut rep_links: HashMap<u64, Vec<u64>> = HashMap::new();
        for e in self
            .file
            .entities_of_type("SHAPE_REPRESENTATION_RELATIONSHIP")
        {
            if let (Ok(rep1), Ok(rep2)) = (e.entity_ref(2), e.entity_ref(3)) {
                rep_links.entry(rep1).or_default().push(rep2);
                rep_links.entry(rep2).or_default().push(rep1);
            }
        }
        // `entities_of_type` iterates a HashMap; sort so a part's solids come
        // back in the same order on every run.
        for next in rep_links.values_mut() {
            next.sort_unstable();
        }
        let linked_solids = |reps: &[u64]| -> Vec<u64> {
            let mut seen: Vec<u64> = Vec::new();
            let mut queue: Vec<u64> = reps.to_vec();
            let mut solids: Vec<u64> = Vec::new();
            while let Some(rep) = queue.pop() {
                if seen.contains(&rep) {
                    continue;
                }
                seen.push(rep);
                if let Some(found) = shape_rep_to_solids.get(&rep) {
                    for s in found {
                        if !solids.contains(s) {
                            solids.push(*s);
                        }
                    }
                }
                if let Some(next) = rep_links.get(&rep) {
                    queue.extend(next.iter().copied());
                }
            }
            solids
        };

        // ---------------------------------------------------------------
        // Step 7: build StepPart for each PD that has geometry
        //
        // Also build a fallback "all solids in one part" for files with no
        // PRODUCT_DEFINITION hierarchy.
        // ---------------------------------------------------------------
        let has_pd_hierarchy = !pd_name.is_empty();

        let mut parts: Vec<StepPart> = Vec::new();
        let mut pd_to_part_idx: HashMap<u64, usize> = HashMap::new();

        if has_pd_hierarchy {
            // Build one part per PD that has solid geometry
            for (&pd_id, name) in &pd_name {
                let shape_reps = pd_to_shape_reps.get(&pd_id).cloned().unwrap_or_default();
                let solid_ids: Vec<u64> = linked_solids(&shape_reps);

                if solid_ids.is_empty() {
                    // Assembly node (no direct geometry)
                    let idx = parts.len();
                    parts.push(StepPart {
                        id: pd_id.to_string(),
                        name: name.clone(),
                        solids: vec![],
                    });
                    part_solid_ids.push(Vec::new());
                    pd_to_part_idx.insert(pd_id, idx);
                    continue;
                }

                let mut solids = Vec::new();
                if self.geometry {
                    for &solid_id in &solid_ids {
                        if let Ok(s) = read_solid_from_file(self.file, solid_id) {
                            solids.push(s);
                        }
                    }
                }
                part_solid_ids.push(solid_ids);
                let idx = parts.len();
                parts.push(StepPart {
                    id: pd_id.to_string(),
                    name: name.clone(),
                    solids,
                });
                pd_to_part_idx.insert(pd_id, idx);
            }
        } else {
            // No PD hierarchy: one part per MANIFOLD_SOLID_BREP / BREP_WITH_VOIDS
            // (or per shell of a SHELL_BASED_SURFACE_MODEL).
            for e in crate::reader::all_body_ids(self.file)
                .into_iter()
                .filter_map(|id| self.file.get(id))
            {
                let name = e
                    .args
                    .first()
                    .and_then(|v| v.as_string())
                    .unwrap_or("")
                    .to_owned();
                let solids = if self.geometry {
                    match read_solid_from_file(self.file, e.id) {
                        Ok(s) => vec![s],
                        Err(_) => continue,
                    }
                } else {
                    Vec::new()
                };
                let idx = parts.len();
                parts.push(StepPart {
                    id: e.id.to_string(),
                    name: if name.is_empty() {
                        format!("solid_{}", e.id)
                    } else {
                        name
                    },
                    solids,
                });
                part_solid_ids.push(vec![e.id]);
                // Store e.id as "pd_id" even though it's actually a MANIFOLD_SOLID_BREP id,
                // so we can look it up later.
                pd_to_part_idx.insert(e.id, idx);
            }
        }

        if parts.is_empty() {
            return Err(StepError::NoSolids);
        }

        // ---------------------------------------------------------------
        // Step 8: resolve placements by occurrence. A representation
        // pair identifies the parts, not a particular copy of the child.
        let scale = crate::reader::length_unit_mm(self.file);
        let mut by_usage = HashMap::new();
        let mut assigned = HashSet::new();
        for ctx in self
            .file
            .entities_of_type("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION")
        {
            let (Ok(link), Ok(shape)) = (ctx.entity_ref(0), ctx.entity_ref(1)) else {
                continue;
            };
            let Some(shape) = self.file.get(shape) else {
                continue;
            };
            if shape.type_name == "PRODUCT_DEFINITION_SHAPE" {
                if let Ok(usage) = shape.entity_ref(2) {
                    by_usage.insert(usage, link);
                    assigned.insert(link);
                }
            }
        }
        let mut links = HashMap::new();
        let mut unassigned: HashMap<(u64, u64), Vec<u64>> = HashMap::new();
        let rrwt = "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION";
        for rel in self
            .file
            .entities_of_type(rrwt)
            .into_iter()
            .chain(self.file.entities_of_type("REPRESENTATION_RELATIONSHIP"))
        {
            let (Ok(a), Ok(b)) = (rel.entity_ref(2), rel.entity_ref(3)) else {
                continue;
            };
            // A complex entity stores the transform in a typed component.
            let xf = if rel.type_name == rrwt {
                rel.entity_ref(4).ok()
            } else {
                rel.args.iter().find_map(|arg| match arg {
                    solidgrad_step_parser::StepValue::Typed { type_name, args } if type_name == rrwt => {
                        args.iter().find_map(|item| match item {
                            solidgrad_step_parser::StepValue::EntityRef(id) => Some(*id),
                            _ => None,
                        })
                    }
                    _ => None,
                })
            };
            let Some(xf) = xf.and_then(|id| self.file.get(id)) else {
                continue;
            };
            if xf.type_name != "ITEM_DEFINED_TRANSFORMATION" {
                continue;
            }
            let (Ok(u), Ok(v)) = (xf.entity_ref(2), xf.entity_ref(3)) else {
                continue;
            };
            links.insert(
                rel.id,
                PlacementLink {
                    reps: [a, b],
                    items: [u, v],
                },
            );
            if !assigned.contains(&rel.id) {
                if let (Some(&pa), Some(&pb)) = (shape_rep_to_pd.get(&a), shape_rep_to_pd.get(&b)) {
                    unassigned
                        .entry((pa.min(pb), pa.max(pb)))
                        .or_default()
                        .push(rel.id);
                }
            }
        }
        // Legacy files can omit context links. Pair those relationships
        // and usages by entity number, independent of map iteration order.
        for ids in unassigned.values_mut() {
            ids.sort_unstable_by(|a, b| b.cmp(a));
        }
        let mut instances = Vec::new();
        if has_pd_hierarchy {
            let mut usages: Vec<_> = self.file.entities_of_type("NEXT_ASSEMBLY_USAGE_OCCURRENCE");
            usages.sort_unstable_by_key(|e| e.id);
            for e in usages {
                let nauo_name = e
                    .args
                    .get(1)
                    .and_then(|v| v.as_string())
                    .unwrap_or("")
                    .to_owned();
                let parent_pd = match e.entity_ref(3) {
                    Ok(id) => id,
                    Err(_) => continue,
                };
                let child_pd = match e.entity_ref(4) {
                    Ok(id) => id,
                    Err(_) => continue,
                };

                let parent_part_id = pd_to_part_idx
                    .get(&parent_pd)
                    .map(|&idx| parts[idx].id.clone());
                let child_part_id = match pd_to_part_idx.get(&child_pd) {
                    Some(&idx) => parts[idx].id.clone(),
                    None => continue, // child has no geometry
                };

                let pair = (parent_pd.min(child_pd), parent_pd.max(child_pd));
                let link = by_usage
                    .get(&e.id)
                    .copied()
                    .or_else(|| unassigned.get_mut(&pair)?.pop());
                let transform = link
                    .and_then(|id| links.get(&id))
                    .and_then(|rel| {
                        rel.resolve(
                            self.file,
                            pd_to_shape_reps.get(&parent_pd)?,
                            pd_to_shape_reps.get(&child_pd)?,
                            scale,
                        )
                    })
                    .unwrap_or_default();

                let instance_id = format!("{}", e.id);
                instances.push(StepInstance {
                    id: instance_id,
                    name: nauo_name,
                    part_id: child_part_id,
                    parent_id: parent_part_id,
                    transform,
                });
            }
        }

        // If no NAUOs found (flat file or pure-geometry STEP), create root instances
        if instances.is_empty() {
            let mut roots = vec![StepPlacement::default(); parts.len()];
            for (pd, reps) in &pd_to_shape_reps {
                if let Some(&idx) = pd_to_part_idx.get(pd) {
                    roots[idx] =
                        standalone_placement(self.file, reps, &shape_rep_to_solids, scale)?;
                }
            }
            for (i, (part, transform)) in parts.iter().zip(roots).enumerate() {
                instances.push(StepInstance {
                    id: format!("inst_{i}"),
                    name: part.name.clone(),
                    part_id: part.id.clone(),
                    parent_id: None,
                    transform,
                });
            }
        }

        Ok((StepAssembly { parts, instances }, part_solid_ids))
    }
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;

    /// Minimal STEP assembly: two boxes, one as parent, one as child
    /// placed 20 mm along X.
    const ASSEMBLY_STEP: &str = r#"ISO-10303-21;
HEADER;
FILE_DESCRIPTION(('Assembly test'), '2;1');
FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));
ENDSEC;
DATA;

/* ---- Products ---- */
#1 = PRODUCT('Parent', 'P1', '', (#10));
#2 = PRODUCT('Child', 'P2', '', (#10));
#10 = PRODUCT_CONTEXT('', #11, 'mechanical');
#11 = APPLICATION_CONTEXT('core data for automotive mechanical design processes');

#20 = PRODUCT_DEFINITION_FORMATION('', '', #1);
#21 = PRODUCT_DEFINITION_FORMATION('', '', #2);

#30 = PRODUCT_DEFINITION_CONTEXT('', #11, 'design');
#31 = PRODUCT_DEFINITION('', '', #20, #30);
#32 = PRODUCT_DEFINITION('', '', #21, #30);

/* ---- Shape associations ---- */
#40 = PRODUCT_DEFINITION_SHAPE('', '', #31);
#41 = PRODUCT_DEFINITION_SHAPE('', '', #32);

/* ---- Geometry for child part (a 10mm box) ---- */
#100 = CARTESIAN_POINT('', (0.0, 0.0, 0.0));
#101 = CARTESIAN_POINT('', (10.0, 0.0, 0.0));
#102 = CARTESIAN_POINT('', (10.0, 10.0, 0.0));
#103 = CARTESIAN_POINT('', (0.0, 10.0, 0.0));
#104 = CARTESIAN_POINT('', (0.0, 0.0, 10.0));
#105 = CARTESIAN_POINT('', (10.0, 0.0, 10.0));
#106 = CARTESIAN_POINT('', (10.0, 10.0, 10.0));
#107 = CARTESIAN_POINT('', (0.0, 10.0, 10.0));
#110 = VERTEX_POINT('', #100);
#111 = VERTEX_POINT('', #101);
#112 = VERTEX_POINT('', #102);
#113 = VERTEX_POINT('', #103);
#114 = VERTEX_POINT('', #104);
#115 = VERTEX_POINT('', #105);
#116 = VERTEX_POINT('', #106);
#117 = VERTEX_POINT('', #107);
#120 = DIRECTION('', (0.0, 0.0, 1.0));
#121 = DIRECTION('', (1.0, 0.0, 0.0));
#122 = DIRECTION('', (0.0, 0.0, -1.0));
#123 = DIRECTION('', (0.0, 1.0, 0.0));
#124 = DIRECTION('', (0.0, -1.0, 0.0));
#125 = DIRECTION('', (-1.0, 0.0, 0.0));
#130 = AXIS2_PLACEMENT_3D('', #100, #122, #121);
#131 = AXIS2_PLACEMENT_3D('', #104, #120, #121);
#132 = AXIS2_PLACEMENT_3D('', #100, #124, #121);
#133 = AXIS2_PLACEMENT_3D('', #103, #123, #121);
#134 = AXIS2_PLACEMENT_3D('', #100, #125, #123);
#135 = AXIS2_PLACEMENT_3D('', #101, #121, #123);
#140 = PLANE('', #130);
#141 = PLANE('', #131);
#142 = PLANE('', #132);
#143 = PLANE('', #133);
#144 = PLANE('', #134);
#145 = PLANE('', #135);
#150 = DIRECTION('', (1.0, 0.0, 0.0));
#151 = DIRECTION('', (0.0, 1.0, 0.0));
#152 = DIRECTION('', (0.0, 0.0, 1.0));
#153 = DIRECTION('', (-1.0, 0.0, 0.0));
#154 = DIRECTION('', (0.0, -1.0, 0.0));
#155 = DIRECTION('', (0.0, 0.0, -1.0));
#160 = VECTOR('', #150, 10.0);
#161 = VECTOR('', #151, 10.0);
#162 = VECTOR('', #152, 10.0);
#163 = VECTOR('', #153, 10.0);
#164 = VECTOR('', #154, 10.0);
#165 = VECTOR('', #155, 10.0);
#170 = LINE('', #100, #160);
#171 = LINE('', #101, #161);
#172 = LINE('', #102, #163);
#173 = LINE('', #103, #164);
#174 = LINE('', #100, #161);
#175 = LINE('', #104, #160);
#176 = LINE('', #105, #161);
#177 = LINE('', #106, #163);
#178 = LINE('', #107, #164);
#179 = LINE('', #100, #162);
#180 = LINE('', #101, #162);
#181 = LINE('', #102, #162);
#182 = LINE('', #103, #162);
#190 = EDGE_CURVE('', #110, #111, #170, .T.);
#191 = EDGE_CURVE('', #111, #112, #171, .T.);
#192 = EDGE_CURVE('', #112, #113, #172, .T.);
#193 = EDGE_CURVE('', #113, #110, #173, .T.);
#194 = EDGE_CURVE('', #114, #115, #175, .T.);
#195 = EDGE_CURVE('', #115, #116, #176, .T.);
#196 = EDGE_CURVE('', #116, #117, #177, .T.);
#197 = EDGE_CURVE('', #117, #114, #178, .T.);
#198 = EDGE_CURVE('', #110, #114, #179, .T.);
#199 = EDGE_CURVE('', #111, #115, #180, .T.);
#200 = EDGE_CURVE('', #112, #116, #181, .T.);
#201 = EDGE_CURVE('', #113, #117, #182, .T.);
#210 = ORIENTED_EDGE('', *, *, #190, .F.);
#211 = ORIENTED_EDGE('', *, *, #193, .F.);
#212 = ORIENTED_EDGE('', *, *, #192, .F.);
#213 = ORIENTED_EDGE('', *, *, #191, .F.);
#214 = ORIENTED_EDGE('', *, *, #194, .T.);
#215 = ORIENTED_EDGE('', *, *, #195, .T.);
#216 = ORIENTED_EDGE('', *, *, #196, .T.);
#217 = ORIENTED_EDGE('', *, *, #197, .T.);
#220 = ORIENTED_EDGE('', *, *, #190, .T.);
#221 = ORIENTED_EDGE('', *, *, #199, .T.);
#222 = ORIENTED_EDGE('', *, *, #194, .F.);
#223 = ORIENTED_EDGE('', *, *, #198, .F.);
#224 = ORIENTED_EDGE('', *, *, #192, .T.);
#225 = ORIENTED_EDGE('', *, *, #201, .T.);
#226 = ORIENTED_EDGE('', *, *, #196, .F.);
#227 = ORIENTED_EDGE('', *, *, #200, .F.);
#228 = ORIENTED_EDGE('', *, *, #193, .T.);
#229 = ORIENTED_EDGE('', *, *, #198, .T.);
#230 = ORIENTED_EDGE('', *, *, #197, .F.);
#231 = ORIENTED_EDGE('', *, *, #201, .F.);
#232 = ORIENTED_EDGE('', *, *, #191, .T.);
#233 = ORIENTED_EDGE('', *, *, #200, .T.);
#234 = ORIENTED_EDGE('', *, *, #195, .F.);
#235 = ORIENTED_EDGE('', *, *, #199, .F.);
#240 = EDGE_LOOP('', (#210, #211, #212, #213));
#241 = EDGE_LOOP('', (#214, #215, #216, #217));
#242 = EDGE_LOOP('', (#220, #221, #222, #223));
#243 = EDGE_LOOP('', (#224, #225, #226, #227));
#244 = EDGE_LOOP('', (#228, #229, #230, #231));
#245 = EDGE_LOOP('', (#232, #233, #234, #235));
#250 = FACE_OUTER_BOUND('', #240, .T.);
#251 = FACE_OUTER_BOUND('', #241, .T.);
#252 = FACE_OUTER_BOUND('', #242, .T.);
#253 = FACE_OUTER_BOUND('', #243, .T.);
#254 = FACE_OUTER_BOUND('', #244, .T.);
#255 = FACE_OUTER_BOUND('', #245, .T.);
#260 = ADVANCED_FACE('', (#250), #140, .T.);
#261 = ADVANCED_FACE('', (#251), #141, .T.);
#262 = ADVANCED_FACE('', (#252), #142, .T.);
#263 = ADVANCED_FACE('', (#253), #143, .T.);
#264 = ADVANCED_FACE('', (#254), #144, .T.);
#265 = ADVANCED_FACE('', (#255), #145, .T.);
#270 = CLOSED_SHELL('', (#260, #261, #262, #263, #264, #265));
#280 = MANIFOLD_SOLID_BREP('ChildBox', #270);

/* ---- Shape representation for child ---- */
#290 = GEOMETRIC_REPRESENTATION_CONTEXT(3);
#291 = ADVANCED_BREP_SHAPE_REPRESENTATION('', (#280), #290);
#292 = SHAPE_DEFINITION_REPRESENTATION(#41, #291);

/* ---- Shape representation for parent (empty — assembly node) ---- */
#293 = ADVANCED_BREP_SHAPE_REPRESENTATION('', (), #290);
#294 = SHAPE_DEFINITION_REPRESENTATION(#40, #293);

/* ---- Transform: child placed at (20, 0, 0) ---- */
#300 = CARTESIAN_POINT('', (20.0, 0.0, 0.0));
#301 = DIRECTION('', (0.0, 0.0, 1.0));
#302 = DIRECTION('', (1.0, 0.0, 0.0));
#303 = AXIS2_PLACEMENT_3D('', #300, #301, #302);
#304 = CARTESIAN_POINT('', (0.0, 0.0, 0.0));
#305 = DIRECTION('', (0.0, 0.0, 1.0));
#306 = DIRECTION('', (1.0, 0.0, 0.0));
#307 = AXIS2_PLACEMENT_3D('', #304, #305, #306);
#310 = ITEM_DEFINED_TRANSFORMATION('', '', #303, #307);

/* ---- RRWT ---- */
#320 = REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION('', '', #293, #291, #310);

/* ---- NAUO ---- */
#330 = NEXT_ASSEMBLY_USAGE_OCCURRENCE('U1', 'child_instance', '', #31, #32, $);

ENDSEC;
END-ISO-10303-21;
"#;

    fn standalone(items: &str) -> String {
        ASSEMBLY_STEP
            .split("/* ---- RRWT")
            .next()
            .unwrap()
            .replace("(#280), #290", &format!("({items}), #290"))
            .replace(
                "#293 = ADVANCED_BREP_SHAPE_REPRESENTATION('', (), #290);",
                "",
            )
            .replace("#294 = SHAPE_DEFINITION_REPRESENTATION(#40, #293);", "")
            + "ENDSEC;\nEND-ISO-10303-21;\n"
    }

    #[test]
    fn standalone_axis_places_local_solid_once_in_mm() {
        let step = standalone("#280, #303")
            .replace(
                "#302 = DIRECTION('', (1.0, 0.0, 0.0));",
                "#302 = DIRECTION('', (0., 1., 1.));",
            )
            .replace(
                "ENDSEC;\nEND-ISO",
                "#501 = ( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT($,.METRE.) );\nENDSEC;\nEND-ISO",
            );
        let read = crate::read_step_from_buffer_with_report(step.as_bytes()).unwrap();
        assert_eq!(read.occurrences.len(), 1);
        let occ = &read.occurrences[0];
        assert_eq!(occ.solid_id, read.report.solids[0].solid_id);
        assert_eq!(
            occ.transform,
            [
                [0., -1., 0., 20000.],
                [1., 0., 0., 0.],
                [0., 0., 1., 0.],
                [0., 0., 0., 1.],
            ]
        );
        let vertices = &read.solids[0].topology.vertices;
        assert!(vertices.values().any(|v| v.point.x == 0.));
        assert!(vertices.values().any(|v| v.point.x == 10000.));
        let asm = read_step_assembly_from_buffer(step.as_bytes()).unwrap();
        // The fixture retains an empty parent product. Root instances
        // follow hash-map iteration order, so select the product with the box.
        let placed = asm.instances.iter().find(|i| i.part_id == "32").unwrap();
        assert_eq!(placement_matrix(&placed.transform), occ.transform);
    }

    #[test]
    fn flat_import_refuses_to_discard_root_or_assembly_pose() {
        for step in [standalone("#303, #280"), ASSEMBLY_STEP.to_owned()] {
            let err = crate::read_step_from_buffer(step.as_bytes()).unwrap_err();
            assert!(err.to_string().contains("ReadResult.occurrences"), "{err}");
        }
        let step = standalone("#307, #280");
        assert_eq!(
            crate::read_step_from_buffer(step.as_bytes()).unwrap().len(),
            1
        );
    }

    #[test]
    fn invalid_or_competing_standalone_frames_do_not_fall_back_to_identity() {
        let invalid = standalone("#303, #280").replace("#300, #301, #302", "#300, #301, #301");
        let conflict = standalone("#303, #280, #307").replace(
            "#304 = CARTESIAN_POINT('', (0.0,",
            "#304 = CARTESIAN_POINT('', (-10.0,",
        );
        for step in [invalid, conflict] {
            assert!(crate::read_step_from_buffer_with_report(step.as_bytes()).is_err());
            assert!(read_step_assembly_from_buffer(step.as_bytes()).is_err());
        }
    }

    #[test]
    fn test_read_assembly_basic() {
        let asm = read_step_assembly_from_buffer(ASSEMBLY_STEP.as_bytes()).unwrap();
        // Two product definitions → two parts
        assert_eq!(asm.parts.len(), 2);

        // One of the parts is the child with geometry
        let child = asm.parts.iter().find(|p| !p.solids.is_empty()).unwrap();
        assert_eq!(child.solids.len(), 1);
        assert_eq!(child.solids[0].topology.faces.len(), 6);

        // One instance
        assert_eq!(asm.instances.len(), 1);
        let inst = &asm.instances[0];
        assert!(inst.parent_id.is_some());
        // Transform: placed 20 mm along X
        assert!((inst.transform.origin[0] - 20.0).abs() < 1e-6);
        assert!(inst.transform.origin[1].abs() < 1e-6);
        assert!(inst.transform.origin[2].abs() < 1e-6);
    }

    #[test]
    fn occurrences_place_each_instance_in_world() {
        let file = Parser::parse(ASSEMBLY_STEP.as_bytes()).unwrap();
        let occ = solid_occurrences(&file).unwrap();
        assert_eq!(occ.len(), 1);
        assert_eq!(occ[0].solid_id, 280);
        assert_eq!(occ[0].part_name, "Child");
        assert_eq!(occ[0].instance_name, "child_instance");
        assert!((occ[0].transform[0][3] - 20.0).abs() < 1e-9);

        // A second placement of the same child (30 mm along Y, turned 90°
        // about Z) is a second occurrence of the SAME solid.
        let extra = "#400 = CARTESIAN_POINT('', (0.0, 30.0, 0.0));\n\
#401 = DIRECTION('', (0.0, 0.0, 1.0));\n\
#402 = DIRECTION('', (0.0, 1.0, 0.0));\n\
#403 = AXIS2_PLACEMENT_3D('', #400, #401, #402);\n\
#410 = ITEM_DEFINED_TRANSFORMATION('', '', #403, #307);\n\
#411 = SHAPE_REPRESENTATION('', (#403), #290);\n\
#420 = REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION('', '', #293, #291, #410);\n\
#430 = NEXT_ASSEMBLY_USAGE_OCCURRENCE('U2', 'second', '', #31, #32, $);\n";
        let two = ASSEMBLY_STEP.replace("ENDSEC;\nEND-ISO", &format!("{extra}ENDSEC;\nEND-ISO"));
        let file = Parser::parse(two.as_bytes()).unwrap();
        let occ = solid_occurrences(&file).unwrap();
        assert_eq!(occ.len(), 2, "{occ:?}");
        assert!(occ.iter().all(|o| o.solid_id == 280));
        let names: Vec<&str> = occ.iter().map(|o| o.instance_name.as_str()).collect();
        assert!(names.contains(&"child_instance") && names.contains(&"second"));
        assert_eq!(occ[0].transform[0][3], 20.);
        assert_eq!(occ[1].transform[1][3], 30.);
        assert_eq!(occ[1].transform[1][0], 1.);

        // Explicit context links override relationship entity order.
        let mapped = two.replace(
            "ENDSEC;\nEND-ISO",
            r#"
#501 = PRODUCT_DEFINITION_SHAPE('','',#330);
#502 = PRODUCT_DEFINITION_SHAPE('','',#430);
#503 = CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#420,#501);
#504 = CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#320,#502);
ENDSEC;
END-ISO"#,
        );
        let occ = solid_occurrences(&Parser::parse(mapped.as_bytes()).unwrap()).unwrap();
        assert_eq!(occ[0].instance_name, "child_instance");
        assert_eq!(occ[0].transform[1][3], 30.);
        assert_eq!(occ[1].transform[0][3], 20.);
    }

    #[test]
    fn child_first_relationship_uses_both_frames_and_scales_once() {
        let text = ASSEMBLY_STEP
            .replace(
                "#304 = CARTESIAN_POINT('', (0.0, 0.0, 0.0))",
                "#304 = CARTESIAN_POINT('', (2.,-3.,5.))",
            )
            .replace(
                "#305 = DIRECTION('', (0.0, 0.0, 1.0))",
                "#305 = DIRECTION('', (1.,0.,0.))",
            )
            .replace(
                "#306 = DIRECTION('', (1.0, 0.0, 0.0))",
                "#306 = DIRECTION('', (0.,0.,-1.))",
            )
            .replace("#303, #307", "#307, #303")
            .replace(
                "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION('', '', #293, #291, #310);",
                r#"( REPRESENTATION_RELATIONSHIP('','',#291,#293)
                REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#310)
                SHAPE_REPRESENTATION_RELATIONSHIP() );
#501 = ( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT($,.METRE.) );"#,
            );
        let asm = read_step_assembly_from_buffer(text.as_bytes()).unwrap();
        let p = &asm.instances[0].transform;
        assert_eq!(p.origin, [5000., 3000., 18000.]);
        assert_eq!(p.x_axis, [0., 0., 1.]);
        assert_eq!(p.z_axis, [-1., 0., 0.]);
        let occ = solid_occurrences(&Parser::parse(text.as_bytes()).unwrap()).unwrap();
        assert_eq!(occ[0].transform[2][3], 18000.);
        assert_eq!(occ[0].transform[0][2], -1.);
    }

    #[test]
    fn test_read_flat_step_as_assembly() {
        // A plain flat STEP file (no PD hierarchy) should be read as an assembly
        // with one root instance per solid.
        let step = r#"ISO-10303-21;
HEADER;
FILE_DESCRIPTION((''), '2;1');
ENDSEC;
DATA;
#1 = CARTESIAN_POINT('', (0.0, 0.0, 0.0));
#2 = CARTESIAN_POINT('', (5.0, 0.0, 0.0));
#3 = CARTESIAN_POINT('', (5.0, 5.0, 0.0));
#4 = CARTESIAN_POINT('', (0.0, 5.0, 0.0));
#5 = CARTESIAN_POINT('', (0.0, 0.0, 5.0));
#6 = CARTESIAN_POINT('', (5.0, 0.0, 5.0));
#7 = CARTESIAN_POINT('', (5.0, 5.0, 5.0));
#8 = CARTESIAN_POINT('', (0.0, 5.0, 5.0));
#11 = VERTEX_POINT('', #1);
#12 = VERTEX_POINT('', #2);
#13 = VERTEX_POINT('', #3);
#14 = VERTEX_POINT('', #4);
#15 = VERTEX_POINT('', #5);
#16 = VERTEX_POINT('', #6);
#17 = VERTEX_POINT('', #7);
#18 = VERTEX_POINT('', #8);
#20 = DIRECTION('', (0.0, 0.0, 1.0));
#21 = DIRECTION('', (1.0, 0.0, 0.0));
#22 = DIRECTION('', (0.0, 0.0, -1.0));
#23 = DIRECTION('', (0.0, 1.0, 0.0));
#24 = DIRECTION('', (0.0, -1.0, 0.0));
#25 = DIRECTION('', (-1.0, 0.0, 0.0));
#30 = AXIS2_PLACEMENT_3D('', #1, #22, #21);
#31 = AXIS2_PLACEMENT_3D('', #5, #20, #21);
#32 = AXIS2_PLACEMENT_3D('', #1, #24, #21);
#33 = AXIS2_PLACEMENT_3D('', #4, #23, #21);
#34 = AXIS2_PLACEMENT_3D('', #1, #25, #23);
#35 = AXIS2_PLACEMENT_3D('', #2, #21, #23);
#40 = PLANE('', #30);
#41 = PLANE('', #31);
#42 = PLANE('', #32);
#43 = PLANE('', #33);
#44 = PLANE('', #34);
#45 = PLANE('', #35);
#50 = DIRECTION('', (1.0, 0.0, 0.0));
#51 = DIRECTION('', (0.0, 1.0, 0.0));
#52 = DIRECTION('', (0.0, 0.0, 1.0));
#53 = DIRECTION('', (-1.0, 0.0, 0.0));
#54 = DIRECTION('', (0.0, -1.0, 0.0));
#55 = DIRECTION('', (0.0, 0.0, -1.0));
#60 = VECTOR('', #50, 5.0);
#61 = VECTOR('', #51, 5.0);
#62 = VECTOR('', #52, 5.0);
#63 = VECTOR('', #53, 5.0);
#64 = VECTOR('', #54, 5.0);
#65 = VECTOR('', #55, 5.0);
#70 = LINE('', #1, #60);
#71 = LINE('', #2, #61);
#72 = LINE('', #3, #63);
#73 = LINE('', #4, #64);
#74 = LINE('', #1, #61);
#75 = LINE('', #5, #60);
#76 = LINE('', #6, #61);
#77 = LINE('', #7, #63);
#78 = LINE('', #8, #64);
#79 = LINE('', #1, #62);
#80 = LINE('', #2, #62);
#81 = LINE('', #3, #62);
#82 = LINE('', #4, #62);
#100 = EDGE_CURVE('', #11, #12, #70, .T.);
#101 = EDGE_CURVE('', #12, #13, #71, .T.);
#102 = EDGE_CURVE('', #13, #14, #72, .T.);
#103 = EDGE_CURVE('', #14, #11, #73, .T.);
#104 = EDGE_CURVE('', #15, #16, #75, .T.);
#105 = EDGE_CURVE('', #16, #17, #76, .T.);
#106 = EDGE_CURVE('', #17, #18, #77, .T.);
#107 = EDGE_CURVE('', #18, #15, #78, .T.);
#108 = EDGE_CURVE('', #11, #15, #79, .T.);
#109 = EDGE_CURVE('', #12, #16, #80, .T.);
#110 = EDGE_CURVE('', #13, #17, #81, .T.);
#111 = EDGE_CURVE('', #14, #18, #82, .T.);
#120 = ORIENTED_EDGE('', *, *, #100, .F.);
#121 = ORIENTED_EDGE('', *, *, #103, .F.);
#122 = ORIENTED_EDGE('', *, *, #102, .F.);
#123 = ORIENTED_EDGE('', *, *, #101, .F.);
#124 = ORIENTED_EDGE('', *, *, #104, .T.);
#125 = ORIENTED_EDGE('', *, *, #105, .T.);
#126 = ORIENTED_EDGE('', *, *, #106, .T.);
#127 = ORIENTED_EDGE('', *, *, #107, .T.);
#130 = ORIENTED_EDGE('', *, *, #100, .T.);
#131 = ORIENTED_EDGE('', *, *, #109, .T.);
#132 = ORIENTED_EDGE('', *, *, #104, .F.);
#133 = ORIENTED_EDGE('', *, *, #108, .F.);
#134 = ORIENTED_EDGE('', *, *, #102, .T.);
#135 = ORIENTED_EDGE('', *, *, #111, .T.);
#136 = ORIENTED_EDGE('', *, *, #106, .F.);
#137 = ORIENTED_EDGE('', *, *, #110, .F.);
#138 = ORIENTED_EDGE('', *, *, #103, .T.);
#139 = ORIENTED_EDGE('', *, *, #108, .T.);
#140 = ORIENTED_EDGE('', *, *, #107, .F.);
#141 = ORIENTED_EDGE('', *, *, #111, .F.);
#142 = ORIENTED_EDGE('', *, *, #101, .T.);
#143 = ORIENTED_EDGE('', *, *, #110, .T.);
#144 = ORIENTED_EDGE('', *, *, #105, .F.);
#145 = ORIENTED_EDGE('', *, *, #109, .F.);
#150 = EDGE_LOOP('', (#120, #121, #122, #123));
#151 = EDGE_LOOP('', (#124, #125, #126, #127));
#152 = EDGE_LOOP('', (#130, #131, #132, #133));
#153 = EDGE_LOOP('', (#134, #135, #136, #137));
#154 = EDGE_LOOP('', (#138, #139, #140, #141));
#155 = EDGE_LOOP('', (#142, #143, #144, #145));
#160 = FACE_OUTER_BOUND('', #150, .T.);
#161 = FACE_OUTER_BOUND('', #151, .T.);
#162 = FACE_OUTER_BOUND('', #152, .T.);
#163 = FACE_OUTER_BOUND('', #153, .T.);
#164 = FACE_OUTER_BOUND('', #154, .T.);
#165 = FACE_OUTER_BOUND('', #155, .T.);
#170 = ADVANCED_FACE('', (#160), #40, .T.);
#171 = ADVANCED_FACE('', (#161), #41, .T.);
#172 = ADVANCED_FACE('', (#162), #42, .T.);
#173 = ADVANCED_FACE('', (#163), #43, .T.);
#174 = ADVANCED_FACE('', (#164), #44, .T.);
#175 = ADVANCED_FACE('', (#165), #45, .T.);
#180 = CLOSED_SHELL('', (#170, #171, #172, #173, #174, #175));
#190 = MANIFOLD_SOLID_BREP('Box', #180);
ENDSEC;
END-ISO-10303-21;
"#;
        let asm = read_step_assembly_from_buffer(step.as_bytes()).unwrap();
        assert_eq!(asm.parts.len(), 1);
        assert_eq!(asm.parts[0].solids.len(), 1);
        assert_eq!(asm.instances.len(), 1);
        assert!(asm.instances[0].parent_id.is_none());
    }
}
