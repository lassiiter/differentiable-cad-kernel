# 0003. Separate the solid value and construction identity from feature code

**Accepted for A2.** A constructor and an importer can produce the same
kind of editable solid. Naming, tessellation, STEP and the derivative
engine all consume it. The [through-cut study](../benchmarks/shared-tool-history.md)
also demonstrated a second shared requirement. The Boolean producer
and the graph evaluator both need to distinguish execution, arena and
local face key when following a construction record.

## Dependency direction

[solidgrad-brep](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-brep/src/lib.rs) owns the
`BRepSolid` definition. It depends directly on geometry and topology,
both of which depend on math. Primitives re-export the identical type.
The three fields remain public. Importing a STEP file or evaluating a
value-only graph does not require allocating a construction record.

Sketch, sweep, naming and shell now depend directly on the shared
representation. Naming and shell still construct primitives in tests.
Shell also has an indirect dependency through tessellation. Other
consumers use constructors or helpers such as torus bands and drilled
quarter circles. The previous import path continues to work for them.

## Which identity to use

| Question | Evidence |
| --- | --- |
| Which face in this operation? | A [scoped face reference](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-brep/src/identity.rs) combines an opaque build ID, producer-defined arena and local face key. |
| Which operation produced that operand? | The [evaluated graph](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/program/history.rs) binds a verified source to an input node of this build. |
| Which face did the user select across edits? | A persistent name or an explicit geometric hint resolved on the new solid. |
| Did construction preserve the representation? | The Boolean report and the solid's inherited degradation records. |
| Is a requested derivative valid? | Check the branch, motion and conditioning for that observation. Construction identity alone cannot answer this. |

A `BuildScope` issues references for one execution. Only the producer
holds the scope. References can be copied after it goes away. The process
counter refuses exhaustion and the IDs are never serialized with a program.
Use a copyable enum for the arena. Each producer can define its own enum.
The original Boolean `FaceRef` is a type alias specialized to `Space`.
The [Boolean crate](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-booleans/src/history.rs)
keeps fragment selection, split order, circle constraints, sewing maps,
and grid and seam witnesses. They describe this feature's construction.

A [recorded build](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/program/history.rs)
retains the solids and a separate table of optional difference histories.
`into_solids()` drops the records and moves the existing values out.
A successful value can still have an explicit history refusal.

## Topology fields still in use

The [topology](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-topo/src/lib.rs) still carries 21
feature fields beyond its seven entity arenas. Retain all of them in A2.
The following groups identify migration dependencies, including indirect
reads through `drill_pairs`, `crossing_drills`, `bore_finishes` and
`follows_rounded_stock`. The list includes writers and tests under each
crate's `src`. The inventory counts source uses only.

| Fields | Crates with uses outside topology |
| --- | --- |
| `trim_stations` | Booleans, facade, core, diff, tessellate |
| `transverse_drill`, `second_drill`, `additional_drills`, `shallow_drill`, `fixed_blind` | Booleans, core, diff, STEP, tessellate |
| `trimmed_patch` | Booleans, core, diff, tessellate |
| `split_arc_opening`, `arc_clip`, `arc_endpoint_contact` | Booleans, facade, core, diff, STEP, tessellate |
| `partial_turn` | Booleans, facade, core, diff, sketch, tessellate |
| `material_rims` | Facade, core, diff, primitives, tessellate |
| `rounded_box`, `rounded_bore`, `additional_rounded_bores`, `plate_segments` | Booleans, core, diff, fillet, tessellate |
| `bore_finish`, `prior_bore_finish`, `earlier_bore_finishes`, `exterior_blend`, `drilled_chain` | Booleans, core, diff, fillet, primitives, tessellate |

Repeat the inventory with `rg -n '\.(rounded_bore|additional_rounded_bores|follows_rounded_stock)\b' crates/*/src`
for the bore family and substitute the other fields and helpers for each
group. Before removing a field, migrate its consumers and repeat selection,
mesh and STEP tests with history discarded. Ordinary consumers must keep
working when a producer has no record.
