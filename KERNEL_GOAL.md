# Build a world-class, natively differentiable CAD kernel

Develop **SolidGrad** into a production-quality, general-purpose CAD kernel that matches
or exceeds leading alternatives in geometric correctness, modeling capability,
robustness and performance. Preserve native differentiability as a first-class
architectural property throughout the modeling pipeline.

This is a long-running engineering and research goal. When asked to pursue it,
begin with a verified baseline and move directly into implementation. Continue
across milestones while meaningful, authorized work remains.

**Establish the [shared differentiation architecture](#architecture-milestone)
on existing operations first.** Pause feature expansion until the acceptance checks
below pass. Continue fixing correctness regressions and blockers encountered
during migration. Keep the working kernel usable at each step.

## 1. Mission and scope

A user should be able to construct a complex parametric solid, fit its dimensions
with gradients, edit a feature, rebuild reliably and export the accepted geometry.
Support inverse CAD reconstruction, simulation and manufacturing workflows.
Validate each claimed use against its actual requirements.

- Build precise, editable boundary representations (B-reps) with consistent
  topology, stable feature identity and actionable errors.
- Evaluate challenging operations reliably across scales, near degeneracies
  and through long sequences of parameter changes.
- Compute accurate derivatives of geometry and physical properties. Make
  repeated optimization practical on complex models with many parameters.
- Preserve geometry, units, placement, feature intent and physical properties
  through supported exports. Verify the result in independent consumers.

Work primarily in [lassiiter/solidgrad](https://github.com/lassiiter/solidgrad).
Use [inverse-differentiable-renderer](https://github.com/lassiiter/inverse-differentiable-renderer)
as a downstream integration target. Its `CadAssembly` is a separate implementation.
Identify the CAD backend and gradient method in each experiment. Keep unrelated
renderer work out of this effort. Follow the single-photo evaluation rules in
[AGENTS.md](AGENTS.md) for reconstruction experiments.

### IDR integration

Treat [IDR](https://github.com/lassiiter/inverse-differentiable-renderer/blob/main/IDR_GOAL.md)
as the primary downstream integration partner. IDR owns the live single-photo
experiment, proposal policy, scoring and choice of kernel version. SolidGrad
owns the general modeling capabilities and their Python interface. Keep image
processing, agent prompts, losses and dataset heuristics in IDR. Preserve the
general target matrix and independent correctness criteria.

At each verified milestone, check the
[IDR checkpoint](https://github.com/lassiiter/inverse-differentiable-renderer/blob/main/docs/architecture/idr-continuation.md)
for new minimal reproducers. In the kernel checkpoint, track the IDR case ID,
affected versions, priority, evidence and next action. Prioritize reproducible
correctness and delivery blockers alongside the active roadmap. Record
unavailable inputs and continue independent work.

- Maintain a versioned set of small, shareable CAD programs drawn from IDR
  development cases. Start with a rounded box and a slotted plate. Add failing
  programs as permanent regressions. Exclude photos and held-out data.
- At each integration handoff, exercise the installed Python API on the affected
  programs. Check parameter recovery, derivatives against fresh rebuilds,
  topology changes, feature identity where available, a meaningful edit and
  native STEP reimport. Check units, placement and mass properties against
  independent references. Record unsupported operations, probes and fallbacks.
- Publish the tested revision, build instructions, binary identity, supported
  parameter ranges, failures and replay commands in the checkpoint. Link the
  fix to the case ID so IDR can rerun the original episode. Track kernel
  verification and IDR confirmation separately. Neither team needs to wait
  for the other to continue independent checks.

## 2. Start or resume a session

1. Read this file, applicable repository instructions, the [Layer 1 roadmap](docs/solidgrad-layer-1-roadmap.md),
   [kernel status](docs/benchmarks/kernel-status.md) and the
   [development checkpoint](docs/architecture/kernel-continuation.md). Resume the
   first unfinished architecture step before selecting a feature from the backlog.
   Inspect Git status, diffs, branch history and remote revisions.
   Preserve unrelated edits. Look for a newer checkpoint on the development
   branch before repeating work from an older checkout.
2. Resume `codex/kernel-development`. If starting from scratch, create it
   from current `origin/main`. The owner authorizes pushing every verified
   SolidGrad checkpoint to both `codex/kernel-development` and `main` for this
   goal. Keep NVlabs/USDCraft PR branches untouched.
3. In the prepared Cloud workspace, run `source /workspace/activate.sh` and
   enter `/workspace/solidgrad`. Elsewhere follow the
   [CPU quick start](README.md#cpu-quick-start). The default Cloud setup
   includes SolidGrad validation dependencies and both source repositories.
   Install the optional renderer runtime only when needed.
4. Verify the revision, toolchain, package versions and loaded extension.
   After native changes, rebuild with `maturin develop --release --locked --uv`
   and start a fresh Python process. Record the extension path and hash.
   Run relevant checks first, then the broader suites for verified milestones.

```bash
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
mkdir -p target/review
python validation/occt/validate_revolved_solids.py target/review/revolved.json
```

Use the [shallow cone report](docs/benchmarks/shallow-cones.md) as a starting
regression case. The fix and validation landed by `d0cfbb49`. Recheck historical
failures on the revision under test. Preserve prior reports and write fresh
outputs separately. Classify missing prerequisites, skipped tests and reference
disagreements explicitly. Continue CPU work when GPU access is unavailable and
record outstanding GPU checks.

## 3. Establish the state of the art and audit SolidGrad

Evaluate Open CASCADE, Parasolid, ACIS, C3D, CGAL, Manifold and relevant
differentiable geometry systems where accessible. Study their strengths,
limitations, numerical methods and architectural tradeoffs. Cite sources and
versions. Respect licenses and proprietary implementations.

Maintain a capability and performance matrix by operation and input class.
Label evidence as directly measured, published, inferred or unavailable.
Specify the representation, tolerances, output guarantees and supported domain
of each comparison. Separate mesh results from analytic B-rep results.
Compare equivalent workloads and document where they differ.

Trace representative operations from Python authoring through Rust construction,
intersection, topology, tessellation, differentiation, optimization and export.
Audit missing operations, approximate paths, unsupported configurations, hidden
assumptions, hardcoded tolerances, numerical instability, incorrect or absent
derivatives, memory use, performance bottlenecks and architectural constraints.
Reconcile documentation with observed behavior. Maintain a prioritized gap
analysis with a reproducer or evidence for each confirmed weakness.

## 4. Build a permanent, reproducible benchmark suite

Extend existing tests and [Open CASCADE validation](validation/occt)
where possible. Include analytical cases, deterministic randomized and
property-based tests, adversarial geometry, minimized reproducers and real
mechanical parts and assemblies. Separate development examples from held-out
evaluation. Record seeds and freeze evaluation criteria before tuning.

| Area | Required coverage |
| --- | --- |
| Construction | Primitives, compounds, sketches, extrusions, revolutions, sweeps, lofts, fillets, chamfers, shells and offsets |
| Intersections | Boolean union, intersection and difference, curved surface intersections, trimming, tangencies, coincidence, near-degeneracy and disjoint cases |
| Freeform geometry | B-splines, NURBS, continuity, parameterization, seams and trimmed surfaces |
| Editing | Thin walls, tiny features, extreme aspect ratios, varied scales and poses, repeated operations, deep feature histories and topology transitions |
| Solid quality | Validity, watertightness, manifoldness, orientation, solid count, feature placement, boundary error, area, volume, centroid and inertia |
| Differentiation | Forward and reverse modes, positions, split-corner normals, pose, physical properties, chained operations, first and second derivatives, many parameters |
| Exports | Fitted and edited STEP round trips, collision geometry, units, bounds, placement, mass, joints and loading in OpenUSD, MJCF and URDF consumers |
| Inverse problems | Recovery of known dimensions and pose, generalization to unseen parts, stable updates, valid rebuilds and faithful edits |
| Cost | Construction, Boolean operations, tessellation, gradient evaluation, optimization iterations, peak memory and scaling with model size and parameter count |

Use closed-form solutions, independent numerical methods and external kernels
as references. Reimport native STEP exports with Open CASCADE. Report external
rebuilds separately. When references disagree, isolate the cause using a second
construction, an invariant or an analytical result. Record unresolved cases.
Vary mesh resolution to separate discretization error from derivative error.

Measure timing on comparable hardware with recorded thread counts, build
profiles, warm-up, repetitions and workload sizes. Separate cold builds,
capture, replay and backward costs. Report variability and investigate
regressions before accepting changes.

## 5. Preserve native differentiability

### Target architecture

Keep the editable B-rep authoritative for geometry, topology and export.
Connect it to the parametric feature graph through a shared record of how
each entity was constructed, how it moves and when that motion is valid.
Build this record as operations execute. Preserve it across composition and
invalidate affected records on edits that change their assumptions.

Every operation should implement the same Rust contract, with four parts.

| Part | What the operation provides |
| --- | --- |
| Construction | Input dependencies, output entities and provenance through creation, splitting, merging, trimming and deletion |
| Defining geometry | Surface and curve parameters, relevant constraints, active solution branch and the rule for tracking points as geometry moves |
| Derivatives | A forward Jacobian–vector product (JVP) and a reverse vector–Jacobian product (VJP), with the method and any fallback identified per output |
| Validity | Supported directions, tolerances, conditioning and event checks, with reasons for refusing a derivative or invalidating a capture |

Compose these local rules through the graph. Accumulate adjoints from all
consumers of a shared input before propagating upstream. Support directional
and reverse evaluations without requiring a dense global Jacobian. Keep the
engine independent of PyTorch and preserve the existing Python autograd API
as a client. Reuse existing geometry and derivative implementations through
adapters while migrating them incrementally.

Give each downstream use a clear mathematical target.

- **Continuous properties.** Use shape calculus or direct integration on the
  moving B-rep for volume, moments and inertia. Include moving trims where
  required. State integration error and check invariance under remeshing.
- **Rendering and mesh losses.** Retain frozen tessellation for positions and
  split-corner normals. Track mesh correspondence separately from solid topology.
- **Distance and contact.** Allow future implicit fields and other derived
  representations to share the same geometry and adjoints. Document their
  approximation error and the conditions under which closest features persist.

Track events per output. For example, when a hole reaches a wall, a vertex
may disappear while a volume derivative still exists. Distinguish smooth
motion, ill-conditioning, one-sided limits, discontinuities and undefined
derivatives from missing implementation support. Give the optimizer enough
information to shorten a step, rebuild or reject it. Never assume a valid
derivative for one output establishes validity for another.

Check the admissible parameter motions **independently of the objective**.
The [checked mesh contraction](crates/solidgrad-diff/src/adjoint.rs) tests
dependent constraint rows against each induced motion. Preserve those residual
checks through composition or certify that the supported input directions
satisfy them. Account for correlations introduced by shared parameters.
Even a zero loss gradient can hide an inconsistent motion. Extend the
[fillet regression](crates/solidgrad-diff/tests/m13_soundness_regressions.rs)
to accept a shared rigid translation, reject moving the tangent plane alone
and preserve that rejection when two downstream contributions cancel.

### Extend the existing hybrid approach

Design each operation together with its derivatives. Choose stable surface
coordinates and combine methods within a feature. Extend coverage incrementally
as modeling work requires.
Preserve surface provenance, frozen topology where applicable, efficient
reverse accumulation and the PyTorch interface. Keep discrete decisions such
as face selection, Boolean classification and remeshing outside the AD trace.

- **Closed-form derivatives.** Keep simple, stable formulas for primitives,
  rigid transforms and continuous integrals where they are accurate and cheap.
- **Local automatic differentiation (AD).** For complex smooth functions,
  reuse the same equations for values and derivatives. Extend the existing
  [dual-number evaluation](crates/solidgrad-core/src/expr.rs) to surface, blend
  and constraint calculations where it reduces hand-maintained formulas.
- **Implicit differentiation.** For intersections, tangency and other solved
  geometry, differentiate the defining equations on the converged branch.
  Given constraints `F(x, θ) = 0`, use local AD or analytical rules for the
  partial derivatives and solve `F_x dx = −F_θ dθ`. Use the transposed system
  for reverse accumulation. Keep solver iterations outside the trace.
  Check convergence, rank and conditioning. For points free to slide along
  an intersection curve, document how correspondence fixes that freedom.

For example, a fillet can use analytical motion of its supporting surfaces,
local AD for the tangency equations and an [implicit solve](crates/solidgrad-diff/src/implicit.rs)
for the moving contact points. Verify that the same contacts remain active.

### Validate derivatives and expose their limits

Document the differentiable domain, singularities, supported parameter
directions and cost for each output. Check continuous solid properties
separately from mesh derivatives. At a topology event, an integral may
remain differentiable even when individual vertices have no unique velocity.

- Validate forward velocities and reverse pullbacks independently. Check
  directional derivatives, adjoint consistency and second-order terms where
  supported. Test positions, normals, dimensions and pose separately.
- Compare against same-plan central differences, fresh independent rebuilds
  and analytical or external references where feasible. Record probe sizes,
  scale, numerical precision, correspondence and topology status. Sweep step
  sizes and inspect convergence. A frozen plan can hide a wrong solid derivative.
- Test equivalent construction orders for quantities that should be invariant,
  as in the [adOCCT comparison](docs/benchmarks/adocct.md). Check gradients even
  when both solids and their measured values agree.
- Restrict capture reuse to compatible programs, parameters and evaluation
  settings. Detect lost correspondence and topology changes. Give the solver
  enough information to reject the step, rebuild or change parameterization.
- At nonsmooth transitions, distinguish undefined derivatives from unsupported
  implementations. Investigate justified one-sided derivatives and topology-aware
  optimization. Never silently return a misleading gradient.
- Use finite differences primarily for independent validation. Treat production
  probes as temporary, explicit fallbacks. Limit them to the smallest reliable
  scope and report the affected parameters, step sizes, accuracy and cost.
  If a derivative cannot be trusted, return an actionable error.

## 6. Improve geometric robustness

Choose methods based on measured failure mechanisms. Investigate adaptive
precision, robust predicates, scale-aware tolerances, interval bounds,
reliable root isolation, intersection tracing, stable local coordinates,
curve and surface parameterizations, consistent topology construction and
persistent feature and entity identification.

Distinguish proved disjointness, valid intersections, unsupported cases and
numerical failure. Preserve exact-mode guarantees. Never silently substitute
sampled or mesh geometry for an exact result. Test neighboring configurations,
parameter sweeps and scale changes to establish the scope of each fix.

## 7. Prioritize architecture before feature expansion

### Architecture milestone

Apply the [operation contract](#target-architecture) and
[hybrid methods](#extend-the-existing-hybrid-approach) to existing features.
Record evidence and unresolved checks at each phase in the
[development checkpoint](docs/architecture/kernel-continuation.md).

#### A0. Trace and measure the existing kernel

Trace a plate with a translated cylindrical through-cut from a dimension in
[the graph](crates/solidgrad-core/src/program.rs) through Boolean dispatch,
intersection, final entity remapping, [surface seeding](crates/solidgrad-core/src/seed.rs),
[frozen mesh gradients](crates/solidgrad-core/src/diff.rs) and
[continuous moments](crates/solidgrad-core/src/seed/plate.rs). Identify lost,
recovered and duplicated provenance. Instrument the executed paths, including
matching, node visits, constraint checks, probes, fallbacks and rebuilds.
Distinguish diagnostic reruns from actual backward work.

Measure errors against independent references, cold and cached costs, retained
bytes and peak memory. Vary parameter count and history depth independently.
Include shared graph nodes, repeated scalar inputs and a supported fillet.
Declare numeric and cost budgets before changing kernel behavior.

#### A1. Preserve through-cut history at construction

Prototype the record in `solidgrad-booleans`. Track operand and build identities,
creation, splitting, merging, trimming, reversal and deletion through sewing,
repair and final remapping on the actual path. Preserve stock and tool supports,
the active branch, constraints, tolerances and point correspondence of the rim.
Check coincident supports with distinct motions. Report ambiguity explicitly.
Verify the final entities before deciding what other operations need to share.

#### A2. Extract the shared B-rep types

Move `BRepSolid` and demonstrated common construction records to
`solidgrad-brep` over math, geometry and topology. Re-export the original type
from primitives. Keep feature details with producers and carry optional history
alongside each build result. Distinguish build identity from persistent names,
representation fidelity and derivative validity. Replace all readers before
retiring feature fields in `Topology`. Verify value-only builds, tessellation,
selection and export when history is discarded. Preserve serialized programs.

#### A3. Compose local derivative rules

Migrate a primitive, transform and Boolean with a moving intersection. Carry
the defining equations and validity checks into JVPs and VJPs. Use analytical
rules and local AD where appropriate and the shared implicit solver for solved
geometry. Check correspondence, rank, conditioning and admissible motions
even under cancellation. Keep explicit refusals and use the existing checked
parameter loop as a reference during migration.

#### A4. Share reverse accumulation across outputs

Keep evaluation records separate from the authored graph. Start with modules
in `solidgrad-core` for evaluation, operation adapters, graph traversal, validity
and observations. Reuse `solidgrad-diff` for numerical rules. Sum contributions
from all consumers before each node's pullback, including scalar expressions.
Verify one reverse visit per reached node on a branching graph with a combined
mesh and moment loss. Keep PyTorch as a client.

Give continuous properties their own B-rep evaluation path and frozen meshes
their own correspondence checks. Retain the trimmed-plate mesh closure guard
until a replacement is independently validated. Defer another crate such as
`solidgrad-integrals` until a second consumer demonstrates a stable shared API.

#### A5. Demonstrate reuse and test events

Repeat the contract on a supported fillet with different constraints. Approach
contact from both sides, exercise rank loss, change mesh layout and replay an
invalidated capture. Verify per-output validity and the optimizer's response.
Distinguish construction failure from derivative failure. Keep known side-wall
refusals as regressions. Repeat A0 measurements and apply every check below.

#### A6. Resume coverage after verification

Review the evidence against the [acceptance checks](#when-to-resume-feature-expansion)
before returning to the [feature backlog](#feature-backlog). An open or failed
check keeps the architecture milestone active.

### When to resume feature expansion

Resume expansion once the [development checkpoint](docs/architecture/kernel-continuation.md)
links to a verified implementation, permanent tests and a reproducible report
showing all of the following.

- Both example families use the shared contract. The supported examples
  exercise native derivatives without numerical probes or full rebuilds
  during backward. Tests identify the paths taken and expose any fallback.
  The migrated paths use construction records without reconstructing lineage
  by surface matching.
- JVPs and VJPs satisfy the adjoint identity on shared parameters. Independent
  references and fresh rebuilds confirm the derivatives on regular branches.
  Equivalent construction orders agree for invariant quantities.
  Shared and independent motions pass their respective consistency checks,
  including the rejection of invalid directions under cancellation.
- Continuous values and rates remain stable across mesh resolutions. Mesh
  replay passes its own checks. Event tests detect stale correspondence
  and prevent unsupported gradients from reaching the optimizer.
- Existing geometry, STEP and Python regressions pass within their declared
  domains. Report time and peak memory against the baseline as parameter
  count and history depth grow. Resolve budget violations before proceeding.

Migrate remaining operations as they are touched. Require new operations
to use the shared contract and declare unsupported cases explicitly.
Keep general event handling, additional output representations and full
migration as ongoing goals beyond these initial examples.

### Feature backlog

Rank gaps by user impact, frequency, severity, evidence, dependencies and
the number of operations a foundational fix could improve. After the architecture
milestone, use the audit and benchmarks to rank the following candidates.

- Continuous centroidal inertia and other physical properties using the
  shared geometry and derivative rules.
- General curved-surface Booleans, robust surface intersections and
  differentiation of intersection curves and trimmed boundaries.
- Fillets, chamfers, shells, offsets, sweeps and lofts.
- Freeform and NURBS modeling, stable parameterizations and continuity.
- Numerical conditioning, tolerance management, persistent identity and
  topology stability under edits.
- Second-order coverage, efficient high-dimensional gradients and complex
  multi-feature models.
- Real-world mechanical modeling and gradient-based inverse recovery.

Prefer general solutions that remove entire classes of failures. Preserve working
functionality and public compatibility where practical. Keep the core kernel
independent of external CAD kernels and avoid unnecessary dependencies.

## 8. Repeat the engineering cycle

1. Select the next unresolved problem within the active milestone. Define
   the supported domain, measurable acceptance criteria and regression checks
   before implementation.
2. Reproduce and minimize the failure. Capture baseline correctness, derivative
   quality, runtime and memory as relevant.
3. Identify the mathematical and implementation causes. Review relevant
   literature and compare candidate solutions against the same criteria.
4. Implement the strongest justified approach with readable code, documented
   assumptions and permanent regression tests.
5. Check geometry, topology, gradients, exports and cost as applicable.
   Probe neighboring cases, randomized inputs and independent references.
   For derivative changes, verify which methods actually ran. Track native
   coverage, local probes, full rebuild fallbacks and refusals separately
   from construction success. Add regression checks for removed fallbacks.
6. Compare before and after on the same fixtures. Include failures, exceptions,
   unsupported cases and skipped checks. Investigate surprising improvements
   or regressions. Never loosen tolerances, remove difficult cases, change
   denominators or special-case fixtures to improve reported scores.
7. Check the [IDR integration](#idr-integration) backlog at milestone boundaries.
   Record evidence, limitations and the next decision. Commit verified
   improvements in reviewable increments. Fetch both remote branches,
   integrate any intervening work and recheck the combined result. Push
   the verified commit to both branches atomically where supported.
   Never force-push. Verify both remote tips against the checkpoint
   before beginning the next cycle.

## 9. Measure success and define completion

Report coverage, valid-solid rate, geometric error, derivative error, stability
under perturbations, export fidelity, runtime, memory, generalization and
parameter recovery. Give counts and denominators alongside rates. Keep
geometric correctness, modeling breadth, differentiability, robustness and
performance visible separately. Include worst cases and error distributions.

A milestone is complete when its predeclared criteria are met, the relevant
regression suites pass, remaining limitations are documented and the evidence
is reproducible from the recorded revision. A failed experiment can inform the
next milestone. Preserve the negative result and leave the gap open.

For the broader goal, define a versioned target matrix of operations, input
ranges, reference systems, accuracy thresholds, derivative coverage and
performance budgets. Evaluate it on independent held-out cases. Claim parity
or superiority only for demonstrated comparisons within that scope. Keep
unavailable comparisons explicitly unverified. Complete the overall goal only
when the agreed targets are met and a reproducible final evaluation documents
the evidence and limitations. A single fix or benchmark category is an
intermediate milestone.

## 10. Preserve progress across sessions

Maintain the capability matrix, architecture decisions, prioritized roadmap,
benchmark methodology, historical trends, known limitations, research
references and failure reproducers in the repository. Extend existing
documentation where practical. Follow the [evidence policy](AGENTS.md#repository-and-evidence-policy).
Keep a minimal regression with each fix. Reuse the drivers in
[benchmarks](benchmarks/README.md) and [validation](validation/README.md).
Write raw runs to ignored `target/review/` or `artifacts/`. Publish significant
evidence and its reproducibility manifest in
[solidgrad-benchmarks](https://github.com/lassiiter/solidgrad-benchmarks).
Link the verified commit and checksums from concise [benchmark summaries](docs/benchmarks/README.md).
Consolidate superseded reports and update the checkpoint in place.

Keep a concise continuation record in `docs/architecture/kernel-continuation.md`.
Track which architecture checks have passed and which remain open.
Record the branch, last verified code revision, active milestone, acceptance
criteria, test commands, evidence paths, unresolved failures, outstanding GPU
checks and the next concrete action.
Make lengthy experiments resumable with deterministic case IDs and incremental
results. Checkpoint before resource limits or interruptions. Keep credentials,
machine-specific caches and unrelated changes out of commits.

## 11. Work autonomously and report clearly

Exercise engineering judgment on routine decisions. Document significant
choices and tradeoffs. If a line of investigation is blocked, record the
specific dependency and continue independent work. Ask for input when a
decision or authorization is genuinely needed.

Periodically report what improved, quantitative before-and-after results,
new limitations, pushed commits, validation artifacts and the next priority.
When compute or session limits approach, leave a safe checkpoint and clear
resumption instructions. Resume from verified evidence and continue toward
the target matrix.
