# Build a world-class, natively differentiable CAD kernel

Develop **SolidGrad** into a production-quality, general-purpose CAD kernel that matches
or exceeds leading alternatives in geometric correctness, modeling capability,
robustness and performance. Preserve native differentiability as a first-class
architectural property throughout the modeling pipeline.

This is a long-running engineering and research goal. When asked to pursue it,
begin with a verified baseline and move directly into implementation. Continue
across milestones while meaningful, authorized work remains.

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

Work primarily in [lassiiter/differentiable-cad-kernel](https://github.com/lassiiter/differentiable-cad-kernel).
Use [inverse-differentiable-renderer](https://github.com/lassiiter/inverse-differentiable-renderer)
as a downstream integration target. Its `CadAssembly` is a separate implementation.
Identify the CAD backend and gradient method in each experiment. Keep unrelated
renderer work out of this effort. Follow the single-photo evaluation rules in
[AGENTS.md](AGENTS.md) for reconstruction experiments.

## 2. Start or resume a session

1. Read this file, applicable repository instructions, the [Layer 1 roadmap](docs/solidgrad-layer-1-roadmap.md),
   [kernel status](docs/results/kernel-status.md) and the latest development
   checkpoint. Inspect Git status, diffs, branch history and remote revisions.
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
python scripts/validate_revolved_solids.py target/review/revolved.json
```

Use the [shallow cone report](docs/results/shallow-cones.md) as a starting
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

Extend existing tests and [Open CASCADE validation](validation/occt_inner)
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
  as in the [adOCCT comparison](docs/results/adocct.md). Check gradients even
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

## 7. Choose the next milestone

Rank gaps by user impact, frequency, severity, evidence, dependencies and
the number of operations a foundational fix could improve. Start by assessing
the following candidates. Let the audit and benchmarks determine the order.

- General curved-surface Booleans, robust surface intersections and
  differentiation of intersection curves and trimmed boundaries.
- Fillets, chamfers, shells, offsets, sweeps and lofts.
- Freeform and NURBS modeling, stable parameterizations and continuity.
- Numerical conditioning, tolerance management, persistent identity and
  topology stability under edits.
- Second-order coverage, efficient high-dimensional gradients and complex
  multi-feature models.
- Real-world mechanical modeling and gradient-based inverse recovery.

Prefer general solutions that remove entire classes of failures. Undertake
substantial architectural work when evidence justifies it. Preserve working
functionality and public compatibility where practical. Keep the core kernel
independent of external CAD kernels and avoid unnecessary dependencies.

## 8. Repeat the engineering cycle

1. Select the highest-value unresolved problem. State the supported domain,
   measurable acceptance criteria and regression checks before implementation.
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
7. Record evidence, limitations and the next decision. Commit verified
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
documentation where practical. Save commands, revisions, raw JSON and a
readable Markdown report under [docs/results](docs/results) for empirical claims.

Keep a concise continuation record in `docs/results/kernel-continuation.md`.
Create it during the first development round. Record the branch, last verified
code revision, active milestone, acceptance criteria, test commands, evidence
paths, unresolved failures, outstanding GPU checks and the next concrete action.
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
