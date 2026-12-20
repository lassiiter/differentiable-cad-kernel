# Goal · Recover editable CAD from one photograph

## Resume an existing experiment

Use the renderer’s [decision record](https://github.com/lassiiter/inverse-differentiable-renderer/blob/829ec818a17b4ac2838b5f88ba187a870201f621/docs/results/single_photo/mission_review.md) and [checkpoint](https://github.com/lassiiter/inverse-differentiable-renderer/blob/829ec818a17b4ac2838b5f88ba187a870201f621/docs/results/single_photo/STATUS.md) on `codex/v4-protocol-layer1-eval`. The missing-handle exercise below is the original starting point. For kernel work use the [current CPU checks](results/kernel-status.md).

## Original goal

> Work autonomously through the reconstruction mission in
> `differentiable-cad-kernel/docs/single-photo-reconstruction-goal.md`.
> Read that file in full and both repositories' root AGENTS.md files. Resume
> from the latest verified checkpoint or begin with the missing-handle experiment.
> Implement, test, measure, document and push each verified round. Continue
> across milestones without waiting for routine approval. Optimize for accurate,
> editable 3D geometry from one photograph. Keep every other view strictly for
> validation. A separate thread already owns kernel completeness. Do not start
> another kernel effort. Follow the goal file's ownership, evidence and completion
> rules. Deliver a working reconstruction command and a reproducible evaluation.

## What success looks like

Given a single real RGB photograph of a supported object, produce a parameterized
CAD program, estimated pose, confidence or ambiguity for key dimensions, a render
overlaid on the input, a verified STEP solid and a tested simulation export.
The user can change a named dimension, rebuild and export again. Make the process
repeatable from a clean checkout through one documented command.

Start with calibrated tabletop objects. Carry the work through automatic
single-image proposal generation, with an explicit assisted mode for comparison.
Report which camera information, human annotations and engineering priors each
mode requires. When scale cannot be inferred, return relative geometry and
identify the measurement needed for metric output. Preserve plausible alternatives
for hidden or ambiguous features. Multi-image fitting is a later project.

Prioritize geometric accuracy, editability and validity over wall time. Test the
hypothesis that native differentiable CAD improves reconstruction. Accept another
solver or a hybrid if the evidence favors it. Keep the existing default until a
complete comparison supports switching.

## Ownership and first actions

- Work primarily in the sibling `inverse-differentiable-renderer` repository.
  The starting branch is `codex/v4-protocol-layer1-eval`. The kernel repository
  is `differentiable-cad-kernel` on `main`. Inspect status, diffs, remotes and
  recent commits in both before editing. Preserve unrelated changes. Leave
  NVlabs/USDCraft PR branches untouched.
- **The existing kernel-completeness thread owns SolidGrad internals**, including
  topology, gradients, native exporters and independent OpenCASCADE validation.
  Use a pinned, identified SolidGrad build. If integration exposes a defect, send
  that thread a minimal reproducer with versions, parameters, expected and
  actual results. Track the issue in the renderer checkpoint. Verify the fix
  in reconstruction when available. Continue independent renderer work meanwhile.
  Label fallbacks and retain the original failure in the results.
- Coordinate use of the shared 8 GB RTX 2080 SUPER with the other thread. Run
  only one CUDA job at a time. Use CPU checks while the GPU is occupied.
- Read the renderer's `docs/results/single_photo/README.md`, protocol and saved
  predictions. The six pilot objects are development data. Input overlap improved
  for all six while mean 3D error rose from 4.19 to 4.84 mm. That experiment
  ranked a fixed menu of programs. It did not test iterative structural repair
  or compare gradient methods.

## First experiment · Prove that feedback changes the program

Use the development mug with a deliberately missing visible handle. Give the
agent only the input photo, its permitted calibration, the current program and
fit diagnostics. Withhold the reference geometry and the expected edit. Start
with the same handle-free program in both runs.

1. Fit the initial program and save it as the no-repair control.
2. Return a signed image residual map, overlay, fitted parameters, loss terms,
   active bounds, convergence history, topology errors and available face,
   observability and physics diagnostics. Mark unavailable signals explicitly.
3. Let the structural agent propose an edit from that evidence. Build it with a
   fresh topology plan, refit, then accept or reject using an input-only rule
   fixed before the run. Keep the best valid incumbent and explain the decision.
4. Save both programs, the feedback packet, agent response, fit traces and
   decision. Repeat on an already adequate program to test unnecessary edits.
   A scripted edit is useful for testing the plumbing. Require an actual agent
   proposal before claiming autonomous repair.

Start from `benchmarks/reconstruct_photo.py`, `benchmarks/photo_fit.py`,
`src/idr/agent/loop.py` and `src/idr/diagnostics/triage.py`. Trace the real call
path. Demonstrate that removing or changing the feedback affects the decision.

## Five milestones

| Milestone | Work and evidence required to close it |
| --- | --- |
| 1. Close the loop | Complete the experiment above. Generalize the handoff to multiple object families. Log the reason for every structural proposal, refit, rejection and stop. Bound retries and detect repeated proposals. |
| 2. Control ambiguity | Compare fixed-pose, fixed-dimension and joint fits from multiple starts. Extend the post-fit observability analysis in `src/idr/diff_cad/solver.py` to influence fitting. Check coupled pose, scale and shape directions. Test whether visible dimensions recover and hidden dimensions remain calibrated to explicit priors. |
| 3. Preserve visible evidence | Diagnose the cracker carton's drift. Retain corner, rim and edge constraints through refinement. Compare with the landmark seed and silhouette-only fit. Test additional RGB, normal and relative-depth terms one at a time. Derive learned cues from the input alone. Measure the cost of replacing supplied prompts with automatic ones. |
| 4. Validate usable solids | Add support, stability and clearance checks. Test articulation and contact on suitable cases. Separate differentiable penalties from post-fit simulation checks. Reimport fitted and edited STEP, verify dimensions and placement, and load a simulation export in its intended consumer. Report native and fallback paths separately. |
| 5. Blind evaluation | Lock the method and run the comparison below on fresh objects. Deliver the runnable command, example programs, editable outputs, reports, limitations and a recommendation on backend and solver choice. |

## Rules for trustworthy comparisons

- Isolate the one allowed photograph and its calibration before inference.
  Exclude other images, cameras, multiview-derived masks, reference dimensions
  and scans from prompts, optimization, ranking, stopping and structural repair.
  Test isolation by changing forbidden inputs and verifying unchanged fit inputs
  and agent packets. Freeze and hash all predictions before opening validation data.
- Before blind scoring, commit a protocol defining supported families, fresh
  instances, baseline versions, primary metric, meaningful improvement threshold,
  validity and edit tolerances, seeds, stopping conditions and failure handling.
  Choose tolerances from intended use and reference precision. Keep failed cases
  in the denominator. Count independent objects separately from views and starts.
- Isolate solver effects by comparing SolidGrad autograd and finite differences with
  identical programs, observations, initialization, bounds and convergence
  criteria. Separately compare complete systems with repair enabled, the no-repair
  control, the initial estimate and the existing CadAssembly baseline on shared
  capabilities. Test multiple starts and structural alternatives before attributing
  a plateau to gradient quality. Record cost and reliability alongside accuracy.
- Report per-object bidirectional surface error, feature placement and dimensions,
  unseen-view agreement, edit and export success, physical checks and uncertainty.
  Keep metric and scale-ambiguous results separate. Report any alignment explicitly.
  Show paired changes, spread and worst cases. If the blind set informs a revision,
  retire it to development and use new cases for any fresh confirmation.

## Working across days and sessions

Maintain `docs/results/single_photo/STATUS.md` in the renderer. Create it on the
first execution. Read it on every resume. After each meaningful round, record
the hypothesis, exact commands, repository revisions and binary identity,
inputs and seeds, measured result, decision, unresolved defects, running jobs
and the next executable action. Link raw JSON, a human-readable Markdown report
and representative overlays. Keep reusable tests for regressions. Keep private
photos, credentials, large caches and unlicensed assets out of Git.

Commit scoped changes and push verified rounds to the authorized renderer branch.
Verify the remote SHA. Preserve negative results. Continue to the next useful
experiment after each checkpoint. If a direction repeatedly stalls, isolate the
failure, revise the hypothesis and document why. Use the last good checkpoint
when a change regresses. Ask only for genuinely missing authorization, resources
or a decision that blocks further independent work.

## Finish line

Re-run the documented workflow from a clean environment and verify its saved
outputs. Deliver a short verdict against each predeclared criterion, with links
to code, artifacts, test runs and commits. State which object families work,
where manual assistance was needed, what remains uncertain and which backend
should be used. A successful release requires meeting the accuracy, validity
and edit criteria. If a fair comparison fails, retain the better baseline,
publish the negative result and pursue remaining evidence-backed improvements.
If progress is genuinely blocked, leave an exact restart command and identify
the missing resource or decision. Never present a checkpoint as a finished release.
