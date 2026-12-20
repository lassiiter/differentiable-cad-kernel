# Making SolidGrad the geometry engine for inverse rendering

## Where to start

- **Kernel.** [CPU validation at `b84d0d14`](benchmarks/kernel-status.md) clears the earlier STEP and pose failures on the original fixtures. The [shallow cone recheck](benchmarks/shallow-cones.md) passes all ten moving revolution cases. Keep fresh rebuilds, frozen replay and independent analytical projections separate.
- **Renderer.** The [single-photo decision record](https://github.com/lassiiter/inverse-differentiable-renderer/blob/829ec818a17b4ac2838b5f88ba187a870201f621/docs/results/single_photo/mission_review.md) and [checkpoint](https://github.com/lassiiter/inverse-differentiable-renderer/blob/829ec818a17b4ac2838b5f88ba187a870201f621/docs/results/single_photo/STATUS.md) are on `codex/v4-protocol-layer1-eval`. Keep CadAssembly as the general default while testing SolidGrad on supported families. Compare gradient methods with the CAD backend held fixed.
- **Integration.** In the [two envelope cases](https://github.com/lassiiter/inverse-differentiable-renderer/blob/829ec818a17b4ac2838b5f88ba187a870201f621/docs/results/single_photo/envelope_scores.md), one candidate set omitted a patterned top and the other ranked a flat body above a better proposal. Separate missing features from ranking errors. Inspect repeated marks and silhouette residuals in the input photograph. Freeze proposals before using scans or other views to evaluate them.
- **Deferred experiment.** The separate [nine-object study](https://github.com/lassiiter/solidgrad/blob/aa068587bbfb8cae7b1662faac6390a4920c9316/experiments/photo_cues/README.md) found no reliable improvement from the six tested depth and normal losses. Keep them out of the default objective.

## Historical baseline and original plan

The sections below preserve the development sequence and original decision criteria. For current tasks use the status above.

### Single-photo pilot

Use one RGB image for every reconstruction decision. Other photographs and scans belong only in the evaluator. Record time as a cost. Judge success by the accuracy of the resulting editable part.

The [first six-object pilot](https://github.com/lassiiter/inverse-differentiable-renderer/blob/68ee0f779efc10adeee73159dc76f66d8f5930db/docs/results/single_photo/README.md) used calibrated table contact, single-image prompts and sparse landmarks. A fixed list of supplied programs was fitted from three starts and ranked using the input image alone. No agent revised the structure after seeing fit diagnostics. All programs and parameters were frozen before scoring. The seed is the landmark initialization of the selected family.

| Mean across six objects | Seed | After refinement |
| --- | ---: | ---: |
| Input silhouette IoU, higher is better | 0.954 | 0.980 |
| Other seven silhouettes, mean IoU | 0.880 | 0.872 |
| Bidirectional surface error, lower is better | 4.19 mm | 4.84 mm |

**Every input silhouette improved and every 3D error increased.** Keep the seed as a baseline. Neither this observation nor the earlier timed experiments establish which gradient method recovers more accurate models from photographs.

**Original integration milestone.** Reconnect the renderer's structural agent to SolidGrad. On a case with an intentionally missing visible feature, save the initial program, fit, spatial residuals, proposed structural change, fresh topology build, refit and acceptance or rejection reason. Both decisions must use only the single input. Preserve a no-edit control. This tests the feedback loop separately from the accuracy experiments below. See [the four-layer responsibilities](../AGENTS.md).

1. **Preserve visible evidence.** Test retaining corner and rim reprojection errors during refinement. The pilot used them to initialize a fit, then optimized silhouette loss with a weak parameter penalty. Compare against the seed with identical shape candidates.
2. **Test the program choice.** Include plausible noncircular cross sections and score structural alternatives against the single image. Record ambiguity when several programs explain it. Restart the topology check on a structural change. Do not select a program using hidden views.
3. **Separate pose, scale and dimensions.** With a calibrated table, optimize in-plane pose and dimensions together. Without a metric reference report scale ambiguity. The [original pose discrepancies](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/revolved-solids.md) passed the [recheck](benchmarks/kernel-status.md). Validate pose again on new families.
4. **Freeze before validation.** Predeclare a new evaluation set and tolerances. Keep these six cases for development. Measure independent surface distance, visible and hidden feature placement, unseen silhouettes and failure counts. Compare autograd and finite differences with identical observations, programs, starts and accuracy criteria. The [controlled OpenCASCADE comparison](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/occt_inner/README.md) tests known families and noiseless measurements separately.
5. **Verify edits and export.** Reimport the fitted and edited parts and check validity, dimensions and volume. All twelve pilot files passed. The bowl, bottle and mug needed OpenCASCADE reconstruction. Later work verified the [revolution fixtures](benchmarks/kernel-status.md), [limited handle profile](https://github.com/lassiiter/inverse-differentiable-renderer/blob/829ec818a17b4ac2838b5f88ba187a870201f621/docs/results/single_photo/grip_delivery.md) and [rigid-body checks](https://github.com/lassiiter/inverse-differentiable-renderer/blob/829ec818a17b4ac2838b5f88ba187a870201f621/docs/results/single_photo/simulation.md). These checks cover specific parts.

## Earlier synthetic experiments

The renderer's [paired follow-up](https://github.com/lassiiter/inverse-differentiable-renderer/blob/fbffa74c5ebe813a9b1393c1cc251bbd28fbd31d/docs/results/layer1_solver/README.md) used pose recovery, smaller parameter groups after CAD failures, step reduction and restarts. Autograd won 8/8 pairs at 10 seconds and 6/8 at 25 seconds. Its primary median advantage was 1.878 mm with p = 0.0390625, missing the original p < 0.02 requirement. On the clamp, perfect binary mask overlap concealed a 22.30 mm slot offset. The [structural experiment](https://github.com/lassiiter/inverse-differentiable-renderer/blob/d348a480b5532c7080c0ba48ba6beb86e4426860/docs/results/layer1_solver/structure.md) used an extra camera to distinguish three supplied programs and defer an unrepresented opening. It did not test open-ended program generation.

The inverse renderer owns the cameras, images, loss and experiment runner. **SolidGrad owns Layer 1** — the parametric solid, tessellation, surface normals, derivatives and export. During fitting, the renderer sends gradients back through SolidGrad to update dimensions and pose. The final export comes from the accepted CAD program and parameters.

## Original December 2026 decision

**Retain CadAssembly as the default.** The equal-time comparison tested two ways to optimize the same SolidGrad geometry. Autograd won four of eight pairs against direct finite differences. Its mean error was lower, driven largely by the housing, but its median paired error was worse. The required test failed. The results do not establish how the two CAD engines compare on real photographs.

The evidence is in the inverse renderer at `fad31c4` under `docs/results/`. Each directory includes a readable report and the underlying measurements.

| Milestone | Result | Evidence |
| --- | --- | --- |
| 1. Trace | Replayed 322 checkpoints from 43 fits. All 1,207 failed evaluations had reasons. | `layer1_m1/README.md` |
| 2. Verify | Corrected trimmed cylinder bounds, cylinder mesh seams and STEP corner arcs in `89313c1d`. Eight OpenCASCADE comparisons passed on the tested parts and scales. Smooth derivative checks passed. Visibility-changing silhouette gradients remain unresolved. | `layer1_m2/README.md` |
| 3. Improve | At 24 accepted updates on four development parts, increasing normalized Adam's learning rate from 0.025 to 0.065 reduced median error from 2.181 to 0.868 mm. Both runs completed all four parts. | `layer1_m3/README.md` |
| 4. Compare | At 25 seconds, autograd averaged 3.314 mm versus DirectFD's 4.106 mm. The median paired difference was +0.112 mm with exact two-sided p = 0.9453125. Rebuilding all 54 supported fits preserved the decision. | `layer1_m4/README.md` |
| 5. Decide | Blocked by milestone 4. Checked paired image and mask filenames only. No real-photo fitting, editing, export or simulation comparison ran. | `layer1_m4/decision.md` |

Return to milestones 2 and 3 before repeating the decision test. The bracket and perforated plate had 122 and 74 topology rejections respectively. Preserve the distinction between a changed rim sampling count and a genuine opening. The mug still had 12 build failures. For the clamp, 0.322 mm average error concealed a 10.73 mm slot-center error. Include feature placement in the next development experiments and isolate contour behavior on the revolved parts, where more than 1,300 autograd steps per part still lost to DirectFD.

## Why start with diagnosis?

In the [saved eight-shape experiment](https://github.com/lassiiter/inverse-differentiable-renderer/blob/e25b153c5512f2876a5d72a8fbe9ac59260e274d/docs/results/layer1_cad_kernel_comparison.md), SolidGrad averaged 536 gradient steps versus 29 finite-difference steps in 25 seconds. Mean 3D surface error fell from 5.042 to 4.035 mm, but the median paired gain was only **0.016 mm**. The result missed the required significance threshold (p = 0.54688).

The slotted clamp improved by 5.405 mm while the filleted bracket got 0.614 mm worse. These are useful contrasting cases for finding out why more steps sometimes help. On the three shapes both engines could express, SolidGrad averaged 0.479 mm versus CadAssembly's 2.961 mm. Those targets were generated by SolidGrad, so the real-photo comparison remains open.

| Milestone | Question to answer | Decision it unlocks |
| --- | --- | --- |
| 1. Trace the optimization loop | Where do useful updates stop? | Choose the first defect to fix |
| 2. Verify derivatives and solids | Can we trust the direction and the resulting geometry? | Enable optimizer experiments |
| 3. Improve convergence | Which changes make each update more useful? | Select a fitting strategy |
| 4. Prove the speed advantage | Does the strategy recover better shapes in equal time? | Open the real-photo evaluation |
| 5. Validate a production switch | Can users fit, edit, export and simulate the result? | Replace, limit or retain the current engine |

## 1 — Trace the optimization loop

**Start with a controlled replay of the slotted clamp, filleted bracket and mug.** Together they cover a large win, a regression and a near tie with high residual error. Then collect the same evidence on all eight shapes.

- In the [shared benchmark](https://github.com/lassiiter/inverse-differentiable-renderer/blob/e25b153c5512f2876a5d72a8fbe9ac59260e274d/benchmarks/compare_layer1_cad_kernels.py), save each proposed step, accepted parameters, gradient norm, image loss, topology signature, rejection reason and elapsed time. Separate proposed steps, accepted steps and finite-difference probes.
- Replay checkpoints offline to measure 3D surface error. Plot it alongside image loss. If silhouettes improve while the 3D shape gets worse, investigate what the views can reveal before tuning the solver. Keep reference geometry out of fitting and checkpoint selection.
- Repeat with pose fixed, then with dimensions fixed. Identify whether pose, shape, their interaction or failed CAD evaluations dominate each stalled run.

**Exit when** every baseline case has a replayable trace and every failed evaluation has a recorded reason. Produce a ranked list of failure modes with a reproducible example or an explicit unresolved label for each.

### Milestone 1 results

The inverse renderer's `docs/results/layer1_m1/README.md` contains the ranked findings, controls, reproduction commands and traces. Across 43 fits, all 1,207 failed evaluations had recorded reasons and all 322 offline checkpoints reproduced their silhouette losses. The eight joint SolidGrad autograd runs spent 82.97 of 200 seconds on rejected geometry.

Start milestone 2 with the centered through-hole in `benchmarks/layer1_rim_diagnostic.py` in the inverse renderer. A 0.002 mm radius change reduced the sample count on each rim by one and invalidated the signature. Preserve the separate edge-cut regression, where the starting geometry genuinely has a different loop count. Also check the housing Boolean against the independent OpenCASCADE reproduction in `benchmarks/layer1_housing_diagnostic.py`.

Measure local feature positions alongside surface error. The clamp fit reached 0.342 mm mean error while its slot center was 19.45 mm off. The six fitted silhouettes barely changed under a controlled slot shift. An overhead view exposed the shift.

## 2 — Verify derivatives and solids

**Check the math and geometry independently.** A valid solid can have a bad gradient, and an accurate gradient can point toward an invalid solid.

- Test position and normal derivatives in [the Torch bridge](../python/solidgrad/autograd.py) against central differences over several step sizes. Then check the rendered loss separately. Cover dimensions, pose, fillets, Boolean seams and the failures from milestone 1.
- Compare smooth cases only where topology, sample correspondence and visibility remain stable. Record discontinuities separately. Put a minimal regression test around each confirmed defect.
- Build independent OpenCASCADE reference parts from the same dimensions. Compare solid validity, volume, boundary distance, cavity preservation and STEP round trips across scales and Boolean operand orders. Include shallow curved intersections. Return an explicit error for uncertified cases.
- Reproduce the [31 flagged visual-mesh triangle indices](https://github.com/lassiiter/inverse-differentiable-renderer/blob/e25b153c5512f2876a5d72a8fbe9ac59260e274d/docs/results/layer1_stage2a.md) on the bracket and determine which represent actual intersections, adjacency or audit errors.

**Exit when** all supported smooth cases pass predeclared absolute and relative tolerances, every reference solid passes its dimensional and validity checks, and every unsupported case fails explicitly. Publish the tested operation matrix and limit OpenCASCADE comparisons to those cases.

## 3 — Improve convergence before optimizing speed

**Make the next accepted step more useful.** Use separate development shapes and perturbations for tuning. Freeze the evaluation set and configuration before the timed comparison.

- Compare the current Adam baseline with normalized parameters, a pose-first warm start and [TrustRegionAdam](../python/solidgrad/optim.py). Change one factor at a time. On invalid proposals, restore the last valid state, shrink the step and log the cause.
- If traces show correlated parameters or oscillation, test damped Gauss–Newton on a small residual set. If silhouettes hide depth or curvature, test added views or normal-based shading as a separate experiment. Keep the primary comparison silhouette-only.
- Compare error after equal numbers of accepted steps, rejection rates per proposal and time to a fixed accuracy target. Include failures in the results.

**Proposed exit criterion** — On development cases, reduce median 3D error by at least 15% at a fixed accepted-step count versus the original SolidGrad Adam baseline, with no drop in valid completion rate. Freeze the simplest configuration that qualifies. If none qualifies, revisit the failure traces.

## 4 — Prove the advantage at equal wall time

**Optimize measured bottlenecks, then rerun the original decision test.**

- Profile CAD rebuild, tessellation, upload, rasterization and backward separately. Prioritize the largest cost. Consider incremental evaluation of unchanged features only after verifying cached and fresh geometry and gradients agree. Preserve capture identity, parameter, topology and tessellation checks.
- Run SolidGrad autograd, SolidGrad DirectFD, SolidGrad SPSA and CadAssembly where supported. Match inputs, parameter bounds, renderer, loss and time limits. Give DirectFD the same applicable solver improvements. Run one CUDA job at a time on the 8 GB RTX 2080 SUPER.
- Use the original eight shapes at 10 and 25 seconds. Select the best in-budget image-loss iterate, then score bidirectional 3D Chamfer in millimeters with 50,000 samples per surface. Report per-shape differences, failures, coverage and timing. Keep additional seeds as robustness checks, with each shape counted once in the primary test.

**Required exit criterion from the handoff** — At 25 seconds, SolidGrad autograd must beat SolidGrad DirectFD on median paired 3D Chamfer with a two-sided exact Wilcoxon p < 0.02. The 10-second result is secondary. If the gate fails, retain CadAssembly and publish the failure analysis. Do not advance on a favorable subset.

## 5 — Validate real models and decide whether to switch

**Run the complete user workflow with blind authoring and held-out evaluation.**

- Compare both engines on the bowl, mug, cracker box, soup can, mustard bottle, power drill, large clamp and scissors, plus the hinged laptop and two-joint desk lamp. Supply identical calibrated views and neutral instructions. Save the first authoring attempt and score it before any repairs.
- Measure held-out silhouette overlap, laser and depth-reference surface error, total fit and export time, joint-frame accuracy and collisions through motion. Compare silhouette-only fitting with shaded normal-based fitting separately on the bowl and mug.
- Change a dimension by +10%, rebuild and reimport STEP. Compare the rendered and exported surfaces. Check self-intersections, USD validity, URDF/MJCF inertia agreement, drop, grasp transfer and cavity retention where applicable.

**Decision rule** — Require milestone 4, at least 7/8 valid first attempts on static objects, matched laser error no worse than CadAssembly, and valid exact STEP exports for all eight static objects without mesh fallback. Report both mechanisms individually. As an additional rollout safeguard, require working edits and no unresolved geometry or simulation failures on any workflow being enabled.

| Evidence | Release decision |
| --- | --- |
| All requirements pass | Make SolidGrad the default behind a reversible backend setting. Retain CadAssembly for rollback. |
| Failures are confined to identifiable operations | Enable SolidGrad only for verified workflows. Publish unsupported cases and regression tests. |
| Accuracy or robustness remains inconsistent | Keep CadAssembly as the default and route the dominant failure back to the relevant milestone. |

## Evidence required at every milestone

Save a JSON record and a readable Markdown report in the inverse renderer's `docs/results/` directory. Include both Git revisions, wheel hash, hardware, commands, configuration, seeds, per-object outcomes, exclusions and links to raw traces. Pair each fix with a failing reproduction and a passing rerun. Keep tuning runs separate from decision runs. The milestone 3 target and rollout safeguards are planning proposals. The benchmark results above are historical measurements.
