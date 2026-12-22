# Benchmark summaries

These studies measured the core that `solidgrad-kernel` replaced in December 2026. Current
results are in the [design record](../architecture/new-core.md).

- [Coverage and limitations](kernel-status.md)
- [Architecture acceptance and A6 scope](architecture-acceptance.md)
- [A0 architecture baseline](architecture.md)
- [A1 through-cut rim correspondence](through-cut-rims.md)
- [A1 shared-tool history](shared-tool-history.md)
- [A2 shared B-rep compatibility](brep-compatibility.md)
- [A3 local motion of a through-cut rim](rim-motion.md)
- [A3 from program parameters to through-cut rims](rim-parameters.md)
- [A4 shared reverse pass over rim positions](shared-rim-pass.md)
- [A4 continuous plate moments and joint rim loss](plate-moments.md)
- [A4 frozen plate positions, replay and joint loss](frozen-plate.md)
- [A5 all-edge box fillet history](fillet-history.md)
- [A5 box fillet motion, near contact and paired costs](fillet-motion.md)
- [A5 box fillet closure, material replay and optimizer checks](fillet-replay.md)
- [A5 bore seam validity and fillet tangency constraints](motion-validity.md)
- [A5 construction order, placement and slot gradients](construction-order.md)
- [A6 continuous centroidal inertia for slots](plate-inertia.md)
- [A6 recorded face ownership for slot inertia](slot-history.md)
- [A6 shared reverse pass for continuous inertia](inertia-reverse.md)
- [A6 reserved slot inertia confirmation](inertia-confirmation.md)
- [A6 exact changes of slot support](slot-support.md)
- [A6 short circular walls at a slot opening](slot-strips.md)
- [A6 translated slot closure](slot-closure.md)
- [A6 signed volume and distant slot construction](slot-volume.md)
- [A6 rotation of distant split arcs](slot-meridian.md)
- [A6 weighted inertia for translated stock](slot-stock.md)
- [A6 centroidal inertia before final translation](slot-centroid.md)
- [A6 tilted slot mesh closure](slot-tilted-mesh.md)
- [A6 tilted slot angular motion](slot-tilted-spin.md)
- [A6 tilted slot fresh layout stability](slot-tilted-layout.md)
- [A6 distant operand-first slot construction](slot-distant-construction.md)
- [A6 operand-first and pre-rotation distant centroidal inertia](slot-operand-inertia.md)
- [A6 continuous centroidal inertia for certified drilled plates](drilled-plate-inertia.md)
- [A6 shared reverse pass for certified drilled-plate inertia](drilled-inertia-reverse.md)
- [A6 distant tilted drilled-plate mesh closure and motion](drilled-distant-mesh.md)
- [A6 short transverse arcs and translated plane origins](slot-short-arcs.md)
- [A6 STEP trim closure on adjacent faces](slot-trim-closure.md)
- [A6 opposite cap frames and signed face contributions](slot-cap-frames.md)
- [A6 STEP placement, physical copies and compound inertia](slot-placement.md)
- [A6 shared cap circles and translation error](slot-stations.md)
- [A6 tilted cylinder orientation](cylinder-orientation.md)
- [A6 translated slot inertia and signed volume](slot-frame.md)
- [A6 narrow cylindrical STEP faces](slot-step.md)
- [A6 slot exits on straight and circular walls](slot-mixed.md)
- [A6 peak memory during slot replay](slot-replay-memory.md)
- [A6 wider edits and slot mesh correspondence](slot-replay.md)
- [A6 side exits at a circular sketch junction](slot-junction.md)
- [A6 transverse slot cuts, derivatives and STEP](slot-notch.md)
- [A6 side-wall construction failures and analytical controls](slot-wall.md)
- [Shallow cone motion](shallow-cones.md)
- [Comparison with differentiated Open CASCADE](adocct.md)
- [Reproduction steps](../../validation/README.md)

The [previous results tree](https://github.com/lassiiter/solidgrad/tree/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results)
preserves original links and commands. The [benchmark archive](https://github.com/lassiiter/solidgrad-benchmarks/tree/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714)
contains the research files and [SHA-256 manifest](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714.sha256).
The historical name `dcad` refers to SolidGrad at the tested revision.

For new work, summarize the workload, baseline, numerical thresholds, results,
cost, limitations and tested revision. Include the evidence commit and
reproduction command. Retain failures and distinguish an archived replay from
a fresh evaluation of the current kernel.
