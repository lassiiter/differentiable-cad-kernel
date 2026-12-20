# Rotation across a shared cylindrical edge

The [four-variable slot screen](arc-phase/after/pose.json.gz)
passes 85 of 160 derivative pairs, up from [75](arc-phase/before/pose.json.gz).
All 85 pairs with stable triangle indexing now pass. Of the
75 with changed indexing, 12 still exceed the derivative tolerance
on the frozen plan. Count every one of those 75 as a failure.
The [full gate](../kernel-targets.md#native-motion-of-line-and-arc-extrusions)
remains open and seed 973417 remains unopened.

## What determines the angular velocity

Two quarter arcs on the same cylinder can share an axial edge.
Their implicit constraints do not determine sliding along the rim.
The [topology trace](arc-phase/trace99.log.gz) shows that only
one of the two cylinder frames begins at the shared edge. The
other starts at the preceding line junction. Using the lower
surface index as a tie breaker picked that earlier frame.
The [previous diagnostic](arc-seeding.md#measurements) found a
missing 0.0174533 mm/degree at radius 1 mm.

The [carry row](../../crates/solidgrad-diff/src/seam.rs) now
selects the frame whose zero angle coincides with that edge.
Require two matching cylinders, a unique zero-angle witness
and a reciprocal axial edge shared by their outer loops. This
decision depends on geometry and topology alone. Forward motion
and the transpose use the same row. The [seed conversion](../../crates/solidgrad-core/src/seed.rs)
retains axial rotation at a marked sketch arc's reference seam.
Other material stations on an intact arc still interpolate from
its endpoints. A cut keeps the existing separate rates for the
Boolean sampling grid and its reference seam. There is no change
to the tessellation, the Boolean build or the export path.

The [first attempt](arc-phase/first.patch.gz) walked around
the vertex using twin links. It had the same slot scores as
the final version. On a half-disk cut, the [vertex trace](arc-phase/asym/log.gz)
shows an unpaired cap edge can stop that walk before the upper
endpoint reaches the shared generator. The final version checks
the two candidate wall loops directly. Of [nine rotation tests](../../tests/test_arc_phase.py)
the [baseline](arc-phase/base99.log.gz) passed zero,
the [first attempt](arc-phase/test99.log.gz) passed six and the
[final build](arc-phase/test992.log.gz) passed all nine. The
three cut checks are local to the shared edge. See below for
the separate solid accuracy failure.

## Development results

The [checker](../../scripts/validate_arc_phase.py) verifies every
probe endpoint and preserves all previous passes. An error failure
means a measured error of at least 10⁻⁶. When indexing changes we
cannot check a full fresh derivative and retain only the available
comparisons. A pair requires both signs, all seven errors within
tolerance, valid geometry, matching indexing and replay.

| Measurement | Before | After |
| --- | ---: | ---: |
| Tool pairs with four variables | 19/80 | 21/80 |
| Cut pairs with four variables | 56/80 | 64/80 |
| Pairs with excessive derivative error | 36/160 | 12/160 |
| Pairs with changed indices | 75/160 | 75/160 |
| Complete four-variable programs passing the motion script | 1/16 | 2/16 |
| Two-variable pairs | 52/96 | 52/96 |
| Programs free of numerical seeds | 16/16 | 16/16 |
| Correct junction velocities | 512/512 | 512/512 |
| Original and finer radius sweeps | 41/41 and 42/42 | 41/41 and 42/42 |
| Near-transition radius cases | 36/40 | 36/40 |

Four near-transition cases still refuse a topology change.
The remaining 12 error failures are angle and mixed probes
at both steps in cases 9, 12 and 13, all unrotated cuts.
The maximum measured error fell from 0.03491 to 0.01745.
The [24 extra cases](arc-phase/after/tilt.json.gz) vary the
split angle, winding, depth sign and reflection after a 25°
tilt. Compare vertex speeds and position and normal pullbacks
to rigid rotation. All [24 previously failed](arc-phase/before/tilt.json.gz)
and all now pass. The maximum absolute error across those
quantities is below 10⁻¹⁶ and frozen differences agree to
within 9 × 10⁻¹¹. These cases are development data.

### Pose invariance

All [80 nominal and edited slots](arc-phase/after/edits.json.gz)
preserve the previous mesh measurements and both STEP records.
All 160 imports pass. Radius and span rates agree with the
baseline to within 10⁻⁸. Exact volume has zero pose slopes.
Shift passes throughout. Angular mesh slopes exceed 10⁻⁷
in 13 cases, down from 14. Edit 71 passes now. Absolute errors
in edits 76 and 77 increased from about 0.00020 and 0.00021 to
0.00027 and 0.00028 mm³/degree. The worst remains 0.000338.

On nominal case 14 the analytical mesh pullback changed from
−0.00023905 to −0.00013660 mm³/degree. Fresh and frozen
differences both give −0.00013656. Case 10 stays at
−0.00023905. Both mesh derivatives agree with numerical checks.
Both violate the exact invariant.

### Half-disk cuts

The [independent geometry check](arc-phase/after/dshape.json.gz)
uses a 1.7 mm radius half-disk, split at 39°, 90° or 123°,
rotated by −21°. All 12 standalone STEP imports at signed depths
±5 mm agree with closed form and CadQuery. Subtracting the tool
from 12 × 10 × 10 mm stock gives six valid imports, including
retained exports. All six exceed the relative volume gate of 10⁻⁶
by about a factor of ten. The excess volume is 0.01167–0.01184 mm³.
These failures also occur on the [baseline](arc-phase/before/dshape.json.gz).
The reference volume is 10(120 − π × 1.7² / 2) mm³.

For the 90° split the [imported cylinder edges](arc-phase/edges99.log.gz)
are lines. The [native trace](arc-phase/walls/log.gz) shows
endpoints on the diameter at radius 1.6990793817 mm. In a
[diagnostic without endpoint welding](arc-phase/walls/no_weld2.log.gz)
the cylinder keeps 1.7 mm while the wall also contains the
shorter chord intersection. Turning off the
[whole coarse repair](arc-phase/walls/no_weld.log.gz) has the
same effect there. The [pre-weld links](arc-phase/endpoints/log.gz)
show why the existing preference for a paired endpoint cannot
break the tie. The approximate point belongs to a paired
subdivision of one cap support. The exact one belongs to a
paired axial edge between two different supports. Disabling
welding leaves separate endpoints and is unsuitable as a fix.
Preserve exact wall intersections when they can be distinguished
from chord approximations. Check topology, STEP and derivative
accuracy together.

## Cost and tests

The [first run](arc-phase/time99.log.gz) and [reverse run](arc-phase/repeat99.log.gz)
use the two-variable screen and eight measured repetitions per
program in shuffled order after a warmup. Medians in milliseconds
use 64 measurements per cell. Logs include p95 and maxima.

| Model | Call | Before | After | After repeat | Before repeat |
| --- | --- | ---: | ---: | ---: | ---: |
| Tool | capture | 0.663 | 0.695 | 0.727 | 0.693 |
| Tool | replay | 0.155 | 0.164 | 0.161 | 0.160 |
| Tool | backward | 0.667 | 0.707 | 0.716 | 0.701 |
| Cut | capture | 11.113 | 11.207 | 10.744 | 10.901 |
| Cut | replay | 10.618 | 10.221 | 10.234 | 10.645 |
| Cut | backward | 1.362 | 1.454 | 1.434 | 1.393 |

Process peak RSS in column order was 700.0, 698.0, 698.9
and 700.1 MiB, including Python, Torch and CadQuery. Median
backward time rose 2.2–6.1% on tools and 2.9–6.7% on cuts.
Tool capture rose 4.9% in both runs. Cut replay fell 3.7–3.9%.
The two-variable timing screen exercises the new carrier
selection, but does not differentiate the angle. Profile the
additional wall searches separately before attributing the
change to them. Outliers include a 44.9 ms tool backward after
the change and a 66.3 ms cut replay before it.

[Rust](arc-phase/rust992.log.gz) passed 1,203 with four ignored.
The separate [OCCT fixture check](arc-phase/void992.log.gz)
passed all six solids. [Python](arc-phase/suite992.log.gz)
passed 669 with 18 skipped, including five CUDA checks.
The [optional build](arc-phase/joined992.log.gz) passed 24
joined-bore tests. The existing unreachable pattern warning in
`seam_conformity.rs` remains.

## Reproduction

Use [the manifest](arc-phase/manifest.json) for hashes and
versions. Source commits follow some captures. Use the extension
hash to distinguish the binaries. Apply drivers from `148c3d56e`
and `tests/test_arc_phase.py` to all builds. Use native revisions
`43b943328` for `before` and `53c3a0edd` for `after`. For `first`
apply the decompressed [trial patch](arc-phase/first.patch.gz)
to `before`. Use one build directory per revision.

Repeat the [slot commands](arc-seeding.md#reproduction) with
`t=target/round99` and the corresponding stage. Omit timing for
`first`. The archive reuses the previous final slot data for
`before` except for timing. Run the new rotation test on all
three builds. Run the additional shape and tilt measurements
on `before` and `after`. The [tilt script](arc-phase/tilt.py.gz)
is archived with its results.

```bash
python -m pytest -q --tb=short tests/test_arc_phase.py
python scripts/probe_arc_phase.py "$u/dshape.json"
gzip -cd docs/results/arc-phase/tilt.py.gz > "$t/tilt.py"
PYTHONPATH=scripts python "$t/tilt.py" "$u/tilt.json"
```

Use `python scripts/validate_arc_phase.py "$t"` after the two
timing orders, or `python scripts/validate_arc_phase.py docs/results/arc-phase`
to verify the archive. Repeat the same Rust, Python, optional and
independent OCCT tests as in the previous round.

For the diagnostic traces, unpack [the runner](arc-phase/trace.sh.gz)
and the [slot](arc-phase/trace.rs.gz), [half-disk](arc-phase/asym/trace.rs.gz),
[diameter](arc-phase/walls/trace.rs.gz)
or [endpoint](arc-phase/endpoints/trace.rs.gz) source as `trace.rs`
in a separate directory. After the default release tests run
`bash trace.sh DIRECTORY` from the repository root with the
path to the runner. Repeat the diameter binary
`DIRECTORY/tracer/trace` with `VCAD_NO_WELD2=1` or
`VCAD_NO_WELD=1`. Use the first flag for the endpoint trace. For the edge inventory unpack
[edges.py](arc-phase/edges.py.gz) and run it with `PYTHONPATH=scripts`
and `target/round99` present.
