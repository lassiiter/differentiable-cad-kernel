# Local edits to a blind hole in round stock

Use `stock.blind_drill(tool)` to keep the entrance grid refined when
fitting the floor or lateral position of one transverse hole. It
passed all 48 [previous sampling switches](shallow-motion.md#sampling-thresholds-remain).
The same 48 edits still require fresh captures with `stock - tool`.
Keep ordinary subtraction for lower cost or more general cuts.

## Example

```python
import dcad as dc
import torch

m = dc.Model()
offset = m.param("offset", 0.)
floor = m.param("floor", -4.25)
stock = m.cylinder(5., 16., segments=48)
tool = m.cylinder(1.5, 10.+floor, segments=48).translate(0., 0., -10.)
tool = tool.rotate(0., 90., 19.).translate(0., offset, 8.)
p = m.compile(stock.blind_drill(tool))
theta = p.initial_theta(dtype=torch.float64, requires_grad=True)
v, triangles, _, _, _, meta = p.forward_with_normals(
    theta, circle_segments=48, height_segments=1,
    mesh_dtype=theta.dtype, retain_handle=True)
a, b, c = v[triangles.long()].unbind(1)
volume = (a*torch.cross(b, c, dim=1)).sum()/6.
gradient, = torch.autograd.grad(volume, theta)
step = meta.handle.export_step_bytes()
print(float(gradient[1]), len(step))
```

Here the side entrance is at negative x. Increasing `floor` moves
the end of the tool further into the bar. The mesh volume slope
is about −7.06833 mm². The continuous value is −π × 1.5² mm².

The new operation requires two simple cylinders, an interior floor,
one certified opening and room for the stock wall. It refuses a
through cut, a disjoint cutter, repeated drilling and the narrow
region within four stock angular pitches of tangency. Check the
signature and `same_mesh_layout` before using an indexed loss.
Reject a stale capture on a topology change. A fixed entrance
grid does not guarantee a fixed mesh for arbitrary edits.

## Why the mesh changed

The [adaptive policy](../../crates/vcad-kernel-booleans/src/pipeline/transverse.rs)
adds samples below a projected depth of half the tool radius.
It also moves the refined portion of each cap as the tool moves
sideways. These decisions change the triangulated volume even
when the solid varies smoothly. A numerical difference across
the switch divides that discretization jump by a very short step.
The derivative of each mesh in isolation can still be accurate.

The explicit operation uses the same exact Boolean and analytical
surface provenance. It subdivides the entrance half of each stock
cap into 24 intervals per original chord, uses eight times the
ordinary opening resolution and four times the floor resolution.
It keeps the usual shallow-cut ratio of two rim intervals to one
floor interval. The [strip triangulator](../../crates/vcad-kernel-tessellate/src/lib.rs)
uses the bracket between the cap intervals as a reference for
ordering samples, including at both tips. It still checks physical
visibility. The operation has its own signature marker so a
plan cannot silently switch policies.

## Evidence

The [protocol](../kernel-targets.md#local-sampling-stability-for-blind-cuts)
uses f64 positions and split normals, 48 circle segments, one
height interval, millimetres and both tool orientations. Compare
two independent builds and replay each endpoint from the other.
Require identical signatures, layouts, triangle indices and
normal indices, valid oriented closed meshes and replay error
below 10⁻⁷. These indices test correspondence within each
program. They do not provide persistent CAD face names after
history changes.

| Original pairs | Same layout, adaptive → fixed | Largest absolute mesh volume change, mm³ | Fixed central slope error, median / worst |
| --- | ---: | ---: | ---: |
| Depth | 0/32 → 32/32 | 0.022635 → 0.00007068 | 0.00360% / 0.00361% |
| Lateral | 0/16 → 16/16 | 0.002042 → 0.00000454 | 0.135% / 0.248% |

The changes above include the physical edit. For stock radius
`R`, tool radius `r` and offset `y`, the remaining volume rate
for the floor is `−πr²`. The lateral rate follows by integrating
the derivative of the stock half chord over the tool disk.
For `s = y + r sin(t)`, integrate
`2r² cos²(t) s / sqrt(R² − s²)` from −π/2 to π/2 and divide
by the cosine of the tilt. This reference uses no mesh samples.
Both central rates and endpoint autograd rates must agree to 1%.
The [regressions](../../tests/test_blind_drill.py) also check
three position velocities and reverse position and normal
contractions against same-plan and fresh differences at 10⁻⁶.

| Fixed-grid checks | Pairs passed | Worst central relative error |
| --- | ---: | ---: |
| Original `h` of 10⁻⁶ and 5 × 10⁻⁶ mm | 48/48 | 0.248% |
| Both steps divided and multiplied by ten | 96/96 | 0.248% |
| Neighbouring centres at ±0.002 and ±0.02 mm | 96/96 | 0.802% |
| Depth seed 882527, 16 draws, both axes and steps | 64/64 | 0.00414% |
| Extra inclined lateral screen, seed 882611, `h = 5 × 10⁻⁵` mm | 23/24 | 3.153% |
| Same 24 locations at both original steps | 48/48 | 0.681% |

For the first 304 pairs, all 608 replays agreed to 7.11 × 10⁻¹⁵ mm
in position and 1.25 × 10⁻¹⁵ in normals. Peak floor slope error
was 0.00414% and peak mesh volume error 0.0146%. No endpoint
required a local probe or full seeding fallback. The [96 size
cases](blind-sampling/g5.json.gz) passed, including the short
walls at 0.001 mm clearance. Peak radius slope error was 0.0946%.
All [84 alignment cases](blind-sampling/a5.json.gz) passed
mesh checks and OpenCASCADE STEP reimport. Maximum relative
STEP volume error was 4.16 × 10⁻¹⁴ and opening support residual
3.27 × 10⁻¹⁰ mm. The same size, alignment and threshold
observations on ordinary subtraction match the previous binary
exactly, including rejection of every stale plan.

## Remaining switch

[Inclined case 10](blind-sampling/lateral5.json.gz) has radius
4.666588 mm, tool radius 1.488432 mm, offset −0.203207 mm
and tilt 23.4993°. The positive lateral extremum comes within
0.0000307 mm of a refined cap station. The larger edit crosses
that station. The [wall partition](../../crates/vcad-kernel-booleans/src/cyl_band.rs)
selects existing cap nodes just outside the opening to avoid
T-junctions. The mesh changes from 6316 to 6318 vertices.
Both solids remain closed and both endpoints have accurate
local rates. The cross-switch central rate is −0.333486 mm²
against −0.344340 mm². Both replay routes reject both directions
with `TopologyChangedError`. All four smaller replays here pass.
This additional screen remains open. Neither seed is held out
for future evaluation.

## Failed candidates

* Keeping the shallow resolution throughout fixed all 48 layouts
  but missed 12 lateral slopes. Doubling the density missed four.
  Peak relative errors fell from 2.685% to 1.144%.
* `6bfa6ad1` passed all 48 original pairs and then all 64 reserved
  depth pairs. Its sparse floor left 20 open meshes and one
  orientation error in 96 size cases. Four larger lateral pairs
  changed ten triangles each at the tips. The signature survived
  those changes, while layout comparison correctly detected them.
  Peak position replay error was 0.0073841 mm.
* Increasing the floor density resolved the short-wall cases.
  `5331177e` also applies the reference ordering to the two end
  intervals. All original, neighbouring and scaled cases pass.
  The repeated depth seed is regression evidence after this repair.

## CPU cost

The fixed grid cost about 7.4× as much for a shallow capture and
12.2× for an ordinary one on this CPU. Each row combines ten
warm observations, five per tool orientation, after one initial
run per program. The [timing driver](../../scripts/time_blind_sampling.py)
shuffles programs per repetition. Times in ms are median / maximum.
Capture includes positions, split normals and the retained handle.
Reverse differentiates a position and normal loss. STEP writes
the captured shape to memory.

| Build and depth | Vertices | Capture | Reverse | STEP |
| --- | ---: | ---: | ---: | ---: |
| Prior adaptive, shallow | 1144 | 21.99 / 22.56 | 3.09 / 4.07 | 1.66 / 1.73 |
| Current adaptive, shallow | 1144 | 21.57 / 22.98 | 2.96 / 3.24 | 1.69 / 1.99 |
| Fixed, shallow | 6496 | 160.02 / 249.64 | 18.17 / 19.55 | 8.86 / 10.19 |
| Prior adaptive, ordinary | 493 | 13.19 / 13.59 | 1.81 / 2.74 | 1.24 / 1.30 |
| Current adaptive, ordinary | 493 | 13.17 / 34.28 | 1.82 / 5.95 | 1.28 / 1.46 |
| Fixed, ordinary | 6496 | 160.65 / 255.45 | 17.92 / 22.31 | 8.92 / 10.63 |

Peak RSS for the separate prior, current adaptive and fixed
processes was 698.0, 700.4 and 711.1 MiB including the interpreter
and libraries. These are local measurements. The added cost is
the main reason the feature is opt-in.

## Reproduction

Use the [CPU environment](../../README.md#cpu-quick-start) with SciPy.
Build `0b4b4223` separately for the old controls, then `5331177e`
with the scripts and tests at `d6ad1183`. See the
[manifest](blind-sampling/manifest.json) for extension hashes,
revisions, logs, intermediate experiments and raw measurements.
Use separate interpreters for each binary. Keep Cargo tests and
Maturin builds sequential because they share build products.

```bash
export RAYON_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
maturin develop --release --locked --uv
sha256sum python/dcad/*.so
cargo test --release --locked --no-fail-fast -j 2
python -m pytest -q -rs tests
d=target/blind-sampling
mkdir -p "$d"
# Run in the baseline environment, using the new scripts.
python scripts/probe_floor_sampling.py "$d/old-grid.json"
python scripts/probe_shallow_alignment.py "$d/old-alignment.json"
python scripts/time_blind_sampling.py "$d/old-time.json"
# Switch back to the final build.
python scripts/probe_floor_sampling.py "$d/adaptive-grid.json"
python scripts/probe_shallow_alignment.py "$d/adaptive-alignment.json"
python scripts/probe_blind_sampling.py "$d/adaptive.json" original --adaptive
python scripts/probe_floor_sampling.py "$d/g5.json" --fixed
python scripts/probe_shallow_alignment.py "$d/a5.json" --fixed
python scripts/probe_blind_sampling.py "$d/trial5.json" original
for group in steps neighbors reserved lateral smaller
do
  python scripts/probe_blind_sampling.py "$d/${group}5.json" "$group"
done
python scripts/time_blind_sampling.py "$d/fixed-time.json" --fixed
python scripts/time_blind_sampling.py "$d/current-time.json"
# Include the archived intermediate failures for the historical checks.
cp docs/results/blind-sampling/{trial1,trial2,trial3,trial4,steps,neighbors,reserved,g3}.json.gz "$d/"
python scripts/check_blind_sampling.py "$d"
python scripts/check_blind_sampling.py docs/results/blind-sampling
```

Rust passed 1196 tests with four ignored. An earlier run lost
doctest build artifacts during concurrent extension builds.
The sequential rerun passed. Python passed 576 with 13 optional
joined tests and five GPU tests skipped. The final focused run
passed 34 tests including a disjoint cutter test added after
suite collection. The study covers CPU geometry and local
derivatives. It does not measure downstream fitting or establish
parity with another kernel.
