# Polygon extrusion baseline

On `0055fe39`, 48/48 original and edited STEP imports give one valid
solid with the expected wires. Two of 24 starting meshes are open.
Both have a notched outline and two aligned square holes. None of
the 24 programs propagates all first derivatives analytically. The
[raw report](narrow-web/polygon-baseline.json) includes all 1,032
signed edits. Running the same screen with the pre-web extension
from `09e5272e` gave identical rows. These are development cases.

## Mesh closure first

For each profile take six variants with both signs of depth,
reversed loops, axial and oblique directions, a varying sketch
frame and final rotations. Each rectangular profile has nine
parameters. Adding a notch gives ten. One or two holes use 12,
with a shared half-side length and one center parameter. The
[generator](../../scripts/validate_polygon_extrusion.py) lists
all 24 parameter vectors and windings. Positions are in mm,
rotations in degrees. Use f64 capture at 32 segments and change
each parameter separately by ±1e-5 and ±5e-6 in its own units.

| Profile | Closed bases | Edits passing all mesh tests | Invalid fresh | Invalid replay | Layout changes |
| --- | ---: | ---: | ---: | ---: | ---: |
| Rectangle | 6/6 | 216/216 | 0 | 0 | 0 |
| Notched | 6/6 | 240/240 | 0 | 0 | 0 |
| Notched, one hole | 6/6 | 161/288 | 0 | 0 | 127 |
| Notched, two holes | 4/6 | 12/288 | 91 | 96 | 196 |
| Total | 22/24 | 629/1,032 | 91 | 96 | 323 |

Failure columns overlap. Every edit returned a fresh mesh and a
replay. Each pass requires both to be closed with unique opposite
directed edges, positive volume, positive triangle agreement with
all corner normals, equal signature and mesh layout and errors
below 1e-7 for positions and split normals. The 96 invalid replays
came from the two open bases. No replay raised an error on those
cases. Do not infer closure from successful capture or replay.

For example, in stock 18 the upper cap at Z = 9 has three exposed
edges along Y = 0.2. They run between X coordinates 1.9, 3.5, 7.9
and 9.5. One opposite edge runs from 9.5 to 1.9. The bottom cap
has the same mismatch on Y = 1.8. All corners agree with the
surface normals. Signed volume is correct at 552.16 mm³. There
are 56 triangles for 28 vertices, four short of the 60 required
for a closed connected orientable mesh of genus two. See
`unpaired` in rows 18 and 19.

The general planar [cap triangulator](../../crates/vcad-kernel-tessellate/src/lib.rs)
calls Earcut and then `conform_planar_bridges`. The latter looks
for a single split point with both subedges already exposed.
The observed chain has two interior points and needs a longer
path. Investigate splitting at the ordered intermediate vertices
while preserving all boundary edges and orientation. Also check
ordinary f32 output, extra holes and adjoining faces. Separately
investigate layout switches on otherwise valid caps.

## Exchange and derivatives

Increase width by 0.2 mm and absolute depth parameter by 0.2 mm
for the edited STEP check. Compare OpenCASCADE volume and centroid
with signed rectangle decomposition of the sketch. Multiply area
by the absolute projection of the extrusion vector on the normalized
sketch normal. The centroid is the embedded sketch centroid plus
half the vector, followed by the two rigid rotations. Maximum
relative volume error was 6.67e-16 and maximum centroid error was
4.64e-15 mm.

The reference volume gradient uses complex steps of 1e-20 on
that formula. The largest absolute component error must stay below
1e-6 in the parameter’s units. Include the two open meshes in
the volume comparison only as diagnostics.

| Local probe size | Volume gradient passes | Worst component error | Local probes | Full fallback parameters |
| ---: | ---: | ---: | ---: | ---: |
| 1e-4 | 14/24 | 1.87e-6 | 210 | 0 |
| 1e-6 | 24/24 | 1.01e-7 | 210 | 0 |
| 1e-8 | 2/24 | 1.00e-5 | 210 | 0 |

At the default probe size the 12 stocks with stable correspondence
also passed forward velocity, position and normal pullback checks
against fresh and frozen central differences. Largest error was
9.72e-10. The remaining 12 could not support an indexed comparison
over every direction and are excluded from that derivative claim.
The [next protocol](../kernel-targets.md#polygon-extrusion-and-cap-closure)
separates mesh repair from analytical propagation. Keep seed
921463 unused until a candidate commit.

## Reproduce

Use the [same release builds and CPU environment](narrow-web.md#reproduce).
Both commands below return nonzero on this baseline. Run them
separately, keeping the JSON. To compare with the previous build,
repeat with `PYTHONPATH="$PWD/$d/baseline/pkg"` and another output
path, then compare the two `rows` arrays.

```bash
python scripts/validate_polygon_extrusion.py "$d/polygon-baseline.json"
python scripts/check_polygon_extrusion.py "$d/polygon-baseline.json"
```
