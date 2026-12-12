# A post on an extruded shoulder

The renderer's [literal program](crest_commands106.json) now exports [one valid STEP solid](crest_fixed106.json) on the CPU. The 5 mm radius post overlaps the top of the base by 1 mm. The imported volume of 48,278.615129775855 mm³ differs from the independent OCCT construction by less than 3e−11 mm³. Bidirectional boundary samples agree within 4.50e−14 mm. The [previous build](crest_fixed104.json) raised a watertightness fallback.

## Reproduction and cause

Use the CAD root with `PYTHONPATH` pointing at `target/occt_inner/pkg106`. The Windows Python 3.12 extension has SHA-256 `4c0c0bc73e32252c54a3492938e4d6334cea852fd4c5835d658b8731efe77678`. Commands `rc104` and `rc106` include the original parameter-free program and independent import checks.

The shoulder's arc ends at X = −8 mm. The leftmost point on either circular post cap is at −5.5 mm. The infinite planes of those caps still intersect the cylinder carrying the shoulder. [The traces](crest_report106.json) show an extra split of the curved wall at Z = 35 mm and two pieces of the post cap at 40 mm. Six directed edges were open. Before intersecting those supports the kernel now tests whether the disk and cylinder project onto strictly disjoint intervals along the common perpendicular of the cap normal and cylinder axis. The calculation uses a proven angular interval for a rectangular strip and otherwise the full cylinder. Nearly parallel axes bypass this test.

## Checks and remaining derivative error

The [driver](../../../../validation/occt_inner/crest.py) constructs a separate OCCT reference from a box intersected with a transverse cylinder, a rectangular foot and a post added without overlap. An independent calculation integrates the section width and first moments. [All five earlier unions](crest104.json) failed. [All five new unions](crest106.json) passed STEP, mesh and boundary checks. They cover reversed operands, 0.05 mm clearance, a taller shoulder and a 31° rotation before joining. Maximum relative STEP volume error was 4.53e−16. Maximum sampled boundary distance for these parameterized models was 2.23e−14 mm.

The gradient check still fails for the shoulder height in each model at both finite difference steps. The other 50 of 60 probes passed. This build addresses export geometry. Use the numerical records for the derivative limitations. The regression set includes [eight jars](jar106.json), [20 port operations](ports106.json), [four rounded plate cases](rim_density106.json), [five filleted plate cases](bores106.json), [four mixed profiles](mixed106.json) and the 27-operation survey. The release suite passed 1,028 Rust tests with five ignored and 28 selected Python tests.
