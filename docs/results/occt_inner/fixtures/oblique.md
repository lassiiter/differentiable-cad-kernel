# Oblique extrusions with circular edges

See the [ruled panel fix](oblique_fix.md) for the follow-up and inverse tests.

On [build 115](annulus_fix.md) the explicit vector (4, 3, 12) produced a valid STEP solid for a 40 × 30 plate with a 6 mm circular hole. The volume was 12967.43375 mm³. The [OCCT comparison](oblique_split115.json) and exact section integral both give 13042.83197 mm³. The cylindrical wall is wrong even though the file opens. The largest imported tolerance was 0.459 mm. For a more steeply slanted rounded plate the volume discrepancy reached 8.2%.

Translation of the top section in its plane preserves volume. At (0, 0, 12) the derivative of volume with respect to X displacement instead reached 182.4 mm² for the bored plate. Both straight-sided controls passed. All eleven other cases failed at least one check. Two failed during construction because closing the already closed two-arc circle introduced a zero-length third segment.

## Reference control

The [driver](../../../../validation/occt_inner/oblique.py) extrudes OCCT wires independently of the native sketch. It checks volume against section area times absolute normal displacement and centroid against the planar centroid plus half the full vector. The lateral area integrates the length of the cross product of the extrusion vector with the section tangent. A full circle contributes its radius times the integral of √(dz² + (dx cos θ + dy sin θ)²) over a turn. The four rounded corners together use the same integral. The [commands](oblique_commands115.json) run from the CAD root with CPU float64.

The [original whole-circle reference](oblique_solid115.json) also has an integration error. At (15, −16, 6), OCCT's default area for the sharpest lean differed from the separate tangent integral by 0.13323 mm². Replacing each circular edge with equal circular subarcs of at most 45° before extruding in OCCT gave agreement within 3.64e−12 across all 13 references over volume, area and centroid, in their respective units. These are independent circular curves constructed through three points per subarc. The subdivision changes the reference topology and keeps the geometric circle. Both versions failed on the same eleven native cases.
