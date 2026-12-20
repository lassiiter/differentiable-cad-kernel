# Renderer integration after deterministic extrusion edge pairing

All six reproducers passed on [kernel 54bcdcc6](replay.md). The [checked summary](integration_report210.json) pins the native extension in `target/occt_inner/pkg210` to SHA-256 `275787ead83e80eb5ff297dc1d0ed0e429a93ba99613f14874e23345e0b11591`. Run the [build](replay_commands210.json) and [integration commands](integration_commands210.json) from the CAD root on CPU. The short edge uses a cached external program identified by digest in the commands.

| Case | Result |
|---|---|
| [0.05 mm tangent side](stub_native210.json) | 55 vertices. All five derivatives of mean squared vertex coordinates matched fresh differences at two steps within 3.96 × 10⁻⁸. |
| [Shoulder with post](crest_fixed210.json) | One valid solid. Two-way sampled boundary distance to the OCCT control below 4.50 × 10⁻¹⁴ mm. |
| [Jar](jar210.json) | All eight cases and 16 gradient probes passed. The square hollow jar at height 105 mm measured 401383.654044 mm³. |
| [Revolved taper](step_repeat210.json) | One digest across 32 exports. The unique file passed OCCT geometry checks. |
| [Cone](bindings211.json) | The mean radius derivative matched (96/194, 96/194, 0) within 1.51 × 10⁻¹³. Position and split-normal projections passed at both central steps. |
| [Five-ring loft](loft_points210.json) | The original 160 material points gave (27018.2399913, 7190.1757402, 125915.627528) in float64. At both 16 and 32 points per ring, both dtypes passed the original-point test and the separate [full mesh test](loft_objective210.json). |

The loft objectives differ because the tessellator adds vertices. The [earlier report](integration119.md) explains the closed form and matching procedure.

## Python type coverage

The [original binding check](bindings210.json) exited with status 1. The cone probe passed, but the stub lacked `CaptureHandle.distance_samples`. The [corrected declaration](../../../../python/solidgrad/_solidgrad.pyi) brings the names, argument lists and defaults of all 35 public members checked by the [signature comparison](../../../../validation/occt_inner/bindings.py) into agreement. No native change was needed.

The [box probe](distance_stub211.json) calls the method using the keyword `points`. Each point requires three coordinates. The returned list contains a tuple per point with signed distance, three vertex indices, three barycentric weights and an optional point gradient. The three probes project to (0, 1, 2). Exterior and interior gradients both equal (−1, 0, 0). The on-face sample returns `None` for its gradient. An empty batch returns an empty list.
