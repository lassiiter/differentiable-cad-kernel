# Bores reaching cylindrical side blends: exact-mode refusal

Muse session 3. This started from round 44 (`c1a76cc0`), addressing
items 1–2 of its [continuation checkpoint](kernel-continuation.md)
and the [bores-meeting-cylindrical-blends protocol](../kernel-targets.md#bores-meeting-cylindrical-blends),
and was rebased onto round 47 (`13c94936`) before submission. Round
45 (`315cb3ae`) meanwhile protected the same two chord failures with
a generator test scoped to recognized rounded stock and a simple
cylindrical tool, and drew seed 596213 as regression data; that seed
was not used here. This change keeps that guard and adds the general
certification behind it: partial loops against any rectangular
strip/band trims, with no provenance or simple-tool requirement.

## Supported domain and acceptance criteria

Stock `(12, W, 8)` mm, all edges rounded at `r`, an axial bore of
radius `b` whose rim crosses the boundary between a flat cap and a
cylindrical side blend (gap `g < 0` in the clearance probe), plus the
general configuration behind it: perpendicular, unequal cylinders whose
analytic intersection loop lies only partially in the two faces'
rectangular trims (a strip blend against a full-band bore wall).

- Exact mode never silently exports the chord-violating solid: a
  partial loop is refused explicitly as uncertified, consistent with
  the earlier exact-mode SSI gates. Correct curved trimming of a
  partial loop remains missing modeling coverage, counted as refusal.
- Clear cuts are preserved, including the `g = +1e-5` mm clearance,
  and wholly-inside loops (a radial hole through a cylinder wall)
  still split as before.
- No tolerance is loosened and no fixture is special-cased: the test
  is a certified subdivision of the analytic loop, not a sample count.
- Best-effort mode is unchanged; it keeps the sampled path and its
  existing fidelity reporting.

## Mechanism

For perpendicular, unequal cylinders the SSI stage returns two sampled
loops (`perpendicular_unequal_cylinders`). The pipeline kept a loop
only when one of 16 stride probes landed in both faces' trims. At
0.0001 and 0.001 mm penetration on 16 mm stock the arc inside the
blend trim is narrower than the probe stride, so both loops were
dropped, no cylinder × cylinder split was recorded, and the cap-plane
circles closed the bore with a straight chord at `x = 2.5` mm. The
result was watertight and analytic, so no fidelity gate fired; its
trim midpoint missed the bore surface by exactly the penetration
depth, and the volume error was 5.03e−6 mm³ at 0.0001 mm (inside the
volume gate) and 1.59e−4 mm³ at 0.001 mm. Deeper penetrations were
already refused, but only incidentally: the probe happened to land in
the arc, the blend split failed, and the cracked result degraded to
mesh. Sampled trimming cannot certify this either way — the loop
polyline's chord sag is about 0.001 mm, larger than the shallower
penetration, so every sample and chord probe can sit outside the
blend trim while the true arc crosses it.

## Change

- `ssi::PerpendicularLoops` exposes the analytic loop evaluator
  `p(φ)` and a Lipschitz bound on `|dp/dφ|`; the sampled loops are
  now generated from the same frame, byte-identical points.
- `bbox::perpendicular_loop_partially_crosses` subdivides `φ`
  adaptively against both faces' rectangular trims (strip or full
  band; other trim families draw no conclusion). An interval is
  pruned when its midpoint margin to a trim rectangle exceeds the
  travel bound, so clearances down to the subdivision resolution are
  proved, not sampled. A loop proved to enter both trims and to leave
  at least one — or to leave a trim while entry stays unresolved at
  1e−10 rad (tangency, sub-resolution clearance, near-pinching loops
  exhausting the subdivision budget) — is a partial crossing.
- The pipeline refuses a partial crossing in exact mode with
  `SsiError::Uncertified { Cylinder, Cylinder }` before recording any
  split for the pair, after the round-45 generator test.
  Best-effort mode does not run either test.

## Evidence

Before, on `c1a76cc0` with the extension rebuilt from that revision:
`probe_rounded_clearance.py --wide` exited 1 (offset −0.001 not ok,
STEP volume error 1.59e−4 mm³; offset −0.0001 accepted with error
5.03e−6 mm³), and `probe_rounded_trim_edges.py` showed two `LINE`
edges at `x = 2.5` with radial error 0.0001 and 0.001 mm.

After: the wide probe exits 0 — all four clear cuts accepted with
STEP volume error at most 4.6e−13 mm³, contact and all eleven
penetrations refused on both capture and export. The narrow
(`W = 10`) probe also exits 0, unchanged. The trim-edge probe now
reports both penetrations refused as uncertified cylinder × cylinder
instead of importing chord edges. Neighboring checks: a radial hole
through a cylinder wall still captures; a union reaching the blend
refuses; varied geometry (`W = 14`, `r = 2`, `b = 0.8`) accepts a
1e−5 mm clearance and refuses 0.0005 mm penetration, so the gate
tracks geometry rather than the fixture.

A counterbore tool (bore plus head, so not a simple cylinder and
outside the generator test's scope by construction) penetrating the
blend by 0.001 mm is refused, and its 0.001 mm clear counterpart
captures; both are regression tests.

Regression tests: eleven new Python cases in
`tests/test_two_drilled_rounds.py` (wide-stock overlaps
0/1e−5/1e−4/1e−3 refused on capture and STEP, clear gaps
1e−5/1e−3 preserved, varied-geometry pair, union refusal) and one
Rust unit test that loop points lie on both cylinders within
1e−12 mm and the speed bound covers the true derivative.

Suites after rebasing onto round 46 (`6cc21576`), then cleanly
onto round 47 (`13c94936`) with targeted tests re-verified: Rust
`cargo test --locked` passed 1,166 with 0 failed and 4 ignored;
Python `pytest -q tests` passed 379 with 5 CUDA skips. On the
original `c1a76cc0` base the same change passed 1,163 Rust and
352 Python tests.

## Limitations

- This is a refusal, not support: bores crossing into a side blend
  still cannot be modeled in exact mode. The general fix — trimming
  a partial loop against a strip face and sewing the curved edge —
  remains the next step.
- The certified test only recognizes rectangular trims (strip and
  full band). A partial loop against a wavy-rim, holed, or patch
  trim draws no conclusion and keeps prior behavior, as do
  equal-radius (Steinmetz) partial loops.
- Tangency and clearance below the subdivision resolution
  (~1e−10 rad of loop parameter) refuse as uncertifiable rather than
  being proved clear; the protocol's smallest clear offset is
  1e−5 mm and is preserved.
- Best-effort mode can still produce the chord solid; it makes no
  exactness claim, and its fidelity report is unchanged.
- CPU-only here: CUDA and nvdiffrast checks remain outstanding.
