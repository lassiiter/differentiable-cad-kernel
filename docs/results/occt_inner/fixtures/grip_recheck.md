# Two handle designs on the renderer's pinned kernel

The [renderer build](handles108.json) at `65a87b25`, extension SHA-256 `f7126c88bfb118e23d04adb2edfa1cc864826ae8087101739987900252aaf27b`, returned **299465.634721 mm³** for the curved grip on the original vessel. The [import tree](grip_roots108.json) explains why a validity check plus one solid can miss the problem. OCCT considers the compound valid. It holds one solid measuring 289860.895181 mm³, matching the cup alone, and a separate 38-face shell. A shell's volume estimate is unsuitable for summing material. The regression requires one shell in the complete import for these open vessels.

The [fixture](../../../../validation/occt_inner/handle_union.py) reconstructs both grip styles from the dimensions in renderer commit `0d63918`. It checks the original and a 10% height edit. The reference uses a revolved polygon and a planar extrusion joined by OCCT. A separate calculation subtracts the inner frustum volume from the outer, adds the polygon area times its thickness and removes the two overlaps. For each six-mm stem the overlap integrates the circular chord over ±5 mm of half thickness, less the footprint of the inclined end. This assumes the remaining grip is outside the taper and both feet end in the wall. Agreement with the independent Boolean is within 0.000006 mm³ on these four examples.

| Model | OCCT mm³ | Integral mm³ | Renderer build | [Kernel 1503c68c](handles240.json) |
| --- | ---: | ---: | --- | --- |
| Curved | 299816.323368 | 299816.323363 | Detached shell | VolumeDisagreement |
| Curved taller | 324806.688858 | 324806.688855 | WatertightnessSwap | WatertightnessSwap |
| Straight | 177633.380020 | 177633.380019 | VolumeDisagreement | VolumeDisagreement |
| Straight taller | 191862.657655 | 191862.657654 | WatertightnessSwap | WatertightnessSwap |

Both builds pass all eight component checks, including bidirectional sampled boundary distances below 1e-6 mm and relative area and volume errors below 1e-7. **Neither passes any of the four native unions.** Keep the external union. See the [shell rejection checks](shell_check.md) for the broader pose and operand-order experiment.

Run the [PowerShell commands](grip_commands.json) from the CAD root. Use the existing pinned extension for 108 and build 240 from `1503c68c` with this validation script available. The two suite commands intentionally exit 1 on these results. The separate import tree command repeats the nominal operation. All Python runs are CPU only.
