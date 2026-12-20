"""Check cavity solids across CadQuery -> SolidGrad -> CadQuery STEP exchange."""
import math
import os
from pathlib import Path
import subprocess
import tempfile

import cadquery as cq


def fixtures():
    """Use independent OCCT bodies from the historical closed-void study."""
    def sphere(r, center=(0, 0, 0)):
        return cq.Solid.makeSphere(r, center, angleDegrees1=-90)

    def box(d):
        return cq.Solid.makeBox(32 - 2*d, 24 - 2*d, 14 - 2*d, (-16+d, -12+d, d))

    def bored(d):
        return box(d).cut(cq.Solid.makeCylinder(8 + d, 16, (0, 0, -1)))

    for kind, build in (
        ("block", box),
        ("sphere", lambda d: sphere(8 - d)),
        ("torus", lambda d: cq.Solid.makeTorus(15, 8 - d)),
        ("cylinder", lambda d: cq.Solid.makeCylinder(8-d, 14-2*d, (0, 0, d))),
        ("bore", bored),
    ):
        yield kind, build(0).cut(build(1.25))

    body = cq.Solid.makeBox(40, 24, 18)
    for x in (10, 30):
        body = body.cut(sphere(6, (x, 12, 9)))
    yield "multiple", body
    body = cq.Solid.makeBox(64, 42, 28)
    for y in (11, 31):
        body = body.cut(sphere(6, (50, y, 14)))
    yield "mixed", body.cut(cq.Solid.makeTorus(11, 3, (22, 21, 14)))


def check(path, reference):
    actual = cq.Compound.makeCompound(cq.importers.importStep(str(path)).vals())
    if not actual.isValid() or len(actual.Solids()) != 1:
        raise ValueError(f"Invalid solid in {path}")
    if len(actual.Shells()) != len(reference.Shells()):
        raise ValueError(f"Changed cavity count in {path}")
    for prop in ("Volume", "Area"):
        value, expected = getattr(actual, prop)(), getattr(reference, prop)()
        if not math.isclose(value, expected, rel_tol=1e-8):
            raise ValueError(f"{path}: {prop} {value} vs {expected}")


def main():
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        objects = dict(fixtures())
        for name, body in objects.items():
            path = root / f"{name}.step"
            body.exportStep(str(path))
            check(path, body)
        dest = root / "output"
        env = dict(os.environ, SOLIDGRAD_OCCT_VOID_REFERENCE=str(root),
                   SOLIDGRAD_OCCT_VOID_OUTPUT=str(dest))
        subprocess.run(["cargo", "test", "--release", "--locked", "-p", "solidgrad",
                        "--test", "void_roundtrip", "--", "--ignored"], check=True,
                       env=env, cwd=Path(__file__).resolve().parents[2])
        for name, body in objects.items():
            check(dest / f"{name}.step", body)
        print(f"Verified {len(objects)} STEP round trips")


if __name__ == "__main__":
    main()
