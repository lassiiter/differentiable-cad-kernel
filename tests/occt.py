"""Compare a part with the same part built by Open CASCADE."""
import pytest


def area(shape):
    from OCP.BRepGProp import BRepGProp
    from OCP.GProp import GProp_GProps
    out = GProp_GProps()
    BRepGProp.SurfaceProperties_s(shape.wrapped, out, 1e-9)
    return out.Mass()


def assert_same(program, values, reference, path, rel=1e-7):
    """`reference` takes the cadquery module and returns a shape."""
    cq = pytest.importorskip("cadquery")
    program.export_step(values, path)
    part = cq.importers.importStep(str(path)).val()
    wanted = reference(cq)
    wanted = wanted.val() if hasattr(wanted, "val") else wanted
    assert part.isValid() and wanted.isValid()
    assert len(part.Solids()) == len(wanted.Solids())
    volume = program.capture(values).plate_moments()[0]
    assert volume == pytest.approx(wanted.Volume(1e-10), rel=rel)
    assert part.Volume(1e-10) == pytest.approx(volume, rel=rel)
    assert area(part) == pytest.approx(area(wanted), rel=1e-6)
