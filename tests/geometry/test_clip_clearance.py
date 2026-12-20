"""Fine edits at a wall distinguish native vertex motion from STEP resolution."""
import math

import pytest
import torch

import solidgrad as dc
from tests.geometry.test_arc_intersection import program


@pytest.mark.parametrize("reverse,swap", [(False, False), (True, True)])
@pytest.mark.parametrize("index", [0, 1])
@pytest.mark.parametrize("depth,sign,delta", [
    (0., 0, -2e-9), (0., 0, 2e-9),
    (1e-5, -1, -2e-9), (1e-5, 1, -2e-7),
    (.001, -1, -2e-9), (.001, 1, 2e-9),
    (.1, -1, -2e-9), (.1, 1, 2e-9),
    (.1, -1, -2e-7), (.1, 1, 2e-7),
    (1e-5, -1, -2e-6), (.001, -1, -9e-7),
])
def test_fine_clip(reverse, swap, index, depth, sign, delta, tmp_path):
    alpha = sign*math.acos(1.-depth/1.7)
    angle = -math.pi-alpha if swap else alpha
    model = program(-depth, reverse, angle=math.degrees(angle), swap=swap)
    t = model.initial_theta(dtype=torch.float64).detach()
    contact = model.capture(t, circle_segments=48)
    t[index] += delta
    with pytest.raises(dc.TopologyChangedError):
        contact.evaluate_frozen_f64_bytes(t.tolist())

    t.requires_grad_(True)
    v, f, n, attrs, _, meta = model.forward_with_normals(
        t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
    edges = torch.cat([f[:, [0, 1]], f[:, [1, 2]], f[:, [2, 0]]]).long()
    ids = edges[:, 0]*len(v)+edges[:, 1]
    rev = edges[:, 1]*len(v)+edges[:, 0]
    assert len(ids.unique()) == len(ids)
    assert torch.equal(ids.sort().values, rev.sort().values)
    a, b, c = v[f.long()].unbind(1)
    tri = torch.cross(b-a, c-a, dim=1)
    assert ((tri[:, None]*n[attrs.long()]).sum(-1) > 0.).all()
    rates, = torch.autograd.grad((a*tri).sum()/6., t)

    r, x = t.detach().tolist()
    d = 12.-x
    area = .5*math.pi*r*r
    width = 0.
    shortest = r
    if delta > 0.:
        q = math.sqrt((r-d)*(r+d))
        beta = math.atan2(q, d)
        width = q-d*math.tan(alpha)
        area -= .5*(r*r*(beta-alpha)-d*width)
        shortest = width
    elif sign < 0:
        q = math.sqrt((r-d)*(r+d))
        beta = math.atan2(q, d)
        width = 2.*q
        area -= r*r*beta-d*q
        shortest = 2.*r*math.sin((-alpha-beta)/2.)
    expected = t.new_tensor([10.*(2.*area-d*width)/r, -10.*width])
    torch.testing.assert_close(rates, expected, rtol=.01, atol=1e-11)

    path = tmp_path/"clip.step"
    if shortest <= 1e-7:
        with pytest.raises(dc.SolidGradError, match="clipped sketch edge"):
            model.export_step(t, path)
        with pytest.raises(dc.SolidGradError, match="clipped sketch edge"):
            meta.handle.export_step_bytes()
        assert not path.exists()
        return
    cq = pytest.importorskip("cadquery")
    model.export_step(t, path)
    assert path.read_bytes() == meta.handle.export_step_bytes()
    shape = cq.importers.importStep(str(path)).val()
    assert shape.isValid() and len(shape.Solids()) == 1
    assert shape.Volume(1e-10) == pytest.approx(10.*area, rel=1e-6)
    arcs = [e.Length() for e in shape.Edges() if e.geomType() == "CIRCLE"]
    if sign < 0 and delta < 0.:
        assert len(arcs) == 6
        assert min(arcs) == pytest.approx(r*(-alpha-beta), abs=1e-8, rel=0.)
    else:
        assert len(arcs) == 4


@pytest.mark.parametrize("swap", [False, True])
@pytest.mark.parametrize("delta", [-5e-10, 5e-10])
def test_unresolved_side_of_wall(swap, delta):
    model = program(-delta, False, angle=0., swap=swap)
    with pytest.raises(dc.CadBuildError, match="uncertified surface-surface"):
        model.capture(model.initial_theta(dtype=torch.float64), circle_segments=48)


@pytest.mark.parametrize("swap", [False, True])
@pytest.mark.parametrize("reverse", [False, True])
def test_clear_side_after_large_edit(reverse, swap, tmp_path):
    cq = pytest.importorskip("cadquery")
    depth = .1
    angle = math.degrees(.6*math.acos(1.-depth/1.7))
    p = program(-depth, reverse, angle=angle, swap=swap)
    t = p.initial_theta(dtype=torch.float64).detach()
    h = p.capture(t, circle_segments=48)
    t[1] -= 2.*depth
    with pytest.raises(dc.TopologyChangedError):
        h.evaluate_frozen_f64_bytes(t.tolist())
    path = tmp_path/"enclosed.step"
    p.export_step(t, path)
    assert p.capture(t, circle_segments=48).export_step_bytes() == path.read_bytes()
    shape = cq.importers.importStep(str(path)).val()
    assert shape.isValid() and len(shape.Solids()) == 1
    assert shape.Volume(1e-10) == pytest.approx(5.*math.pi*1.7**2, rel=1.e-6)
    assert sum(e.geomType() == "CIRCLE" for e in shape.Edges()) == 4
