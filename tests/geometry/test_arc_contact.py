"""A sketch endpoint on the stock changes the set of active constraints."""
import math

import pytest
import torch

import solidgrad as dc
from tests.geometry.test_arc_intersection import program


@pytest.mark.parametrize("reverse,mirror", [(False, False), (True, False), (False, True), (True, True)])
@pytest.mark.parametrize("depth,side", [(0., 0), (1e-5, -1), (1e-5, 1), (.001, -1), (.001, 1),
                                        (.1, -1), (.1, 1)])
def test_arc_contact(depth, side, reverse, mirror, tmp_path):
    beta = math.acos(1.-depth/1.7)
    alpha = side*beta
    angle = -math.pi-alpha if mirror else alpha
    model = program(-depth, reverse, angle=math.degrees(angle), swap=mirror)
    t = model.initial_theta(dtype=torch.float64)
    v, f, n, _, _, meta = model.forward_with_normals(
        t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
    edges = torch.cat([f[:, [0, 1]], f[:, [1, 2]], f[:, [2, 0]]]).long()
    ids = edges[:, 0]*len(v)+edges[:, 1]
    twins = edges[:, 1]*len(v)+edges[:, 0]
    assert len(ids.unique()) == len(ids)
    assert torch.equal(ids.sort().values, twins.sort().values)
    assert (v[:, 0] <= 12.+1e-10).all()
    for loss in (v.sum(), n.sum()):
        with pytest.raises(dc.DiffError, match="arc endpoint contact"):
            torch.autograd.grad(loss, t, retain_graph=True)
    h = meta.handle
    with pytest.raises(dc.DiffError, match="arc endpoint contact"):
        h.forward_velocities_bytes(1)
    # A clear-side edit can keep the very same face and loop counts.
    edited = t.detach().clone()
    edited[1] -= 3e-6
    with pytest.raises(dc.TopologyChangedError):
        h.evaluate_frozen_f64_bytes(edited.tolist())

    cq = pytest.importorskip("cadquery")
    path = tmp_path/"contact.step"
    model.export_step(t, path)
    assert h.export_step_bytes() == path.read_bytes()
    shape = cq.importers.importStep(str(path)).val()
    assert shape.isValid() and len(shape.Solids()) == 1
    r = 1.7
    area = math.pi*r*r/2.
    lines = [2.*r]*2+[10.]*3
    if side < 0:
        area -= r*r*(beta-math.cos(beta)*math.sin(beta))
        lines.extend([2.*r*math.sin(beta)]*2+[10.])
    assert shape.Volume(1e-10) == pytest.approx(10.*area, rel=1e-8)
    lengths = sorted(e.Length() for e in shape.Edges() if e.geomType() == "LINE")
    assert lengths == pytest.approx(sorted(lines), abs=1e-8, rel=0.)
    assert sum(e.geomType() == "CIRCLE" for e in shape.Edges()) == 4
