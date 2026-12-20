"""Check both caps and the material indices of a moving polygon extrusion."""

import pytest
import torch

import solidgrad


@pytest.mark.parametrize("count", [1, 2, 5])
@pytest.mark.parametrize("reverse", [False, True])
def test_notched_extrusion_preserves_collinear_hole_stations(count, reverse):
    m = solidgrad.Model()
    r = m.param("radius", .8)
    w = 6.*count
    outline = [(0., 0.), (w, 0.), (w, 5.), (6. if count > 1 else 4., 5.),
               (6. if count > 1 else 4., 9.), (0., 9.)]
    holes = []
    for i in range(count):
        holes.append([(3.+6*i+a*r, 2.+b*r) for a, b in ((-1,-1), (1,-1), (1,1), (-1,1))])
    part = m.extrude(outline, (0., 0., -7. if reverse else 7.), holes=holes)
    if reverse:
        part = part.rotate(31., -23., 16.)
    p = m.compile(part)
    t = p.initial_theta(dtype=torch.float64, requires_grad=False)
    base = None
    for delta in (0., 1e-5, -1e-5):
        v, f, n, attr, _, meta = p.forward_with_normals(
            t+delta, circle_segments=32, mesh_dtype=t.dtype, retain_handle=True)
        assert len(v) == 2*(6+4*count)
        assert len(f) == 2*len(v)+4*(count-1)
        edges = torch.cat([f[:, [0, 1]], f[:, [1, 2]], f[:, [2, 0]]]).long()
        ids = edges[:, 0]*len(v)+edges[:, 1]
        rev = edges[:, 1]*len(v)+edges[:, 0]
        assert len(ids.unique()) == len(ids)
        assert torch.equal(ids.sort().values, rev.sort().values)
        a, b, c = v[f.long()].unbind(1)
        tri = torch.cross(b-a, c-a, dim=1)
        assert ((tri[:, None]*n[attr.long()]).sum(-1) > 0).all()
        if base is None:
            base = meta.handle
        else:
            assert base.same_mesh_layout(meta.handle)
            data = base.evaluate_frozen_f64_bytes((t+delta).tolist())
            replay = torch.frombuffer(bytearray(data), dtype=t.dtype).view(-1, 3)
            torch.testing.assert_close(v, replay, atol=1e-7, rtol=0.)
