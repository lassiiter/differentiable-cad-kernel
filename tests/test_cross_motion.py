"""The drill follows the analytic ring grid except at its own moving seam."""

import pytest
import torch

import dcad as dc


@pytest.mark.parametrize("offset,sign", [(.35, 1), (-3.4, -1)])
def test_cross_drill_keeps_cap_indices_and_differentiates_the_tool_seam(offset, sign):
    m = dc.Model()
    big, r, y, spin, pose = [m.param(k, x) for k, x in (
        ("stock", 5.), ("radius", 1.5), ("offset", offset), ("spin", 19.), ("pose", 13.))]
    stock = m.cylinder(big, 16., segments=48)
    tool = m.cylinder(r, 14., segments=48).rotate(0., sign*90., spin).translate(-7.*sign, y, 8.)
    p = m.compile((stock-tool).rotate(pose, 0., 0.).translate(-2., 0., 0.))
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)

    def sample(u):
        return p.forward_with_normals(u, circle_segments=48, height_segments=1,
                                      mesh_dtype=t.dtype, retain_handle=True)

    v, _, normals, _, _, meta = sample(t)
    handle = meta.handle
    stats = handle.analytical_seeding_stats()
    assert stats["full_fallback_params"] == stats["local_probe_steps"] == 0
    rng = torch.Generator().manual_seed(321)
    w, z = [torch.randn(x.shape, dtype=t.dtype, generator=rng)/len(x) for x in (v, normals)]
    gv, = torch.autograd.grad((v*w).sum(), t, retain_graph=True)
    gn, = torch.autograd.grad((normals*z).sum(), t)
    rates = torch.stack([
        torch.frombuffer(bytearray(handle.forward_velocities_bytes(i)), dtype=t.dtype).reshape_as(v)
        for i in range(len(t))
    ])
    # A rotation about the tool axis moves just one extra station on
    # each branch. Rotating the entire grid would change correspondence.
    assert int((rates[3].norm(dim=1) > 1e-9).sum()) == 2
    for direction in (t.new_tensor([0., 0., 0., 1., 0.]), t.new_tensor([.3, -.7, .4, 1.1, -.8])):
        h = 5e-6
        plus, minus = [sample(t.detach()+s*h*direction) for s in (1, -1)]
        assert all(handle.same_mesh_layout(end[-1].handle) for end in (plus, minus))
        dv, dn = [(plus[i]-minus[i])/(2*h) for i in (0, 2)]
        assert float((dv-(rates*direction[:, None, None]).sum(0)).detach().abs().max()) < 1e-6
        assert abs(float(gv@direction-(w*dv.detach()).sum())) < 1e-6
        assert abs(float(gn@direction-(z*dn.detach()).sum())) < 1e-6
