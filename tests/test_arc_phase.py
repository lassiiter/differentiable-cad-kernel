"""Rotation at a material generator between two arcs on one cylinder."""
import math

import pytest
import torch

import solidgrad as dc


@pytest.mark.parametrize("depth,cut", [(5., False), (-5., False), (12., True)])
@pytest.mark.parametrize("split", [39., 90., 123.])
def test_shared_arc_endpoint_follows_rotation(depth, cut, split):
    m = dc.Model()
    angle = m.param("angle", -21.)
    r = 1.7
    phi = math.radians(split)
    path = m.sketch().move_to(r, 0.)
    path.arc_to(r*math.cos(phi), r*math.sin(phi), center=(0., 0.))
    path.arc_to(-r, 0., center=(0., 0.)).close()
    tool = path.extrude(depth).rotate(0., 0., angle).translate(6., 5., -1.)
    p = m.compile(m.cube(12., 10., 10.)-tool if cut else tool)
    q = p.initial_theta(dtype=torch.float64)
    v, _, _, _, _, meta = p.forward_with_normals(
        q, circle_segments=48, mesh_dtype=q.dtype, retain_handle=True)
    h = meta.handle
    stats = h.analytical_seeding_stats()
    assert stats["local_probe_steps"] == stats["full_fallback_params"] == 0

    def vectors(raw):
        return torch.frombuffer(bytearray(raw), dtype=q.dtype).reshape(-1, 3)

    theta = phi+math.radians(float(q.detach()[0]))
    ends = [0., 10.] if cut else [-1., depth-1.]
    corners = q.new_tensor([[6.+r*math.cos(theta), 5.+r*math.sin(theta), z] for z in ends])
    distances, positions = torch.cdist(corners, v.detach(),
                                       compute_mode="donot_use_mm_for_euclid_dist").min(dim=1)
    assert distances.max() < 1e-8
    speed = vectors(h.forward_velocities_bytes(0))
    # Only the shared generator is guaranteed to follow the rotating
    # cutter. The standalone extrusion carries the whole mesh.
    if not cut:
        positions = torch.arange(len(v))
    xyz = v.detach()[positions]-q.new_tensor([6., 5., 0.])
    expected = torch.stack((-xyz[:, 1], xyz[:, 0], xyz[:, 2]*0.), dim=1)*math.pi/180.
    torch.testing.assert_close(speed[positions], expected, atol=1e-8, rtol=0.)
    plus, minus = [vectors(h.evaluate_frozen_f64_bytes((q+k*1e-5).tolist())) for k in (1., -1.)]
    torch.testing.assert_close((plus-minus)[positions]/2e-5, expected, atol=1e-7, rtol=0.)
    weights = torch.cos(torch.arange(xyz.numel(), dtype=q.dtype)).reshape_as(xyz)
    gradient, = torch.autograd.grad((v[positions]*weights).sum(), q)
    torch.testing.assert_close(gradient[0], (expected*weights).sum(), atol=1e-8, rtol=0.)
