"""An arc sample near a tangent straight side must stay on the arc."""
import math

import dcad as dc
import pytest
import torch


@pytest.mark.parametrize("angle", [26.6, 27., -27.])
@pytest.mark.parametrize("split", [False, True])
def test_cut_preserves_tangent_endpoints_and_radial_motion(angle, split):
    m = dc.Model()
    r = m.param("radius", 1.)
    path = m.sketch().move_to(-3., -r).line_to(3., -r)
    for x, sign in [(3., 1.), (-3., -1.)]:
        if split:
            path.arc_to(x+sign*r, 0., center=(x, 0.))
        path.arc_to(x, sign*r, center=(x, 0.))
        if sign > 0.:
            path.line_to(-3., r)
    tool = path.extrude(12.).rotate(0., 0., angle).translate(10., 7.5, -1.)
    p = m.compile(m.cube(20., 15., 10.)-tool)
    q = p.initial_theta(dtype=torch.float64)
    v, _, _, _, _, meta = p.forward_with_normals(
        q, circle_segments=48, mesh_dtype=q.dtype, retain_handle=True)
    h = meta.handle

    def vectors(data):
        return torch.frombuffer(bytearray(data), dtype=q.dtype).view(-1, 3)

    a = math.radians(angle)
    s, c = math.sin(a), math.cos(a)
    rot = q.new_tensor([[c, -s, 0.], [s, c, 0.], [0., 0., 1.]])
    xyz = (v.detach()-q.new_tensor([10., 7.5, 0.])) @ rot
    corners = torch.cartesian_prod(*[q.new_tensor(t) for t in ([-3., 3.], [-1., 1.], [0., 10.])])
    assert torch.cdist(corners, xyz, compute_mode="donot_use_mm_for_euclid_dist").min(1).values.max() < 1e-8
    radial = xyz.clone()
    radial[:, 0] -= torch.clamp(xyz[:, 0], -3., 3.)
    radial[:, 2] = 0.
    on_wall = (radial.norm(dim=1)-1.).abs() < 1e-8
    velocity = vectors(h.forward_velocities_bytes(0))
    torch.testing.assert_close(velocity[on_wall]@rot, radial[on_wall], atol=1e-6, rtol=0.)
    delta = 1e-5
    plus, minus = (vectors(h.evaluate_frozen_f64_bytes([1.+k*delta])) for k in (1., -1.))
    torch.testing.assert_close(velocity, (plus-minus)/(2*delta), atol=1e-6, rtol=0.)
