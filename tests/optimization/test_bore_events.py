"""Ordinary capture must honor through-cut seam constraints before Adam."""
import math

import pytest
import torch

import solidgrad as sg


def bore(angle, *, cancel=False, second=False):
    m = sg.Model()
    r = m.param("radius", 1.5)
    a = m.param("spin", angle)
    tool = m.cylinder(r, 8.).rotate(0., 0., a-a if cancel else a).translate(4., 5., -1.)
    part = m.cube(20., 10., 6.) - tool
    if second:
        part = part - m.cylinder(r, 8.).translate(16., 5., -1.)
        part = part.rotate(13., 20., 31.)
    return m.compile(part)


@pytest.mark.parametrize("angle", [0., 360., -360., 1e-6, -1e-6, .02])
def test_spin_of_a_round_hole_moves_no_wall(angle):
    p = bore(angle)
    t = p.initial_theta(dtype=torch.float64)
    cap = p.capture(t)
    radius, spin = cap.plate_moments_jacobian()
    assert radius[0] == pytest.approx(-2.*math.pi*1.5*6.)
    assert spin == pytest.approx([0.]*4, abs=1e-10)

    def vectors(data):
        return torch.frombuffer(bytearray(data), dtype=t.dtype).view(-1, 3)

    assert vectors(cap.forward_velocities_bytes(0)).norm(dim=1).max().item() == pytest.approx(1.)
    # Points may slide along the wall, but not through it.
    points, speed = vectors(cap.vertices_f64_bytes()), vectors(cap.forward_velocities_bytes(1))
    arm = points[:, :2]-t.new_tensor([4., 5.])
    wall = (arm.norm(dim=1)-1.5).abs() < 1e-9
    assert wall.any() and speed[~wall].abs().max() < 1e-12
    assert (speed[wall, :2]*arm[wall]).sum(1).abs().max() < 1e-12
    v, _, n, _, _, _ = p.forward_with_normals(t)
    assert torch.autograd.grad(n.sum() + v.sum(), t)[0].isfinite().all()


def test_shared_expression_cancellation_does_not_move_the_seam():
    p = bore(0., cancel=True)
    t = p.initial_theta(dtype=torch.float64)
    v, _, _ = p.forward(t)
    g, = torch.autograd.grad(v.square().sum(), t)
    assert g[1] == 0. and g[0].abs() > 0.
