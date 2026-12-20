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


def bore_at_spin(radians):
    m = dc.Model()
    spin = m.param("spin", math.degrees(radians))
    tool = m.cylinder(2., 8.).rotate(0., 0., spin).translate(5., 5., -1.)
    p = m.compile(m.cube(10., 10., 6.) - tool)
    return p.capture([math.degrees(radians)], circle_segments=24)


@pytest.mark.parametrize("spin", [-1e-5, -5.5e-7, 5.5e-7, 1e-5])
def test_near_grid_seam_replays_both_points(spin):
    cap = bore_at_spin(spin)
    assert abs(cap.plate_moments_jacobian()[0][0]) < 1e-10

    def vectors(raw):
        return torch.frombuffer(bytearray(raw), dtype=torch.float64).reshape(-1, 3)

    speed = vectors(cap.forward_velocities_bytes(0))
    assert float(speed.norm(dim=1).max()) == pytest.approx(2. * math.pi / 180., abs=1e-9)
    # A normal-only loss sees the cylinder rotation independently of
    # the position terms. Include all split corners with nonuniform weights.
    weights = torch.cos(0.37 * torch.arange(
        len(cap.corner_normals_f64_bytes()) // 8, dtype=torch.float64))
    adj, _ = cap.backward_with_normals_bytes(
        bytes(3 * cap.num_vertices * 8), weights.numpy().tobytes())
    for h in [1e-7, 1e-6]:
        plus, minus = (vectors(cap.evaluate_frozen_f64_bytes([math.degrees(spin) + sign * h]))
                       for sign in [1, -1])
        torch.testing.assert_close((plus - minus) / (2. * h), speed, atol=1e-7, rtol=0.)
        a, b = (vectors(cap.evaluate_frozen_normals_f64_bytes([math.degrees(spin) + sign * h]))
                for sign in [1, -1])
        normal_rate = weights @ ((a - b) / (2. * h)).flatten()
        assert normal_rate.item() == pytest.approx(adj[0], abs=1e-7)


@pytest.mark.parametrize("start,end", [(0., 1e-7), (-1e-7, 0.), (-1e-5, 1e-5)])
def test_same_count_bore_seam_events_require_recapture(start, end):
    cap = bore_at_spin(start)
    assert cap.num_vertices == bore_at_spin(end).num_vertices
    for replay in (cap.evaluate_frozen_f64_bytes, cap.evaluate_frozen_normals_f64_bytes):
        with pytest.raises(dc.DiffError, match="bore seam or grid ownership changed"):
            replay([math.degrees(end)])
