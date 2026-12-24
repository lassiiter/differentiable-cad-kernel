"""A drilled plate retains both independent edits and their material motion."""
import math

import pytest
import torch

import solidgrad as dc


def vectors(buffer):
    return torch.frombuffer(bytearray(buffer), dtype=torch.float64).reshape(-1, 3)


def plate(rounded, fillet, first, z, tight=False):
    m = dc.Model()
    spin = m.param("spin", 17.)
    yaw = m.param("yaw", 21.)
    lip = m.param("lip", .5 if tight else .375)
    stock = m.cube(20., 15., 10.)
    if rounded:
        stock = stock.fillet_edges(4. if tight else 1.5, direction=(0., 0., 1.))
    x, y = (4.-1.999/math.sqrt(2.),)*2 if tight else (8., 7.)
    r = .75 if tight else 2.
    body = stock-m.cylinder(r, 12.).rotate(0., 0., spin).translate(x, y, -1.)
    for rim in (first, not first):
        if rim:
            finish = body.fillet_edges if fillet else body.chamfer_edges
            body = finish(lip, near=(x+r, y, z))
        else:
            body = body.chamfer_edges(.75 if tight else .5, near=(10., 0., z))
    return m.compile(body.rotate(0., 0., yaw))


@pytest.mark.parametrize("rounded", [False, True])
@pytest.mark.parametrize("fillet", [False, True])
def test_material_motion(rounded, fillet):
    p = plate(rounded, fillet, False, 10.)
    t = p.initial_theta(dtype=torch.float64)

    def run(x):
        return p.forward_with_normals(x, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)

    v, _, n, _, _, meta = run(t)
    h = meta.handle
    stats = h.analytical_seeding_stats()
    assert stats["local_probe_steps"] == stats["full_fallback_params"] == 0
    mass = p.plate_moments(t, pre_captured=h, circle_segments=48)
    assert torch.autograd.grad(mass[0], t)[0][:2].abs().max() < 1e-8
    vel = vectors(h.forward_velocities_bytes(1))
    rigid = torch.stack((-v[:, 1], v[:, 0], v[:, 2]*0.), dim=1)*(math.pi/180.)
    torch.testing.assert_close(vel, rigid, rtol=0., atol=1e-9)
    eps = 1e-5
    delta = t.new_tensor([eps, 0., 0.])
    ends = []
    for u in (t.detach()-delta, t.detach()+delta):
        q, _, a, _, _, other = run(u)
        assert h.same_mesh_layout(other.handle)
        ends.append((q, a, vectors(h.evaluate_frozen_f64_bytes(u.tolist())),
                     vectors(h.evaluate_frozen_normals_f64_bytes(u.tolist()))))
    for i, field in enumerate((v, n)):
        weight = torch.sin(torch.arange(field.numel(), dtype=t.dtype)).reshape_as(field)
        rate = torch.autograd.grad((field*weight).sum(), t, retain_graph=True)[0][0]
        for k in (i, i+2):
            d = (ends[1][k]-ends[0][k]).reshape_as(field)/(2.*eps)
            if not i:
                torch.testing.assert_close(d, vectors(h.forward_velocities_bytes(0)), atol=1e-7, rtol=0.)
            torch.testing.assert_close((d*weight).sum(), rate, atol=1e-6, rtol=1e-6)


@pytest.mark.parametrize("z", [0., 10.])
@pytest.mark.parametrize("rounded", [False, True])
def test_order_independent_mass(rounded, z):
    answers = []
    for first in (False, True):
        p = plate(rounded, True, first, z)
        t = p.initial_theta(dtype=torch.float64)
        mass = p.plate_moments(t)
        answers.append((mass, torch.autograd.grad(mass.sum(), t)[0]))
    torch.testing.assert_close(*answers, atol=1e-8, rtol=1e-10)


@pytest.mark.parametrize("first", [False, True])
def test_tight_corner(first):
    p = plate(True, False, first, 10., tight=True)
    h = p.capture([0., 0., .5], circle_segments=48)
    # The chamfers of the rim and of the corner meet at .501. After that they
    # cross. Which is made first does not matter.
    if first:
        def volume(lip):
            t = torch.tensor([0., 0., lip], dtype=torch.float64, requires_grad=True)
            v = p.plate_moments(t)[0]
            return v.item(), torch.autograd.grad(v, t)[0][2].item()
        (a, _), (_, rate), (b, _) = map(volume, (.5109, .511, .5111))
        assert rate == pytest.approx((b-a)/2e-4, abs=1e-5)
        p.capture([0., 0., .501], circle_segments=48)
        (a, _), (_, rate), (b, _) = map(volume, (.5009, .501, .5011))
        assert rate == pytest.approx((b-a)/2e-4, abs=1e-5)
    else:
        other = plate(True, False, True, 10., tight=True)
        for lip in (.501, .511):
            got, want = (q.capture([0., 0., lip]).plate_moments()[0] for q in (p, other))
            assert got == pytest.approx(want, rel=1e-12)
    for lip in (.500001, .5009):
        edit = [0., 0., lip]
        fresh = p.capture(edit, circle_segments=48)
        if h.num_vertices == fresh.num_vertices:
            torch.testing.assert_close(vectors(h.evaluate_frozen_f64_bytes(edit)),
                                       vectors(fresh.vertices_f64_bytes()), atol=1e-9, rtol=0.)
