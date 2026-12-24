"""Independent cuts, moving frames and exact clearances on a three-hole plate."""
import math

import pytest
import torch
import solidgrad as dc


def model(*, reverse=False, rounded=False, pick=(11., 10., 10.), second_x=15.):
    m = dc.Model()
    stock = m.cube(20., 15., 10.)
    if rounded:
        stock = stock.fillet_edges(1.5, direction=(0., 0., 1.))
    r = [m.param(f"radius{i}", v) for i, v in enumerate((1.5, 1.25, 1.))]
    size = m.param("size", .35)
    yaw = m.param("yaw", 19.)
    spin = m.param("spin", 17.)
    positions = ((5., 5.), (second_x, 5.), (10., 10.))
    for i in (2, 1, 0) if reverse else (0, 1, 2):
        tool = m.cylinder(r[i], 12.)
        if i == 1:
            tool = tool.rotate(0., 0., spin)
        stock = stock-tool.translate(*positions[i], -1.)
    return m.compile(stock.chamfer_edges(size, near=pick).rotate(0., 0., yaw))


def vectors(raw):
    return torch.frombuffer(bytearray(raw), dtype=torch.float64).reshape(-1, 3)


@pytest.mark.parametrize("rounded", [False, True])
@pytest.mark.parametrize("reverse", [False, True])
def test_one_finished_and_two_untouched(rounded, reverse):
    p = model(reverse=reverse, rounded=rounded)
    t = p.initial_theta(dtype=torch.float64)

    def run(q):
        return p.forward_with_normals(q, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)

    v, f, n, _, _, meta = run(t)
    h = meta.handle
    stats = h.analytical_seeding_stats()
    assert stats["local_probe_steps"] == stats["full_fallback_params"] == 0
    props = p.plate_moments(t, circle_segments=48, pre_captured=h)
    expected = 3000.-10.*math.pi*(1.5**2+1.25**2+1.)
    if rounded:
        expected -= 10.*(4.-math.pi)*1.5**2
    assert props[0].item() == pytest.approx(expected-math.pi*.35**2*(1.+.35/3.), abs=1e-9)
    rates, = torch.autograd.grad(props[0], t)
    assert rates.tolist() == pytest.approx(
        [-math.pi*x for x in (30., 25., 20.+.35**2, .7+.35**2, 0., 0.)], abs=1e-9)
    rigid = torch.stack((-v[:, 1], v[:, 0], v[:, 2]*0.), dim=1)*math.pi/180.
    torch.testing.assert_close(vectors(h.forward_velocities_bytes(4)), rigid, rtol=0., atol=1e-9)
    for i in (4, 5):
        eps = 1e-5
        endpoints = []
        for step in (eps, -eps):
            q = t.detach().clone()
            q[i] += step
            w, g, normals, _, _, other = run(q)
            assert h.same_mesh_layout(other.handle) and torch.equal(f, g)
            torch.testing.assert_close(vectors(h.evaluate_frozen_f64_bytes(q.tolist())), w)
            torch.testing.assert_close(vectors(h.evaluate_frozen_normals_f64_bytes(q.tolist())),
                                       normals.reshape(-1, 3))
            endpoints.append(w)
        derivative = (endpoints[0]-endpoints[1])/(2.*eps)
        torch.testing.assert_close(derivative, vectors(h.forward_velocities_bytes(i)), atol=1e-7, rtol=0.)


def test_nearest_competitors():
    p = model(pick=(5.+1.5+(10.-1.5-1.25)/2., 5., 10.))
    with pytest.raises(dc.CadBuildError, match="equally near"):
        p.capture(p.initial_theta())
    # A rim that runs into the next hole, as if that had been drilled last.
    p = model(pick=(6.5, 5., 10.), second_x=8.1)
    m = dc.Model()
    part = m.cube(20., 15., 10.) - m.cylinder(1.5, 12.).translate(5., 5., -1.)
    part = part.chamfer_edges(.35, near=(6.5, 5., 10.))
    for x, y, r in ((8.1, 5., 1.25), (10., 10., 1.)):
        part = part - m.cylinder(r, 12.).translate(x, y, -1.)
    last = m.compile(part)
    volumes = [q.plate_moments(q.initial_theta())[0].item() for q in (p, last)]
    assert volumes[0] == pytest.approx(volumes[1], rel=1e-12)
