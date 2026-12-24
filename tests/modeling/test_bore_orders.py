"""Safety and native derivatives for independent cuts around a finished opening."""

import math

import cadquery as cq
import pytest
import torch

import solidgrad as dc


def part(order, method, *, pick=False):
    m = dc.Model()
    stock = m.cube(20., 15., 10.)
    a = m.param("a", 2.)
    b = m.param("b", 1.5)
    c = m.param("finish", .5)
    x = m.param("second_x", 15.)
    near = m.param("pick", 10.) if pick else 10.
    for op in order:
        if op == "A":
            stock = stock - m.cylinder(a, 12.).translate(8., 7., -1.)
        elif op == "B":
            stock = stock - m.cylinder(b, 12.).translate(x, 7., -1.)
        else:
            stock = getattr(stock, method)(c, near=(near, 7., 10.))
    return m.compile(stock)


@pytest.mark.parametrize("order", ["ABF", "BAF", "AFB"])
@pytest.mark.parametrize("method", ["fillet_edges", "chamfer_edges"])
def test_two_bore_rates_and_web(order, method, tmp_path):
    p = part(order, method)
    t = p.initial_theta(dtype=torch.float64)
    v, f, _, _, _, meta = p.forward_with_normals(
        t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
    stats = meta.handle.analytical_seeding_stats()
    assert stats["local_probe_steps"] == stats["full_fallback_params"] == 0
    a, b, c = v[f.long()].unbind(1)
    volume = (a*torch.cross(b, c, dim=1)).sum()/6
    grad, = torch.autograd.grad(volume, t)
    alpha, beta = (1., 1./3.) if method == "chamfer_edges" else (2.-math.pi/2., 5./3.-math.pi/2.)
    assert grad.tolist() == pytest.approx(
        [-math.pi*(40.+.25*alpha), -30.*math.pi, -math.pi*(2.*alpha+.75*beta), 0.],
        rel=.01, abs=1e-7)
    path = tmp_path/"narrow.step"
    for gap in (-1e-6, 0., 5e-9):
        values = [2., 1.5, .5, 12.+gap]
        if order == "AFB":
            # The finish is there already, and the second bore just touches it or takes
            # a sliver off.
            apart = p.capture([2., 1.5, .5, 12.00001]).plate_moments()[0]
            assert p.capture(values).plate_moments()[0] == pytest.approx(apart, rel=1e-10)
            continue
        with pytest.raises(dc.CadBuildError):
            p.capture(values)
        with pytest.raises(dc.CadBuildError):
            p.export_step(values, path)
        assert not path.exists()
    p.export_step([2., 1.5, .5, 12.00001], path)
    solid = cq.importers.importStep(str(path)).val()
    assert solid.isValid() and len(solid.Solids()) == 1
    assert solid.Volume(1e-10) == pytest.approx(float(volume.detach()), rel=.001)


@pytest.mark.parametrize("method", ["fillet_edges", "chamfer_edges"])
def test_equal_radius_selection_switch_requires_a_new_plan(method):
    p = part("BAF", method, pick=True)
    dims = [2., 2., .5, 15.]
    with pytest.raises(dc.CadBuildError):
        p.capture([*dims, 11.5])
    left = p.capture([*dims, 10.])
    right = p.capture([*dims, 13.])
    assert left.signature != right.signature
    with pytest.raises(dc.SolidGradError):
        left.evaluate_frozen_f64_bytes([*dims, 13.])
