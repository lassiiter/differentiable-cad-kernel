"""Public entry point for the optional joined-opening kernel."""

from typing import get_type_hints

import pytest
import torch

import solidgrad as dc
from solidgrad import _solidgrad


requires_study = pytest.mark.skipif(not hasattr(_solidgrad, "capture_joined"), reason="joined-bore-study")


def model():
    m = dc.Model()
    h = m.param("height", 8.)
    r = m.param("both", 1.)
    stock = m.cube(12., 10., h)
    for x in (5., 6.9):
        stock = stock.difference(m.cylinder(r, h+2., segments=48).translate(x, 5., -1.))
    return m, stock


def test_optional_api_and_ordinary_refusal(monkeypatch):
    m, stock = model()
    p = m.compile(stock)
    assert get_type_hints(p.capture_joined)["return"] is dc.JoinedCapture
    theta = p.initial_theta()
    with pytest.raises(dc.CadBuildError):
        p.capture(theta, height_segments=1)
    monkeypatch.delattr(_solidgrad, "capture_joined", raising=False)
    with pytest.raises(dc.CadBuildError, match="extension-module,joined-bore-study"):
        p.capture_joined(theta)


@requires_study
@pytest.mark.parametrize("mask", range(8))
def test_placement_and_shared_radius(mask):
    m, body = model()
    tilt, yaw, dx = (m.param(k, v) for k, v in zip(("tilt", "yaw", "dx"), (12., -17., 3.)))
    short = body
    if mask & 1:
        short = short.rotate(tilt, 0., 0.)
    if mask & 2:
        short = short.rotate(0., 0., yaw)
    if mask & 4:
        short = short.translate(dx, 0., 0.)
    full = body.rotate(tilt if mask & 1 else 0., 0., 0.).rotate(0., 0., yaw if mask & 2 else 0.)
    full = full.translate(dx if mask & 4 else 0., 0., 0.)
    p = m.compile(short)
    x = p.initial_theta()
    q = p.capture_joined(x)
    control = m.compile(full).capture_joined(x.tolist(), expected_signature=q.signature)
    assert q.triangles_u32_bytes() == control.triangles_u32_bytes()
    assert q.vertices_f64_bytes() == control.vertices_f64_bytes()
    assert q.corner_normals_f64_bytes() == control.corner_normals_f64_bytes()
    v, _, normals, *_ = p.forward_with_normals(x, height_segments=1, pre_captured=q)
    grad, = torch.autograd.grad(v.square().mean()+normals.mean(), x)
    assert grad[1].abs() > 0
    for bit in range(3):
        if not mask & (1 << bit):
            assert grad[2+bit] == 0
    rejected = x.tolist()
    rejected[1] = .8
    with pytest.raises(dc.SolidGradError):
        q.trial(rejected)
    assert q.same_mesh_layout(q.trial(x.tolist()))
    assert b"ISO-10303-21" in q.export_step_bytes()


@requires_study
def test_invalid_transforms_and_options():
    m, body = model()
    y = m.param("initially_zero", 0.)
    for invalid in (
        body.rotate(0., y, 0.),
        body.rotate(0., 0., 10.).rotate(15., 0., 0.),
        body.rotate(10., 0., 15.),
        body.translate(1., 2., 3.).rotate(0., 0., 10.),
        body.translate(1., 0., 0.).translate(0., 2., 0.),
    ):
        p = m.compile(invalid)
        with pytest.raises(dc.CadBuildError):
            p.capture_joined(p.initial_theta())
    p = m.compile(body)
    x = p.initial_theta()
    for kw in (dict(height_segments=2), dict(circle_segments=16)):
        with pytest.raises(dc.SolidGradError):
            p.capture_joined(x, **kw)
    with pytest.raises(TypeError):
        p.capture_joined(x, height_segments=1.5)
    value = p.capture_joined(x, retain_for_grad=False)
    with pytest.raises(TypeError, match="distance_samples"):
        p.signed_distance(x, x.new_zeros((1, 3)), height_segments=1, pre_captured=value)
    with pytest.raises(dc.SolidGradError):
        value.trial(x.tolist())
    other = dc.Model()
    sig = other.compile(other.cube(2., 3., 4.)).capture([]).signature
    with pytest.raises(dc.TopologyChangedError):
        p.capture_joined(x, expected_signature=sig)


@requires_study
def test_height_recovery_without_placement():
    m, body = model()
    p = m.compile(body)
    x = p.initial_theta()
    q = p.capture_joined(x, circle_segments=48)
    solver = dc.TrustRegionAdam(p, height_segments=1, circle_segments=48,
                                bounds=[(7.5, 8.5), (1., 1.)], lr=.06, betas=(0., .95))
    result = solver.optimize(x, lambda v, f, meta: (v[:, 2].max()-8.137).square(),
                             steps=200, tol=1e-9, initial_capture=q)
    assert abs(result.best_theta[0].item()-8.137) < .001
    assert q.same_mesh_layout(result.best_capture)
    assert b"ISO-10303-21" in result.best_capture.export_step_bytes()
