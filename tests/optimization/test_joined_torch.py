"""First-order PyTorch contract of the optional joined-bore study build."""

import gc

import pytest
import torch

import solidgrad as dc
from solidgrad import _solidgrad
from solidgrad.expr import as_expr


if not hasattr(_solidgrad, "capture_joined"):
    pytest.skip("requires solidgrad-py/joined-bore-study", allow_module_level=True)


def fixture(*, tie=False, blind=False):
    m = dc.Model()
    r, u, x, spare = [m.param(name, v) for name, v in
                      zip(("fillet", "shared", "center", "unused"), (1.25, .2, 6.8, 0.))]
    m.sphere(spare)  # unreachable
    stock = m.cube(12., 10., 8.).fillet_edges(r, near=(0., 0., 4.))
    radius = dc.minimum(u, .2)+.8 if tie else 1.+.1*u*u
    for b, a in ((radius, 5.), (1., x)):
        # Include the same height expression used by the native construction.
        tool = m.cylinder(b, 8. if blind else as_expr(8.)+2., segments=48)
        stock = stock.difference(tool.translate(a, 5., -1.))
    p = m.compile(stock.rotate(u*u, 0., 0.).rotate(0., 0., 15.+u).translate(dc.sin(u), 0., 0.))
    return p, torch.tensor([1.25, .2, 6.8, 0.], dtype=torch.float64, requires_grad=True)


def capture(p, x, **kw):
    return _solidgrad.capture_joined(p.rust_program, x.tolist(), **kw)


def forward(p, x, q):
    return p.forward_with_normals(x, height_segments=1, pre_captured=q)


def loss(p, x, q):
    v, _, n, _, _, _ = forward(p, x, q)
    return v[:, 0].mean()+v[:, 1].square().mean()/32+n[::5, 1].sum()/128


def test_shared_and_unused_parameters_after_parent_release():
    p, x = fixture()
    base = capture(p, x)
    for u in (.2, .3):
        y = torch.tensor([1.25, u, 6.8, 0.], dtype=x.dtype, requires_grad=True)
        q = base.trial(y.tolist())
        value = loss(p, y, q)
        grad, = torch.autograd.grad(value, y, retain_graph=True)
        assert grad[-1] == 0
        for i in range(3):
            with torch.no_grad():
                step = torch.zeros_like(y)
                step[i] = 1e-5
                def at(z):
                    return loss(p, z, q.trial(z.tolist(), retain_for_grad=False))
                fd = (at(y+step)-at(y-step))/(2e-5)
                torch.testing.assert_close(fd, grad[i], rtol=0., atol=1e-6)
        del q
        if u == .3:
            del base, p
        gc.collect()
        again, = torch.autograd.grad(value, y)
        assert torch.equal(grad, again)


def test_retention_reuse_and_failed_trial():
    p, x = fixture()
    q = capture(p, x)
    val = capture(p, x, retain_for_grad=False)
    with torch.no_grad():
        assert not forward(p, x, val)[0].requires_grad
    with pytest.raises(dc.SolidGradError):
        forward(p, x, val)
    with pytest.raises(dc.SolidGradError):
        val.trial(x.tolist())
    with pytest.raises(dc.SolidGradError):
        forward(fixture()[0], x, q)
    stale = x.detach().clone()
    stale[-1] = -0.
    with pytest.raises(dc.SolidGradError):
        forward(p, stale, q)
    for settings in (dict(height_segments=2), dict(height_segments=1, circle_segments=48)):
        with pytest.raises(dc.SolidGradError):
            p.forward(x, pre_captured=q, **settings)
    sig = capture(p, x).signature
    assert sig == q.signature
    other = dc.Model()
    sig = other.compile(other.cube(3., 2., 1.)).capture([]).signature
    with pytest.raises(dc.TopologyChangedError):
        p.forward(x, pre_captured=q, height_segments=1, expected_signature=sig)
    with pytest.raises(dc.TopologyChangedError):
        capture(p, x, expected_signature=sig)
    initial = loss(p, x, q)
    rejected = x.tolist()
    rejected[0] = 1.45  # crosses the quarter-circle subdivision threshold
    with pytest.raises(dc.TopologyChangedError):
        q.trial(rejected)
    assert torch.equal(initial, loss(p, x, q))
    assert torch.equal(torch.autograd.grad(initial, x)[0], torch.autograd.grad(loss(p, x, q), x)[0])


@pytest.mark.parametrize("options", [dict(tie=True), dict(blind=True)])
def test_unsupported_graph_or_derivative(options):
    with pytest.raises(dc.CadBuildError):
        capture(*fixture(**options))


def test_invalid_cotangents_and_ordinary_refusal():
    p, x = fixture()
    with pytest.raises(dc.SolidGradError):
        p.capture(x, height_segments=1)
    q = capture(p, x)
    v, n = bytes(24*q.num_vertices), bytes(24*q.num_corners)
    nan = torch.tensor(float("nan"), dtype=x.dtype).numpy().tobytes()
    for a, b in [(v[1:], n), (v, n+b"x"), (nan+v[8:], n), (v, nan+n[8:])]:
        with pytest.raises(dc.DiffError):
            q.backward_with_normals_bytes(a, b)
    assert q.backward_bytes(v)[0] == [0.]*len(x)


def test_directional_and_boundary_on_accepted_solid():
    p, x = fixture()
    q = capture(p, x)
    d = x.new_tensor([.3, -.7, .1, 2.])
    v, e, f, loops, _ = q.signature.as_tuple()
    assert v-e+f == 2 and loops == f+2
    assert q.boundary_report() == dict(paired=True, shells=1, half_edges=2*e, inner=[1, 1],
                                       reversed_cylinders=2, independent=False)
    with torch.no_grad():
        probes = []
        for sign in (1., -1.):
            y = x+sign*1e-5*d
            trial = q.trial(y.tolist(), retain_for_grad=False)
            assert trial.boundary_report() == q.boundary_report()
            a, _, b, *_ = forward(p, y, trial)
            probes.append((a, b))
    for buf, plus, minus in zip(q.directional_bytes(d.tolist()), *probes, strict=True):
        rate = torch.frombuffer(bytearray(buf), dtype=x.dtype).view(-1, 3)
        torch.testing.assert_close(rate, (plus-minus)/2e-5, rtol=0., atol=1e-6)
    with pytest.raises(dc.SolidGradError):
        trial.directional_bytes(d.tolist())
    for invalid in ([], [0., float("inf"), 0., 0.]):
        with pytest.raises(dc.SolidGradError):
            q.directional_bytes(invalid)


def test_joined_retained_mesh_frame():
    p, x = fixture()
    h = capture(p, x)
    frame = dc.MeshFrame((5., 5., 4.), ((0., 1., 0.), (0., 0., 1.), (1., 0., 0.)))
    v, f, n, *_, meta = p.forward_with_normals(
        x, height_segments=1, pre_captured=h, mesh_frame=frame, retain_handle=True,
    )
    w, g, d, *_ = forward(p, x, h)
    assert meta.handle is h and meta.mesh_frame is frame
    assert torch.equal(f, g)
    torch.testing.assert_close(frame.points_to_world(v), w)
    torch.testing.assert_close(frame.vectors_to_world(n), d)
    actual, = torch.autograd.grad(v[:, 0].mean() + n[:, 1].mean(), x)
    expected, = torch.autograd.grad(w[:, 1].mean() + d[:, 2].mean(), x)
    torch.testing.assert_close(actual, expected)
    with pytest.raises(TypeError):
        frame.evaluate_frozen(h, x)
