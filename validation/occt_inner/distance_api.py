"""Autograd, shape and error handling for the signed distance API."""
import json
import sys
import solidgrad
from far_profiles import OUT, environment, torch


def expect(errors, label, exc, operation):
    try:
        operation()
    except exc as err:
        errors[label] = str(err)
    else:
        raise AssertionError(label)


def main(version):
    dt = torch.float64
    m = solidgrad.Model()
    dims = [m.param(k, v) for k, v in zip("wdh", [4., 5., 6.])]
    part = m.compile(m.cube(*dims))
    x = torch.tensor([4., 5., 6.], dtype=dt, requires_grad=True)
    p = torch.tensor([[[4.5, 2., 3.], [3.5, 2., 3.], [4.5, 2., 3.]],
                      [[-.5, 2., 3.], [4.5, 5.75, 2.], [4.5, 5.75, 7.]]],
                     dtype=dt, requires_grad=True)
    cap = part.capture(x)
    values = part.signed_distance(x, p, pre_captured=cap)
    assert values.shape == (2, 3) and values.dtype == dt
    truth = torch.tensor([[.5, -.5, .5], [.5, .8125**.5, 1.8125**.5]], dtype=dt)
    torch.testing.assert_close(values, truth, atol=1e-12, rtol=0.)
    torch.testing.assert_close(part.signed_distance(x, p.transpose(0, 1)), truth.T)
    ok = torch.autograd.gradcheck(part.signed_distance, (x, p), eps=1e-5, atol=1e-7, rtol=1e-6)
    g, gp = torch.autograd.grad(values.sum(), (x, p))
    torch.testing.assert_close(g[0], -gp[..., 0].sum()-1.)
    single = part.signed_distance(x, p[0, 0])
    assert single.ndim == 0 and single.item() == .5
    empty = part.signed_distance(x, p[:0])
    assert empty.shape == (0, 3)
    torch.testing.assert_close(torch.autograd.grad(empty.sum(), x)[0], torch.zeros_like(x))
    a, b = x.detach().float().requires_grad_(), p.detach().float().requires_grad_()
    result = part.signed_distance(a, b)
    assert result.dtype == dt
    for grad, expected in zip(torch.autograd.grad(result.sum(), (a, b)), [g, gp]):
        torch.testing.assert_close(grad, expected.float())
    query = p.detach().requires_grad_()
    only = part.signed_distance(x.detach(), query)
    torch.testing.assert_close(torch.autograd.grad(only.sum(), query)[0], gp)
    exact = part.signed_distance(x, torch.tensor([[0., 0., 0.], [4.5, 2., 3.]], dtype=dt))
    assert exact[0] == 0.
    masked = torch.autograd.grad(exact[1], x, retain_graph=True)[0]
    torch.testing.assert_close(masked, torch.tensor([-1., 0., 0.], dtype=dt))
    errors = {}
    expect(errors, "contact", solidgrad._solidgrad.DiffError, lambda: torch.autograd.grad(exact[0], x))
    expect(errors, "shape", ValueError, lambda: part.signed_distance(x, p[..., :2]))
    expect(errors, "dtype", TypeError, lambda: part.signed_distance(x, p.long()))
    expect(errors, "nan", ValueError, lambda: part.signed_distance(x, p*float("nan")))
    expect(errors, "stale", (ValueError, solidgrad._solidgrad.SolidGradError),
           lambda: part.signed_distance(x+1, p, pre_captured=cap))
    data = dict(environment=environment(), gradcheck=ok, points=p.tolist(), values=values.tolist(),
                expected=truth.tolist(), dimension_grad=g.tolist(), point_grad=gp.tolist(),
                masked=masked.tolist(), errors=errors)
    print(ok, errors)
    (OUT/f"distance_api{version}.json").write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main(int(sys.argv[1]))
