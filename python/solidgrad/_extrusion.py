"""Torch distance to a finite normal extrusion, evaluated in sketch coordinates."""

from __future__ import annotations

import torch

from . import _solidgrad
from .transforms import rpy_to_matrix_torch


_UNARY = {k: getattr(torch, k) for k in (
    "neg", "sin", "cos", "tan", "asin", "acos", "atan", "exp", "log", "sqrt", "abs"
)}
_BINARY = {k: getattr(torch, k) for k in ("add", "sub", "mul", "div", "pow")}
_BINARY.update(min=torch.minimum, max=torch.maximum)


def _scalar(e, theta):
    op = e["op"]
    if op == "param":
        return theta[e["index"]]
    if op == "solved":
        # Solved values follow the parameters, last one first.
        return theta[-1 - e["index"]]
    if op == "const":
        return theta.new_tensor(e["value"])
    if op == "atan2":
        return torch.atan2(_scalar(e["y"], theta), _scalar(e["x"], theta))
    a = _scalar(e["a"], theta)
    if op in _UNARY:
        return _UNARY[op](a)
    if op == "clamp":
        lo, hi = _scalar(e["lo"], theta), _scalar(e["hi"], theta)
        if lo > hi:
            raise ValueError("invalid clamp interval")
        return torch.clamp(a, lo, hi)
    return _BINARY[op](a, _scalar(e["b"], theta))


class _Solved(torch.autograd.Function):
    """The values that constraint systems find."""

    @staticmethod
    def forward(ctx, theta, program):
        values, rates, ctx.corners, _ = program.solved(theta.detach().cpu().tolist())
        ctx.names = program.param_names
        # Values the part does not depend on are left out of its solution.
        rates = [r or [0.] * len(theta) for r in rates]
        ctx.rates = theta.new_tensor(rates, dtype=torch.float64)
        return theta.new_tensor(values, dtype=torch.float64)

    @staticmethod
    def backward(ctx, grad):
        if ctx.corners:
            name = ctx.names[ctx.corners[0]]
            raise _solidgrad.DiffError(
                f"parameter {name} has no derivative, because the sketch constraints "
                "do not all hold on both sides of its value")
        return grad.double() @ ctx.rates, None


def with_solved(program, theta):
    """`theta` with solved values behind it, as `_scalar` reads them."""
    return torch.cat([theta, _Solved.apply(theta, program).flip(0)])


def _cross(a, b):
    return a[..., 0]*b[..., 1] - a[..., 1]*b[..., 0]


def _norm(x):
    return torch.linalg.vector_norm(x, dim=-1)


def _segments(loop):
    if loop.get("segments"):
        return loop["segments"]
    points = loop["points"]
    if len(points) < 3:
        raise ValueError("polygon needs at least three points")
    return [dict(kind="line", start=a, end=b)
            for a, b in zip(points, points[1:] + points[:1])]


def _section(loops, p, vec):
    # Start with the chord polygon. Replacing a chord by an arc flips parity
    # exactly on the circular segment (disk intersected with a half plane).
    # At a point on a chord both tests use the same symbolic shift (+eps,+eps^2).
    inside = torch.zeros_like(p[..., 0], dtype=torch.bool)
    distances = []
    for loop in loops:
        segments = _segments(loop)
        previous = vec(segments[-1]["end"])
        for s in segments:
            a, b = vec(s["start"]), vec(s["end"])
            edge = b - a
            length2 = edge @ edge
            if not torch.equal(previous, a) or length2 <= 0:
                raise ValueError("expected a closed loop with distinct segment endpoints")
            previous = b
            side = _cross(edge, p-a)
            left = (side > 0) | ((side == 0) & ((edge[1] < 0) |
                                               ((edge[1] == 0) & (edge[0] > 0))))
            spans = (a[1] > p[..., 1]) != (b[1] > p[..., 1])
            inside ^= spans & (left == (edge[1] > 0))
            if s["kind"] not in ("line", "arc"):
                raise ValueError("extrusion_distance supports lines and circular arcs only")
            if s["kind"] == "line":
                t = (((p-a) @ edge) / length2).clamp(0., 1.)
                distances.append(_norm((p-a) - t[..., None]*edge))
                continue

            c = vec(s["center"])
            radius = _norm(a-c)
            if radius <= 0 or not torch.isclose(radius, _norm(b-c), rtol=1e-10, atol=0.):
                raise ValueError("arc endpoints must share a positive radius")
            r = _norm(p-c)
            ccw = s.get("ccw", True)
            inside ^= (r < radius) & (left != ccw)

            # A radial foot on the swept side of the chord belongs to the
            # trimmed arc, including major arcs. Otherwise an endpoint wins.
            # Multiply the side test by r to avoid division at the center.
            foot_side = _cross(edge, (p-c)*radius - (a-c)*r[..., None])
            on_arc = (foot_side <= 0) if ccw else (foot_side >= 0)
            end = torch.minimum(_norm(p-a), _norm(p-b))
            distances.append(torch.where(on_arc, (r-radius).abs(), end))
    nearest = torch.stack(distances).min(dim=0).values
    return torch.where(inside, -nearest, nearest)


def _normal_depth(profile, direction, vec, frame):
    # An oblique direction may happen to be normal at the current iterate.
    # Accept constant directions, a single variable component on a principal
    # normal, or the builder's symbolic normal times a scalar depth.
    x, y = profile["x_dir"], profile["y_dir"]
    if all(d["op"] == "const" for d in direction):
        v = vec(direction) @ frame
        if _norm(v[:2]) > 1e-13 * v[2].abs():
            raise ValueError("oblique extrusion is unsupported")
        return v[2]
    for i in range(3):
        if (torch.all(frame[i, :2] == 0)
                and all(e == dict(op="const", value=0.) for j, e in enumerate(direction) if j != i)):
            return (vec(direction) @ frame)[2]
    depth = direction[0].get("b")
    for i in range(3):
        j, k = (i+1) % 3, (i+2) % 3
        normal = dict(op="sub", a=dict(op="mul", a=x[j], b=y[k]),
                      b=dict(op="mul", a=x[k], b=y[j]))
        if direction[i] != dict(op="mul", a=normal, b=depth):
            raise ValueError("use a scalar extrusion depth for variable dimensions")
    return (vec(direction) @ frame)[2]


def extrusion_distance(spec, theta, points, program):
    if theta.shape != (spec["num_params"],) or points.ndim < 1 or points.shape[-1] != 3:
        raise ValueError("expected theta of shape (num_params,) and points of shape (..., 3)")
    if theta.device != points.device:
        raise ValueError("theta and points must share a device")
    if any(t.dtype not in (torch.float32, torch.float64) for t in (theta, points)):
        raise TypeError("expected float32 or float64 inputs")
    if not torch.isfinite(points).all() or not torch.isfinite(theta).all():
        raise ValueError("nonfinite input")
    theta, p = theta.double(), points.double()
    if spec.get("systems"):
        theta = with_solved(program, theta)

    def vec(items):
        v = torch.stack([_scalar(e, theta) for e in items])
        if not torch.isfinite(v).all():
            raise ValueError("nonfinite CAD expression")
        return v

    node = spec["nodes"][spec["output"]]
    while node["op"] in ("translate", "rotate"):
        if node["op"] == "translate":
            p = p - vec([node[k] for k in "xyz"])
        else:
            angles = vec([node[k + "_deg"] for k in "xyz"])
            # Solid.rotate uses Rx @ Ry @ Rz. Undo it on row vectors.
            p = p @ rpy_to_matrix_torch(-torch.deg2rad(angles)).T
        node = spec["nodes"][node["target"]]
    if node["op"] != "extrude":
        raise ValueError("expected a single extrusion with optional rotate and translate")
    profile = node["profile"]
    if any(e["op"] != "const" for k in ("x_dir", "y_dir") for e in profile[k]):
        raise ValueError("use rotate for variable sketch axes")
    x, y = vec(profile["x_dir"]), vec(profile["y_dir"])
    frame = torch.stack([x, y, torch.linalg.cross(x, y)], dim=1)
    if not torch.allclose(frame.T @ frame, torch.eye(3, device=p.device, dtype=p.dtype),
                          rtol=0., atol=1e-13):
        raise ValueError("expected orthonormal sketch axes")
    depth = _normal_depth(profile, node["direction"], vec, frame)
    if depth == 0:
        raise ValueError("zero extrusion depth")
    local = (p - vec(profile["origin"])) @ frame
    planar = _section([profile, *node.get("holes", [])], local[..., :2], vec)
    z = local[..., 2] * depth.sign()
    slab = torch.maximum(-z, z-depth.abs())
    # Distance to a Cartesian product. Beyond both trims the closest point
    # lies on the rim. Inside both, the nearer supporting boundary wins.
    rim = _norm(torch.stack([planar, slab], dim=-1))
    d = torch.where((planar > 0) & (slab > 0), rim, torch.maximum(planar, slab))
    # A shared parameter vector may have no active entries for this part.
    d = d + theta[:0].sum()
    if not torch.isfinite(d).all():
        raise ValueError("nonfinite extrusion distance")
    if d.requires_grad:
        contact = d.detach() == 0

        def check_contact(g):
            if torch.any(contact & (g != 0)):
                raise _solidgrad.DiffError("extrusion distance derivative at exact contact")
            return g

        d.register_hook(check_contact)
    return d
