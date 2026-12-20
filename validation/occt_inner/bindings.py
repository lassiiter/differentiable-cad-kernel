"""Compare the extension's inspectable API with the stub and check derivative keywords."""
import ast
import hashlib
import inspect
import json
from pathlib import Path
import sys

import solidgrad
import solidgrad._solidgrad as native
import numpy as np
import torch

from models import environment, serialize

STUB = Path("python/solidgrad/_solidgrad.pyi")


def signatures():
    stubs, live = {}, {}
    for c in ast.parse(STUB.read_text()).body:
        if not isinstance(c, ast.ClassDef):
            continue
        stubs[c.name] = {}
        for f in c.body:
            if not isinstance(f, ast.FunctionDef):
                continue
            args = f.args
            assert not (args.vararg or args.kwarg or args.kwonlyargs or args.posonlyargs)
            decorators = [node.id for node in f.decorator_list]
            prop = "property" in decorators
            names = [x.arg for x in args.args]
            if "staticmethod" not in decorators:
                assert names.pop(0) == "self"
            defaults = [ast.literal_eval(d) for d in args.defaults]
            stubs[c.name][f.name] = "property" if prop else [names, defaults]

    for cls, typ in vars(native).items():
        if cls == "DcadError" and typ is native.SolidGradError:
            continue  # Compatibility alias for dcad._dcad.
        if cls.startswith("_") or not inspect.isclass(typ):
            continue
        live[cls] = {}
        for name in vars(typ):
            if name.startswith("_"):
                continue
            value = getattr(typ, name)
            if inspect.isgetsetdescriptor(value):
                live[cls][name] = "property"
                continue
            params = list(inspect.signature(value).parameters.values())
            if params and params[0].name == "self":
                params.pop(0)
            assert all(p.kind == p.POSITIONAL_OR_KEYWORD for p in params)
            live[cls][name] = [[p.name for p in params],
                               [p.default for p in params if p.default is not p.empty]]

    assert stubs.keys() == live.keys()
    mismatch = {}
    for cls in sorted(live):
        for key in sorted(stubs[cls].keys() | live[cls].keys()):
            if stubs[cls].get(key) != live[cls].get(key):
                mismatch[cls+"."+key] = [stubs[cls].get(key), live[cls].get(key)]
    return dict(stub_sha256=hashlib.sha256(STUB.read_bytes()).hexdigest(),
                live=live, mismatch=mismatch, members=sum(map(len, live.values())))


def probe():
    m = solidgrad.Model()
    values = [32., 33., 97.]
    p = [m.param(name, v) for name, v in zip("abh", values)]
    model = m.compile(m.cone(*p, segments=96))
    x = torch.tensor(values, dtype=torch.float64, requires_grad=True)

    def forward(t):
        return model.forward_with_normals(t, circle_segments=64, height_segments=2,
                                          mesh_dtype=torch.float64, retain_handle=True)
    v, _, n, _, _, meta = forward(x)
    handle = meta.handle
    sig = handle.signature
    assert sig.as_tuple() == (sig.vertices, sig.edges, sig.faces, sig.loops, sig.connectivity_hash)
    assert len(v) == 194
    loss = v[:, :2].norm(dim=1).mean()
    expected = np.array([96/194, 96/194, 0.])
    radius = torch.autograd.grad(loss, x, retain_graph=True)[0].numpy()
    assert np.max(abs(radius-expected)) < 1e-9

    def unpack(b):
        return np.frombuffer(b, "<f8").reshape(-1, 3)

    vel = np.stack([unpack(handle.forward_velocities_bytes(param_idx=k)) for k in range(3)])
    rng = np.random.default_rng(193)
    w, u = [rng.normal(size=a.shape).astype("<f8") for a in (v, n)]
    pos, _ = handle.backward_bytes(grad_vertices_f64_bytes=w.tobytes())
    joint, _ = handle.backward_with_normals_bytes(grad_vertices_f64_bytes=w.tobytes(),
                                                 grad_normals_f64_bytes=u.tobytes())
    chain = np.einsum("ijk,jk->i", vel, w)
    autograd = torch.autograd.grad((v*torch.tensor(w)).sum()+(n*torch.tensor(u)).sum(), x)[0].numpy()
    assert max(abs(chain-pos)) < 1e-8 and max(abs(autograd-joint)) < 1e-8

    def fields(z):
        pts, _, normals, *_ = forward(z)
        return pts.numpy(), normals.numpy(), pts[:, :2].norm(dim=1).mean().item()

    rows = []
    for h in (1e-3, 5e-4):
        for k, delta in enumerate(h*torch.eye(3, dtype=x.dtype)):
            a, b = fields(x.detach()+delta), fields(x.detach()-delta)
            dv, dn, dr = [(q-r)/(2*h) for q, r in zip(a, b)]
            err = [abs(dr-expected[k]), np.max(abs(vel[k]-dv)),
                   abs((dv*w).sum()-pos[k]), abs((dv*w).sum()+(dn*u).sum()-joint[k])]
            rows.append(dict(h=h, k=k, error=err))
    return dict(signature=sig.as_tuple(), radius=radius, expected=expected, chain=chain,
                position=pos, joint=joint, autograd=autograd, rows=rows,
                ok=max(max(r["error"]) for r in rows) < 1e-6)


if __name__ == "__main__":
    data = dict(environment=environment(), **signatures(), cone=probe())
    print(data["members"], data["mismatch"], data["cone"]["rows"])
    Path(sys.argv[1]).write_text(json.dumps(data, default=serialize, allow_nan=False, indent=2)+"\n")
    raise SystemExit(int(bool(data["mismatch"]) or not data["cone"]["ok"]))
