"""Compare real dcad PyTorch calls with a separate typed native worker."""

import argparse
from functools import partial
import hashlib
import json
from pathlib import Path
import tempfile

import cadquery as cq
import numpy as np
import torch

from solidgrad import _solidgrad
from check_bore_study import require
from probe_double_drilled_rounds import part
from validate_joined_bores import geometry
from validate_joined_gradients import weight
from validate_joined_replay import load
from validate_joined_stock import cohort, mixed, reference, RES, run


def theta(row, x):
    return x[:3]+x[4:] if row["scope"] == "plain" else x.copy()


def capture(p, x, n):
    return _solidgrad.capture_joined(p.rust_program, x, int(n), 1)


def forward(p, x, q, n, dtype=torch.float64):
    return p.forward_with_normals(x, pre_captured=q, circle_segments=int(n), height_segments=1,
                                  mesh_dtype=dtype, expected_signature=q.signature, retain_handle=True)


def terms(v, n):
    def loss(x, offset, scale):
        w = torch.from_numpy(weight(len(x), offset))
        return (w*x+x.square()/(2*scale)).sum()
    return loss(v, 0, 2048), loss(n, 11, 16)


def state(p, x, q, n, raw, expected):
    y = torch.tensor(x, dtype=torch.float64, requires_grad=True)
    v, f, normal, attr, ids, meta = forward(p, y, q, n)
    require(meta.handle is q and meta.all_analytic and meta.signature == q.signature
            and min(meta.build_ms, meta.capture_ms) > 0, "metadata")
    require(len(v) == q.num_vertices and len(f) == q.num_triangles == len(ids)
            and len(normal) == q.num_corners == f.numel(), "dimensions")
    require(v.dtype == normal.dtype == torch.float64 and
            f.dtype == attr.dtype == ids.dtype == torch.int32, "types")
    require(not any(a.requires_grad for a in (f, attr, ids)), "integer gradient")
    require(torch.equal(attr.flatten(), torch.arange(len(normal), dtype=torch.int32)), "corner indexing")
    require(np.array_equal(f.flatten().numpy(), raw["indices"])
            and np.array_equal(ids.numpy(), raw["owners"]), "face buffers")
    pos, normals = v.detach().numpy(), normal.detach().numpy()
    errors = [float(np.max(np.abs(pos-raw["positions"]))), float(np.max(np.abs(normals-raw["normals"])))]
    a, b, c = (pos[f.numpy()]-pos[f[0, 0].item()]).transpose(1, 0, 2)
    volume = float(np.einsum("ij,ij->", a, np.cross(b, c))/6)
    require(volume > 0 and abs(volume-meta.volume) < 1e-8, "signed volume")
    with torch.no_grad():
        small = forward(p, y, q, n, torch.float32)
        for source, output in zip((v, f, normal, attr, ids), small[:5], strict=True):
            target = source.float() if source.is_floating_point() else source
            require(output.dtype == target.dtype and torch.equal(output, target)
                    and not output.requires_grad, "float32 or no_grad")
    lp, ln = terms(v, normal)
    grad = lambda loss, keep=True: torch.autograd.grad(loss, y, retain_graph=keep)[0]
    gp, gn = grad(lp), grad(ln)
    total = grad(lp+ln)
    require(torch.equal(grad(lp+ln, False), total), "retained backward")
    vertices, faces, _ = p.forward(y, pre_captured=q, height_segments=1, circle_segments=int(n))
    require(torch.equal(vertices, v) and torch.equal(faces, f), "position-only mesh")
    require(torch.equal(grad(terms(vertices, normal.detach())[0], False), gp), "position-only backward")
    errors += [float((total-gp-gn).abs().max()), float(np.max(np.abs(total.numpy()-expected)))]
    digest = hashlib.sha256()
    for field in (v, f, normal, attr, ids):
        digest.update(field.detach().numpy().tobytes())
    return dict(gradient=total.tolist(), errors=errors, volume=meta.volume, volume_check=volume,
                census=meta.census, vertices=len(v), corners=len(normal), sha256=digest.hexdigest(),
                build_ms=meta.build_ms, capture_ms=meta.capture_ms, backward_ms=meta.backward_timing_ms)


def key(r):
    return r["seed"], r["id"], r["reverse"], r.get("angle"), r["scope"], tuple(r["x"]), tuple(r["shift"])


def probe(row, worker, root, previous):
    scope, shift = row["scope"], row["shift"]
    p = part(scope, row["x"], shift)
    edited = mixed(row)
    expected = row["expected"] = reference(scope, edited, shift)["mm3"]
    base, edit = theta(row, row["x"]), theta(row, edited)
    prior = previous[key(row)]
    row["graph_sha256"] = hashlib.sha256(p.spec_json.encode()).hexdigest()
    require(row["graph_sha256"] == prior["graph_sha256"], "serialized program")
    msg = dict(**row, spec=p.spec_json, edited=edited, buffers=True, timing=False, path="")
    print(json.dumps(msg), file=worker.stdin, flush=True)
    raw = json.loads(worker.stdout.readline())
    row["result"] = {}
    for n in RES:
        q = capture(p, base, n)
        ref = prior["result"][n]["states"]
        a = state(p, base, q, n, raw[n][0], ref[0]["gradient"])
        child = q.trial(edit)
        require(q.same_mesh_layout(child), "stock edit layout")
        del q
        try:
            child.trial([1.]+edit[1:])
        except _solidgrad.CadBuildError:
            pass
        else:
            raise ValueError("invalid stock accepted")
        b = state(p, edit, child, n, raw[n][1], ref[1]["gradient"])
        row["result"][n] = dict(signature=child.signature.as_tuple(), states=[a, b])
        if n == "48":
            path = root/"accepted.step"
            path.write_bytes(child.export_step_bytes())
            row["step"] = geometry(cq.importers.importStep(str(path)).val(), dict(row, x=edited))
            path.unlink()
    return (row["step"]["ok"] and abs(row["step"]["volume"]/expected-1) < 1e-8 and
            all(max(s["errors"][:2]) < 1e-7 and max(s["errors"][2:]) < 1e-6
                for q in row["result"].values() for s in q["states"]))


def inputs():
    digest = hashlib.sha256(Path(_solidgrad.__file__).read_bytes()).hexdigest()
    for row in cohort():
        yield dict(**row, extension=digest, torch=torch.__version__)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("binary", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    prior = load(Path("docs/results/joined-program"), "program")
    lookup = {key(r): r for r in prior["rows"]}
    require(len(lookup) == 232, "duplicate prior id")
    with tempfile.TemporaryDirectory() as tmp:
        ok = run(args.binary, args.output, partial(probe, root=Path(tmp), previous=lookup), inputs)
    raise SystemExit(0 if ok else 1)
