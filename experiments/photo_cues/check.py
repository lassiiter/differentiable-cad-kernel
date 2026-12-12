"""Projected vertex and corner normal derivative smoke tests at image seeds."""
import json
from pathlib import Path
from time import perf_counter

import numpy as np
import torch
from parts import KINDS, build, geometry, initial


def check(folder):
    p = json.loads((folder/"input.json").read_text())
    k = KINDS[folder.name]
    a = initial(k, p)
    m = build(k, a)
    x = torch.tensor(list(a.values()), dtype=torch.float64)
    v, f, n, sig = geometry(m, x)
    torch.manual_seed(1)
    w, b = torch.randn_like(v), torch.randn_like(n)

    def fun(arg, native=False):
        verts, faces, normals, _ = geometry(m, arg, sig, native=native)
        assert faces.shape == f.shape and verts.shape == v.shape
        return torch.stack([(verts*w).sum(), (normals*b).sum()])

    results = {}
    for mode in ("native", "hybrid"):
        results[mode] = torch.autograd.functional.jacobian(
            lambda arg: fun(arg, mode == "native"), x).numpy()
    for h in (0.0002, 0.001):
        results[str(h)] = torch.stack([(fun(x+i)-fun(x-i))/(2*h)
                                       for i in torch.eye(len(x), dtype=x.dtype)*h], 1).numpy()
    for mode in ("native", "hybrid"):
        for s in (slice(None, -3), slice(-3, None)):
            ref = results["0.001"][:, s]
            error = np.linalg.norm(results[mode][:, s]-ref, axis=1)
            rel = error / np.maximum(1., np.linalg.norm(ref, axis=1))
            print(folder.name, mode, s, rel, flush=True)
    return dict(keys=list(a), derivatives={key: arr.tolist() for key, arr in results.items()})


if __name__ == "__main__":
    torch.set_num_threads(1)
    start = perf_counter()
    checks = {d.name: check(d) for d in sorted(Path("scratch/packets").iterdir())}
    Path("checks.json").write_text(json.dumps(checks, indent=2))
    print(perf_counter()-start)
