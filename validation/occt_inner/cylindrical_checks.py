"""Independent checks of circular-segment moment integration, including all Jacobian rows."""
import json
from pathlib import Path
import sys

import numpy as np
import torch

from cylindrical_moments import corrected, rim_edges
from models import environment, serialize, exact, LABELS
import notch_depth as depth
from operations import attempt
import window_pose as pose

FLOOR = np.array([100., .1, .1, .1, 1., 1., 1., 1., 1., 1., 10.])
INDEX = [0, 10, 1, 2, 3]
LIMIT = dict(value=1e-9, analytic=1e-8, fresh=5e-6, frozen=5e-6, occt=5e-6)


def check(module, kind, z):
    model = module.build(kind, z, True)

    def native(x):
        return model.forward_with_normals(x, circle_segments=192, height_segments=2,
                                          mesh_dtype=torch.float64, retain_handle=True)

    def ref(t):
        s = module.build(kind, t, False)
        return np.r_[exact(s), s.Area()]

    def jac(y):
        return np.stack([torch.autograd.grad(q, x, retain_graph=True)[0].numpy() for q in y])

    def relative(a, b, scale=FLOOR):
        return abs(a-b)/np.maximum(abs(b), scale)

    x = torch.tensor(z, requires_grad=True)
    v, f, n, nf, _, meta = native(x)
    y = corrected(v, f, n, nf)
    dy = jac(y)
    formula = module.formula(kind, x)
    dg = jac(formula)
    value = y.detach().numpy()
    reference = ref(z)
    analytic = formula.detach().numpy()
    gates = dict(value=max(relative(value, reference).max(),
                           relative(value[INDEX], analytic, FLOOR[INDEX]).max()),
                 analytic=relative(dy[INDEX], dg, FLOOR[INDEX, None]).max())

    def sample(t):
        a, b, c, d, _, _ = native(torch.tensor(t))
        def replay(fn):
            raw = fn(t.tolist())
            return torch.tensor(np.frombuffer(raw, dtype=np.float64).reshape(-1, 3))
        v1 = replay(meta.handle.evaluate_frozen_f64_bytes)
        n1 = replay(meta.handle.evaluate_frozen_normals_f64_bytes)
        return dict(x=t, fresh=corrected(a, b, c, d).numpy(),
                    frozen=corrected(v1, f, n1, nf).numpy(), occt=ref(t),
                    same_faces=torch.equal(b, f), same_normal_indices=torch.equal(d, nf))

    probes = []
    for h in (1e-4, 5e-5):
        for i, e in enumerate(h*np.eye(len(z))):
            lo, hi = sample(z-e), sample(z+e)
            fd = {k: (hi[k]-lo[k])/(2*h) for k in ("fresh", "frozen", "occt")}
            errors = {k: relative(dy[:, i], q) for k, q in fd.items()}
            for k, q in errors.items():
                gates[k] = max(gates.get(k, 0), q.max())
            probes.append(dict(i=i, h=h, minus=lo, plus=hi, fd=fd, relative=errors))
    return dict(vertices=len(v), arc_edges=len(rim_edges(v, f, n, nf)[0]), value=value,
                analytic=analytic, analytic_jac=dg, reference=reference, jac=dy, probes=probes,
                maxima=gates, ok=all(gates[k] < lim for k, lim in LIMIT.items()))


if __name__ == "__main__":
    out = Path(sys.argv[1])
    data = dict(environment=environment(), outputs=LABELS+["area"], formula_index=INDEX, floor=FLOOR,
                segments=192, limits=LIMIT, cases={})
    jobs = [(k, depth, k, [18., 2.25, 2.5, 10., 7.]) for k in depth.CASES]
    jobs += [(f"{k}{i}", pose, k, z) for i, z in enumerate(pose.TRIALS) for k in ("solid", "hollow")]
    for label, module, kind, z in jobs:
        row = attempt(lambda: check(module, kind, np.array(z)))
        row.update(kind=kind, x=z, parameters=module.PARAM)
        data["cases"][label] = row
        print(label, row["ok"], row.get("maxima", row.get("exception")), flush=True)
        out.write_text(json.dumps(data, indent=2, allow_nan=False, default=serialize)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"].values())))
