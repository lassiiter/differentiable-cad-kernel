"""Reciprocal field comparisons for clipped sector cuts, with split normals."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.spatial import cKDTree
import torch

from models import environment, serialize
from operations import attempt
from sector_bores import build, NAMES

LIMIT = 1e-6
SEED = 14073


def pair(base, changed):
    assert len(changed) == len(base), (len(base), len(changed))
    d, idx = cKDTree(changed).query(base, k=2)
    j = idx[:, 0]
    assert np.array_equal(np.sort(j), np.arange(len(base))), "non-bijective"
    rev, back = cKDTree(base).query(changed[j], k=2)
    assert np.array_equal(back[:, 0], np.arange(len(base))), "non-reciprocal"
    assert all(np.all(2*q[:, 0] < q[:, 1]) for q in (d, rev)), "ambiguous"
    return j


def corner_pair(base, changed):
    # Welded split faces may have multiple EXACT copies of a corner. A
    # permutation inside such a group cannot change any fresh value. Require
    # equal multiplicity after rebuilding, then expand back to every slot.
    groups, inv, n = np.unique(base, axis=0, return_inverse=True, return_counts=True)
    values, keys, m = np.unique(changed, axis=0, return_inverse=True, return_counts=True)
    mapping = pair(groups, values)
    assert np.array_equal(n, m[mapping]), "changed corner multiplicity"
    order = np.argsort(mapping[inv.ravel()], kind="stable")
    ids = np.empty(len(base), dtype=int)
    ids[order] = np.argsort(keys.ravel(), kind="stable")
    assert np.array_equal(changed[ids], values[mapping[inv.ravel()]])
    return ids


def roundoff_pair(base, changed):
    """Collapse normal roundoff for correspondence only, never for derivatives."""
    def groups(keys):
        # Keep positions exact and distinguish all corners separated by more
        # than 2e-13 in normal space. Validate the diameter of every group.
        pairs = cKDTree(keys).query_pairs(2e-13, output_type="ndarray")
        a, b = pairs.T
        same = np.all(keys[a, :3] == keys[b, :3], axis=1)
        rep = np.arange(len(keys))
        np.minimum.at(rep, b[same], a[same])
        assert np.array_equal(rep[a[same]], rep[b[same]])
        assert np.max(np.linalg.norm(keys-keys[rep], axis=1)) <= 2e-13
        ids, inv, n = np.unique(rep, return_inverse=True, return_counts=True)
        return keys[ids], inv.ravel(), n

    a, i, n = groups(base)
    b, j, m = groups(changed)
    match = pair(a, b)
    assert np.array_equal(n, m[match]), "changed roundoff group multiplicity"
    ids = np.empty(len(base), dtype=int)
    ids[np.argsort(match[i], kind="stable")] = np.argsort(j, kind="stable")
    assert np.array_equal(j[ids], match[i])
    return ids


def corners(case, pos, normal, f, af, lookup, mode):
    keys = np.c_[pos[lookup], normal]
    if mode != "incident" or case["kind"] != "disk" or case["x"][3] != 180:
        return keys
    # At a half turn the two meridians share an axis and outward
    # normal. Label axial wall corners by the side of the incident
    # triangles. Verify every such triangle independently.
    side = np.zeros(len(normal))
    axial = (np.linalg.norm(keys[:, :2], axis=1) < 1e-8) & (abs(normal[:, 2]) < 1e-8)
    for j in np.flatnonzero(axial):
        faces = f[np.any(af == j, axis=1)]
        xx = pos[faces, 0].ravel()
        signs = np.unique(np.sign(xx[abs(xx) > 1e-8]))
        assert len(signs) == 1 and len(faces)
        side[j] = signs[0]
    assert np.array_equal(sorted(side[axial]), [-1, -1, 1, 1])
    return np.c_[keys, side]


def check(case, count, mode):
    x = np.array(case["x"])
    model = build(case["kind"], x, case["reverse"])
    return check_model(case, count, mode, model, NAMES)


def check_model(case, count, mode, model, names, *, steps=(1e-4, 5e-5), key_fn=None):
    x = np.array(case["x"])

    def native(t):
        v, f, n, af, _, meta = model.forward_with_normals(
            t, circle_segments=count, height_segments=2, mesh_dtype=torch.float64,
            retain_handle=True)
        pos, normal = v.detach().numpy(), n.detach().numpy()
        lookup = np.full(len(n), -1, dtype=int)
        lookup[af.numpy()] = f.numpy()
        assert np.all(lookup >= 0) and np.array_equal(lookup[af.numpy()], f.numpy())
        assert max(abs(np.linalg.norm(normal, axis=1)-1)) < 1e-9
        if key_fn is None:
            keys = corners(case, pos, normal, f.numpy(), af.numpy(), lookup, mode)
        else:
            keys = key_fn(t.detach().numpy(), pos, normal, f.numpy(), af.numpy(), lookup)
        return (v, n), (pos, keys), meta.handle

    t = torch.tensor(x, requires_grad=True)
    tensors, base, handle = native(t)
    rng = np.random.default_rng(SEED)
    weights, jac = [], []
    for a in tensors:
        w = rng.normal(size=(3, *a.shape))
        w /= np.linalg.norm(w, axis=(1, 2), keepdims=True)
        weights.append(w)
        jac.append(np.stack([torch.autograd.grad((a*torch.tensor(q)).sum(), t,
                           retain_graph=True)[0].numpy() for q in w]))
    jac = np.array(jac)

    def sample(z):
        data, keys, _ = native(torch.tensor(z))
        match = pair if mode == 'strict' else corner_pair
        if mode == "roundoff":
            match = roundoff_pair
        ids = [pair(base[0], keys[0]), match(base[1], keys[1])]
        assert np.array_equal(keys[1][ids[1], :3], keys[0][ids[0]][corner_nodes])
        fresh = [q.numpy()[i] for q, i in zip(data, ids)]
        replay = [np.frombuffer(fn(z.tolist()), np.float64).reshape(-1, 3)
                  for fn in (handle.evaluate_frozen_f64_bytes,
                             handle.evaluate_frozen_normals_f64_bytes)]
        return fresh, replay

    corner_nodes = cKDTree(base[0]).query(base[1][:, :3])[1]

    def probe(h, k):
        e = h*np.eye(len(x))[k]
        plus, minus = sample(x+e), sample(x-e)
        fd = [[(a-b)/(2*h) for a, b in zip(p, m)] for p, m in zip(plus, minus)]
        diff = [np.linalg.norm(a-b, axis=1) for a, b in zip(*fd)]
        dot = np.array([[np.einsum("ij,kij->k", q, w) for q, w in zip(v, weights)] for v in fd])
        err = abs(dot-jac[:, :, k])
        worst = [dict(index=q.argmax(), key=b[q.argmax()], fresh=a[q.argmax()], frozen=c[q.argmax()])
                 for q, b, a, c in zip(diff, base, *fd)]
        return dict(worst=worst, maxima=[q.max() for q in diff],
                    mismatches=[sum(q >= LIMIT) for q in diff], projected=dot,
                    projection_error=err.max(axis=(0, 2)),
                    ok=err.max() < LIMIT and all(q.max() < LIMIT for q in diff))

    probes = []
    for h in steps:
        for k, name in enumerate(names):
            result = attempt(lambda: probe(h, k))
            probes.append(dict(h=h, parameter=name, **result))
    return dict(counts=list(map(len, base)), jac=jac, probes=probes,
                duplicates=len(base[1])-len(np.unique(base[1], axis=0)),
                ok=all(q["ok"] for q in probes))


if __name__ == "__main__":
    folder = Path(__file__).resolve().parents[2]/"docs/results/occt_inner/fixtures"
    out = Path(sys.argv[1])
    mode = sys.argv[2]
    assert mode in ('strict', 'duplicates', 'incident')
    rows = []
    for stem in ("sector_crossing76", "crossing_wide76"):
        for case in json.loads((folder/f"{stem}.json").read_text())["cases"]:
            for count in map(int, sys.argv[3:]):
                row = attempt(lambda: check(case, count, mode))
                row.update({k: case[k] for k in ("kind", "rim", "x", "reverse")})
                row["segments"] = count
                rows.append(row)
                print(case["kind"], case["rim"], case["x"][3], count, row["ok"],
                      [q["parameter"] for q in row.get("probes", []) if not q["ok"]],
                      row.get("exception", "")[:80], flush=True)
                data = dict(mode=mode, environment=environment(), limit=LIMIT, seed=SEED,
                            fields=["positions", "normals"], cases=rows)
                out.write_text(json.dumps(data, indent=2, allow_nan=False, default=serialize)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in rows)))
