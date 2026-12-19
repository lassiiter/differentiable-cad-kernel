"""Read back posed upper and lower rails and compare ordinary mesh indices."""

from collections import Counter
import argparse
import json
from pathlib import Path

import numpy as np

from validate_drilled_rounds import matrix
from validate_joined_motion import K, PARAMS, errors, run, sample, steps
from validate_bore_web import reference


def canonical(m):
    def triangles():
        it = iter(m["indices"])
        for a, b, c in zip(it, it, it, strict=True):
            yield min((a, b, c), (b, c, a), (c, a, b))
    return Counter(triangles())


def probe(row, worker, *, check_mesh=False):
    x = np.array(row["x"])
    R = matrix([*x[:4], *x[7:9]])

    def get(y, read_back=True):
        request = {**row, "path": "", "x": y.tolist(), "read_back": read_back, "check_mesh": check_mesh}
        print(json.dumps(request), file=worker.stdin, flush=True)
        return json.loads(worker.stdout.readline())

    def read(q):
        # In shell traversal order, the bottom runs backward on each wall.
        walls = np.array(q["walls"])
        if walls.shape != (2, 2*K, 6):
            raise ValueError("unexpected wall subdivision")
        return np.vstack((walls[:, K-1::-1, :].reshape(-1, 6), walls[:, K:, :].reshape(-1, 6)))

    def placed(y):
        lo = sample(y.astype(np.longdouble))
        hi = lo.copy()
        hi[:, 2] += y[2]
        fields = np.vstack((lo, hi))
        fields[:, :3] = fields[:, :3] @ R.T+row["shift"]
        fields[:, 3:] = fields[:, 3:] @ R.T
        return fields

    base = get(x)
    if check_mesh:
        row["meshes"] = {n: base[n]["checks"] for n in ("24", "48")}
    raw = get(x, False)
    rates = np.array([r["rates"] for r in raw]) @ R.T
    row["base"] = errors(read(base), placed(x))
    probes = []
    for col, i in enumerate(PARAMS):
        v = np.tile(rates[:, col].reshape(-1, 6), (2, 1))
        for h in steps(abs(row["gap"])):
            ends, buffers = [], []
            for sign in (1, -1):
                y = x.copy()
                y[i] += sign*h
                b = get(y)
                fields = read(b)
                buffers.append(fields)
                entry = dict(sign=sign, residuals=errors(fields, placed(y)))
                volume = reference(row["scope"], y.tolist(), row["shift"])["mm3"]
                for n in ("24", "48"):
                    a, m = base[n], b[n]
                    same = (a["indices"] == m["indices"] and a["faces"] == m["faces"]
                            and a["vertices"] == m["vertices"])
                    entry[n] = dict(layout=same, same_triangles=same or canonical(a) == canonical(m),
                                    open=m["open"], overused=m["overused"], volume_rel=abs(m["mass"]/volume-1))
                    if check_mesh:
                        entry[n]["checks"] = m["checks"]
                ends.append(entry)
            ordinary = errors(v, (buffers[0]-buffers[1])/(2*h))
            probes.append(dict(parameter=i, h=h, ends=ends, ordinary=ordinary))
    row["probes"] = probes
    return (max(row["base"]) < 1e-7 and all(max(p["ordinary"]) < 1e-6 and
            all(max(e["residuals"]) < 1e-7 and all(e[n]["layout"] and e[n]["open"] == e[n]["overused"] == 0
                and e[n]["volume_rel"] < .01 for n in ("24", "48")) for e in p["ends"]) for p in probes))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("binary", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    raise SystemExit(0 if run(args.binary, args.output, probe) else 1)
