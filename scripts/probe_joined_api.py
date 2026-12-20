"""Generate partial placements and an explicit identity completion for each."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from time import perf_counter

import solidgrad as dc
from solidgrad import _solidgrad
from time_joined_replay import inputs
from validate_joined_torch import capture, part, RES


def cases():
    for row in inputs():
        for mask in range(8):
            x = row["x"].copy()
            x[7] = 23. if mask & 1 else 0.
            x[8] = -31. if mask & 2 else 0.
            shift = [1.7, -.8, 2.3] if mask & 4 else [0.]*3
            for n in RES:
                yield dict(row, x=x, shift=shift, mask=mask, segments=n)


def program(row):
    """Use only the transforms and parameters present in this variant."""
    m = dc.Model()
    mask, scope = row["mask"], row["scope"]
    x = row["x"]+row["shift"]
    columns = [i for i in range(15) if (i != 3 or scope != "plain")
               and (i != 7 or mask & 1) and (i != 8 or mask & 2) and (i < 12 or mask & 4)]
    params = [m.param(f"dim{i}", v) if i in columns else v for i, v in enumerate(x)]
    w, d, h, r = params[:4]
    body = m.cube(w, d, h)
    if scope == "one":
        body = body.fillet_edges(r, near=(0., 0., 4.))
    elif scope == "vertical":
        body = body.fillet_edges(r, direction=(0., 0., 1.))
    elif scope == "all":
        body = body.fillet(r)
    for i in (4, 9):
        radius, u, v = params[i:i+3]
        body = body.difference(m.cylinder(radius, h+2., segments=48).translate(u, v, -1.))
    if mask & 1:
        body = body.rotate(params[7], 0., 0.)
    if mask & 2:
        body = body.rotate(0., 0., params[8])
    if mask & 4:
        body = body.translate(*params[12:])
    return m.compile(body), columns


def completion(row):
    return part(row["scope"], row["x"], row["shift"], variable_shift=True)


def header():
    return dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                extension=sha256(Path(_solidgrad.__file__).read_bytes()).hexdigest(),
                probe=sha256(Path(__file__).read_bytes()).hexdigest())


def fingerprint(q):
    digest = sha256()
    for buf in (q.vertices_f64_bytes(), q.corner_normals_f64_bytes(), q.triangles_u32_bytes(),
                q.attr_triangles_u32_bytes(), q.triangle_faces_u32_bytes()):
        digest.update(buf)
    return digest.hexdigest()


def baseline(row):
    p, columns = program(row)
    full = completion(row)
    result = dict(columns=columns)
    for name, graph in (("compact", p), ("full", full)):
        start = perf_counter()
        try:
            q = capture(graph, graph.initial_theta().tolist(), row["segments"])
            result[name] = dict(seconds=perf_counter()-start, mesh=fingerprint(q))
        except dc.SolidGradError as exc:
            result[name] = dict(seconds=perf_counter()-start, error=repr(exc))
    return result


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("output", type=Path)
    args = ap.parse_args()
    data = dict(**header(), rows=[dict(case=r, result=baseline(r)) for r in cases()])
    args.output.write_text(json.dumps(data, separators=(",", ":"), allow_nan=False)+"\n")
    for key in ("compact", "full"):
        print(key, sum("mesh" in z["result"][key] for z in data["rows"]), len(data["rows"]))
    print(data["rows"][0])
