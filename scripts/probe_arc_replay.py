"""Move a bore toward the corner inside the correspondence distance."""
import argparse
from itertools import product
import json
from pathlib import Path
import torch
import solidgrad as dc
from probe_bore_finish import vectors
from validate_arc_clearance import header, plan, plate, spec


def inputs():
    for angle, gap, end in product((30., 32., 33.75, 45., 49., 58.), (.001, .0005), (.995, .5, .1, .02)):
        yield spec(3., 1., angle, gap, 22., -2., 0), end


def sample(s, end):
    p = plan(s)
    t = p.initial_theta(dtype=torch.float64)

    def capture(x):
        return p.forward_with_normals(x, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)

    base = capture(t)
    q = t.detach().clone()
    q[0] += s["gap"]*(1.-end)
    fresh = capture(q)
    h = base[-1].handle
    row = dict(spec=s, end=end, layout=h.same_mesh_layout(fresh[-1].handle),
               base=plate.measure(*base[:4]), fresh=plate.measure(*fresh[:4]))
    try:
        v = vectors(h.evaluate_frozen_f64_bytes(q.tolist()))
        n = vectors(h.evaluate_frozen_normals_f64_bytes(q.tolist()))
        row["replay"] = plate.measure(v, base[1], n, base[3])
        if row["layout"]:
            row["position"] = float((v-fresh[0]).abs().max().detach())
            row["normal"] = float((n-fresh[2]).abs().max().detach())
    except dc.SolidGradError as exc:
        row["refused"] = str(exc)
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(**header(), rows=[])
    with torch.no_grad():
        for s, end in inputs():
            r = sample(s, end)
            data["rows"].append(r)
            print(s["angle"], s["gap"], end, r["layout"],
                  plate.valid(r["replay"]) if "replay" in r else r["refused"], flush=True)
            args.output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")
