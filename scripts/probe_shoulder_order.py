"""Compare oriented triangle sets at each failed shoulder edit."""
import argparse
from collections import Counter
import json
from pathlib import Path

import torch

from check_bore_study import require
from check_separated_motion import read
from validate_stepped_cavities import MIX, NAMES, cases, pilot, plan


def triangles(faces):
    return Counter(min((a, b, c), (b, c, a), (c, a, b)) for a, b, c in faces.tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(**pilot.header(), rows=[])
    for i, (s, r) in enumerate(zip(cases(True), read(args.folder, "rmotion")["rows"], strict=True)):
        require(s == r["spec"], i)
        if r["ok"]:
            continue
        p = plan(s)
        t = p.initial_theta(dtype=torch.float64).detach()
        def build(q):
            return p.forward_with_normals(q, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
        v, f, *_ = build(t)
        base = triangles(f)
        floor = s["q"][2] if s["low"] else 10.-s["q"][2]
        angle = torch.deg2rad(t[-2])
        z = torch.cos(angle)*v[:, 2]-torch.sin(angle)*(v[:, 1]-t[-1])
        for q in r["probes"]:
            name = q["name"]
            d = t.new_tensor(MIX) if name == "mixed" else torch.eye(len(t), dtype=t.dtype)[NAMES.index(name)]
            for e in q["ends"]:
                if e["layout"]:
                    continue
                x = t+e["sign"]*q["step"]*d
                _, g, *_ = build(x)
                changed = (f != g).any(1)
                fresh = triangles(g)
                row = dict(index=i, name=name, sign=e["sign"], step=q["step"],
                           changed=int(changed.sum()), missing=sum((base-fresh).values()),
                           added=sum((fresh-base).values()), floor_error=float((z[f[changed].long()]-floor).abs().max()))
                require(row["changed"] == e["changed"], row)
                data["rows"].append(row)
        print(i, len(data["rows"]), flush=True)
        args.output.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")
