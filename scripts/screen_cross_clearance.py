"""Independent static spot check of angular placement and radial clearance."""

import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import random
import tempfile

from probe_cross_drill_motion import analytical, slope
from probe_cross_wall import header, screen

SEED = 930416
RESERVED = 714283


def cases(seed=SEED):
    draw = random.Random(seed).uniform
    for i in range(128):
        yield dict(gap=10.**draw(-4., -2.), azimuth=draw(-180., 180.),
                   side=(-1)**(i//2), direction=(-1)**i)


def evaluate(row):
    if not row["ok"]:
        return "build" if "error" in row else "mesh"
    if not analytical(row["seeding"]):
        return "fallback"
    if abs(row["wall"]/row["gap"]-1.) >= .02:
        return "wall"
    if abs(row["slope"]/row["target"]-1.) >= .01:
        return "slope"
    return "pass"


def flux(m):
    """Integrate the piecewise linear velocity field over each mesh patch."""
    import math
    import torch
    from probe_cross_drill_motion import model, vectors

    p = model(m["offset"], m["direction"], 0., m["azimuth"])
    t = torch.tensor([m["radius"]], dtype=torch.float64)
    v, f, n, attrs, _, meta = p.forward_with_normals(
        t, circle_segments=m["segments"], height_segments=1, mesh_dtype=t.dtype, retain_handle=True)
    rates = vectors(meta.handle.forward_velocities_bytes(0))
    a, b, c = v[f.long()].unbind(1)
    area = torch.cross(b-a, c-a, dim=1)/2
    contribution = (area*rates[f.long()].mean(dim=1)).sum(1)
    # Split normals separate the two surfaces even at their shared trim.
    angle = math.radians(m["azimuth"])
    z = v[:, 2]
    side = v.new_tensor([-math.sin(angle), math.cos(angle), 0.])
    up = v.new_tensor([0., 0., 1.])
    drill = -((v@side-m["offset"])[:, None]*side+(z-8.)[:, None]*up)/m["radius"]
    stock = (v-z[:, None]*up)/5.
    normals = n[attrs.long()]
    masks = {k: ((normals-u[f.long()]).norm(dim=2) < 1e-7).all(1)
             for k, u in (("drill", drill), ("stock", stock))}
    masks["caps"] = (normals[:, :, 2].abs() > 1.-1e-9).all(1)
    if not (sum(mask.int() for mask in masks.values()) == 1).all():
        raise ValueError("ambiguous face classification")
    return {k: dict(count=int(mask.sum()), rate=float(contribution[mask].sum()))
            for k, mask in masks.items()}


def inspect(source, path):
    from validate_cross_wall import trial
    group = json.loads(gzip.decompress(source.read_bytes()) if source.suffix == ".gz" else source.read_bytes())
    result = dict(**header(), source=group["revision"], rows=[])
    with tempfile.TemporaryDirectory() as tmp:
        for i, (conf, row) in enumerate(zip(cases(group["seed"]), group["rows"], strict=True)):
            if not conf.items() <= row.items():
                raise ValueError("clearance screen uses different inputs")
            if row["outcome"] != "slope":
                continue
            rec = trial(conf, Path(tmp)/"drill.step")
            rec["case"] = i
            for m in rec["motions"]:
                m["flux"] = flux(m)
                for q in m["probes"]:
                    for mode in ("mesh", "replay"):
                        if all(mode in e and e["layout"] and e["signature"] for e in q["ends"]):
                            a, b = [e[mode]["signed_mm3"] for e in q["ends"]]
                            q[mode+"_slope"] = (a-b)/(2*q["h"])
            result["rows"].append(rec)
    path.write_text(json.dumps(result, allow_nan=False, separators=(",", ":"))+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--inspect", type=Path, help="recheck all slope misses from this screen")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--reserved", action="store_true")
    group.add_argument("--seed", type=int, default=SEED)
    args = parser.parse_args()
    if args.inspect:
        inspect(args.inspect, args.output)
        raise SystemExit
    seed = RESERVED if args.reserved else args.seed
    result = dict(**header(), seed=seed, rows=[])
    for config in cases(seed):
        row = screen(config)
        row["target"] = slope(config["side"]*(3.5-config["gap"]), 1.5)
        row["outcome"] = evaluate(row)
        result["rows"].append(row)
        tmp = args.output.with_suffix(".tmp")
        tmp.write_text(json.dumps(result, allow_nan=False, separators=(",", ":"))+"\n")
        tmp.replace(args.output)
    print(dict(Counter(r["outcome"] for r in result["rows"])))
