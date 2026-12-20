"""Check ordinary f32 face ownership on every prism edit and extra hole arrangements."""

import argparse
import hashlib
import itertools
import json
from pathlib import Path
import resource
import subprocess

import torch

import solidgrad as dc
import solidgrad._solidgrad
from profile_bicubic_block import profile
from validate_opening_replay import measure, valid
from validate_polygon_extrusion import cases, model, SEED, CONFIRMATION


def controls():
    settings = itertools.product((.1, 1., 100.), (2, 3, 5), (False, True), range(4))
    for i, (scale, count, stagger, variant) in enumerate(settings):
        yield dict(id=i, scale=scale, holes=count, stagger=stagger, variant=variant,
                   x=[scale*.75, (1 if variant % 2 else -1)*scale*5.])


def control(r):
    m = dc.Model()
    s = r["scale"]
    k = r["variant"]
    radius, height = [m.param(name, x) for name, x in zip(("radius", "height"), r["x"])]
    w = (4*r["holes"]+2)*s
    outline = [(0, 0), (w, 0)]
    if k % 2:
        outline += [(w, 5*s), (6*s, 5*s), (6*s, 8*s)]
    else:
        outline += [(w, 8*s)]
    outline.append((0, 8*s))
    holes = []
    for j in range(r["holes"]):
        a = (3+4*j)*s
        b = (2.5 + (.3*(-1)**j if r["stagger"] else 0.))*s
        loop = [(a+dx*radius, b+dy*radius) for dx, dy in ((-1,-1),(1,-1),(1,1),(-1,1))]
        holes.append(loop[::-1] if j % 2 else loop)
    u = m.extrude(outline if k < 2 else outline[::-1], (0., 0., height), holes=holes)
    if k >= 2:
        u = u.rotate(31., -23., 16.).translate(3*s, -2*s, s)
    return m.compile(u)


def inspect(case, binary, extra):
    p = control(case) if extra else model(case)
    xs = [case["x"]]
    for i, h in itertools.product(range(len(case["x"])), (1e-5, -1e-5, 5e-6, -5e-6)):
        x = case["x"].copy()
        x[i] += h
        xs.append(x)
    data = "".join(json.dumps(dict(spec=p.spec_json, x=x))+"\n" for x in xs)
    output = subprocess.run([binary], input=data, capture_output=True, text=True, check=True).stdout
    case["checks"] = checks = list(map(json.loads, output.splitlines()))
    if extra:
        for x, q in zip(xs, checks, strict=True):
            u = torch.tensor(x, dtype=torch.float64)
            b = p.forward_with_normals(u, mesh_dtype=u.dtype, circle_segments=32)
            q["capture"] = measure(*b[:4])
            s, count = case["scale"], case["holes"]
            w = (4*count+2)*s
            area = w*8*s-4*count*x[0]**2
            if case["variant"] % 2:
                area -= (w-6*s)*3*s
            v = area*abs(x[1])
            q["volume_rel"] = abs(q["volume_mm3"]/v-1)
            q["capture_rel"] = abs(q["capture"]["signed_mm3"]/v-1)
            q["ok"] = q["ok"] and valid(q["capture"]) and q["volume_rel"] < 1e-5 and q["capture_rel"] < 1e-9
    return len(xs) == len(checks) and all(q["ok"] for q in checks)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--mode", choices=("dev", "reserved", "extra", "cost", "confirmation"), default="dev")
    parser.add_argument("--binary", type=Path, default=Path("target/release/examples/inspect_prism"))
    args = parser.parse_args()
    seed = {"reserved": SEED, "confirmation": CONFIRMATION}.get(args.mode)
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  mode=args.mode, seed=seed,
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(), rows=[])
    if args.mode != "cost":
        report["binary"] = hashlib.sha256(args.binary.read_bytes()).hexdigest()
    extra = args.mode == "extra"
    for case in controls() if extra else cases(seed is not None, seed or SEED):
        if args.mode == "cost" and case["id"] not in (14, 18, 20):
            continue
        try:
            if args.mode == "cost":
                case.update(profile(case["x"], 32, lambda _: model(case)), ok=True)
            else:
                case["ok"] = inspect(case, args.binary, extra)
        except Exception as exc:
            case.update(ok=False, error=repr(exc)[:400])
        report["rows"].append(case)
        report["peak_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
        print(case["id"], case["ok"], case.get("error", ""), flush=True)
    raise SystemExit(int(not all(r["ok"] for r in report["rows"])))
