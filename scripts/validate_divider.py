"""Signed edits, moving wall checks and timing for narrow three-bore webs."""

import argparse
import hashlib
import itertools
import json
import math
from pathlib import Path
import random
import resource
import subprocess

import torch

import solidgrad._solidgrad
from probe_three_bore_replay import edits
from profile_bicubic_block import profile
from validate_loft_motion import vectors
from validate_opening_replay import measure, valid
from validate_three_bores import model, stocks

SEED = 418753
CONFIRMATION = 760231


def pair(axis, gap, shift):
    x = list(stocks(False))[1]
    x[8:11] = [9., 7., 1.5]
    x[11:13] = [3., 3.]
    x[5+axis] += shift
    x[11+axis] += 3. + shift + gap
    return x


def cases(reserved, seed=SEED):
    rng = random.Random(seed)
    for i in range(16 if reserved else 4):
        axis = i % 2
        if reserved:
            gap = math.exp(rng.uniform(math.log(1.8e-5), math.log(.01)))
            shift = rng.uniform(-.1, .1)
        else:
            gap, shift = (2e-5, 0.) if i < 2 else (.0001, -.035)
        x = pair(axis, gap, shift)
        if not reserved and i >= 2:
            x[-2:] = [32., -47.]
        yield dict(id=i, axis=axis, x=x, gap=gap, shift=shift, order=[0, 1, 2])


def motion(case, n):
    p = model(case["x"], case["order"])
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)

    def sample(u):
        return p.forward_with_normals(u, circle_segments=n, mesh_dtype=u.dtype, retain_handle=True)

    v, f, m, a, _, meta = sample(t)
    handle = meta.handle
    stats = handle.analytical_seeding_stats()
    rng = torch.Generator().manual_seed(365)
    w, z = [torch.randn(y.shape, dtype=t.dtype, generator=rng)/len(y) for y in (v, m)]
    gv, = torch.autograd.grad((v*w).sum(), t, retain_graph=True)
    gn, = torch.autograd.grad((m*z).sum(), t)
    directions = torch.eye(len(t), dtype=t.dtype)[[5, 6, 7, 11, 12, 13]]
    rates = [vectors(handle.forward_velocities_bytes(int(d.argmax()))) for d in directions]
    mixed = t.new_tensor([.4, -.3, .2, .25, .5, -.3])
    probes = [*zip(directions, rates), (mixed @ directions, sum(q*u for q, u in zip(mixed, rates)))]
    errors = []
    for h, (i, (d, velocity)) in itertools.product((5e-6, 1e-6), enumerate(probes)):
        row = dict(h=h, direction=i, ok=False)
        try:
            ends = []
            for sign in (1, -1):
                u = t.detach()+sign*h*d
                b = sample(u)
                if not handle.same_mesh_layout(b[-1].handle) or not valid(measure(*b[:4])):
                    raise ValueError("invalid or changed fresh layout")
                q = vectors(handle.evaluate_frozen_f64_bytes(u.tolist()))
                r = vectors(handle.evaluate_frozen_normals_f64_bytes(u.tolist()))
                if not valid(measure(q, f, r, a)):
                    raise ValueError("invalid replay")
                ends.append((b[0], b[2], q, r))
            dv, dn, fv, fn = [(plus-minus)/(2*h) for plus, minus in zip(*ends)]
            e = dict(adjoint=float(abs(gv@d-(w*velocity).sum())))
            for label, u, normal in (("fresh", dv, dn), ("frozen", fv, fn)):
                e[label+"_velocity"] = float((velocity-u).abs().max())
                e[label+"_position"] = float(abs(gv@d-(w*u).sum()))
                e[label+"_normal"] = float(abs(gn@d-(z*normal).sum()))
            row.update(errors=e, ok=max(e.values()) < 1e-6)
        except Exception as exc:
            row.update(error=repr(exc)[:400])
        errors.append(row)
    return dict(seeding=stats, probes=errors, ok=all(e["ok"] for e in errors)
                and stats["local_probe_steps"] == stats["full_fallback_params"] == 0)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--mode", choices=("motion", "reserved", "confirmation", "cost"), default="motion")
    args = parser.parse_args()
    reserved = args.mode in ("reserved", "confirmation")
    seed = CONFIRMATION if args.mode == "confirmation" else SEED
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  mode=args.mode, seed=seed if reserved else None, rows=[])
    for case in cases(reserved, seed):
        if args.mode == "cost" and case["id"] != 0:
            continue
        for n in (24, 48):
            row = dict(**case, segments=n, ok=False)
            try:
                if reserved:
                    row["edits"] = list(edits(case, n))
                    row["ok"] = len(row["edits"]) == 12 and all(e["ok"] for e in row["edits"])
                elif args.mode == "cost":
                    row.update(profile(case["x"], n, lambda x: model(x, case["order"])), ok=True)
                else:
                    row.update(motion(case, n))
            except Exception as exc:
                row.update(error=repr(exc)[:400])
            report["rows"].append(row)
            report["peak_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
            args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
            print(row["id"], n, row["ok"], row.get("error", ""), flush=True)
    raise SystemExit(int(not all(r["ok"] for r in report["rows"])))
