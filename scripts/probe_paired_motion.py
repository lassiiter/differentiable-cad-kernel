"""Independent directional derivatives of the mesh and integrated solid."""
import argparse
import json
import math
from pathlib import Path

import torch

from probe_bore_finish import probe
from probe_paired_finishes import NAMES, cases, cq, describe, header, model, reference
from probe_plate_moments import errors, raw

MIXED = (.3, -.4, -.6, .5, .7, -.8)


def run(row):
    s = row["spec"]
    p = model(s, moving=row.get('moving', False))
    t = p.initial_theta(dtype=torch.float64)
    base = describe(reference(s, t.tolist()), 1.)
    row["reference"] = base
    m = p.plate_moments(t, circle_segments=48)
    w = t.new_tensor([1., .04, -.03, .05])
    grad, = torch.autograd.grad(m@w, t)
    row.update(native=m.tolist(), contraction=grad.tolist())
    # Separate closed form for the four volume rates in the mesh test.
    q = t.tolist()
    rates = [0.]*len(q)
    for i, kind in enumerate(s["kinds"]):
        a, b = (.5, 1./3.) if kind == "chamfer" else (1.-math.pi/4, 5./3.-math.pi/2)
        r, c = q[i], q[i+2]
        rates[i] = -math.pi*(20*r+2*a*c*c)
        rates[i+2] = -math.pi*(4*r*c*a+3*c*c*b)

    def endpoint(e, x, handle):
        e["native"] = handle.plate_moments()
        e["reference"] = describe(reference(s, x.tolist()), 1.)

    probe(row, p, t, base["volume"], rates, NAMES, MIXED, endpoint=endpoint)
    for test in row["probes"]:
        d = t.new_tensor(MIXED) if test["name"] == "mixed" else torch.eye(
            len(t), dtype=t.dtype)[NAMES.index(test["name"])]
        test["slope"] = float(grad@d)/1000.
        if all("reference" in e for e in test["ends"]):
            test["mass_errors"] = list(mass_errors(test))
    row["ok"] = row["ok"] and all(
        "mass_errors" in x and max(x["mass_errors"]) < 1e-6 for x in row["probes"])


def mass_errors(test):
    # Check the same weights without the unit scaling from round 84.
    yield from errors(test)
    w = torch.tensor([1., .04, -.03, .05], dtype=torch.float64)
    for key in ("native", "reference"):
        a, b = [raw(e[key]) if key == "reference" else w.new_tensor(e[key]) for e in test["ends"]]
        slope = float((a-b)@w)/(2.*test["step"])
        rate = test["slope"]*1000.
        yield abs(slope-rate)/max(1., abs(slope), abs(rate))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--reserved", action="store_true")
    parser.add_argument("--moving", action="store_true")
    args = parser.parse_args()
    data = dict(**header(), cadquery=cq.__version__, rows=[])
    for i, s in enumerate(cases(args.reserved)):
        row = dict(spec=s, ok=False, moving=args.moving)
        data["rows"].append(row)
        try:
            run(row)
        except Exception as exc:
            row.update(ok=False, error=repr(exc)[:400])
        print(i, row["ok"], sum(q["ok"] for q in row.get("probes", [])), row.get("error", ""), flush=True)
        args.output.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")
