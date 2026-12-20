"""Run with PYTHONPATH=tests:scripts. Compare native section integrals with solids."""
import argparse
import json
import math
from pathlib import Path
import random
import tempfile

import cadquery as cq
import torch

from probe_bore_rims import describe, header
from test_trimmed_moments import program, reference
from validate_slot_incidence import read, require


def cases():
    for rev in (False, True):
        for gap in (.0005, .00015, .0001, .00008, .00005, .00002, .00001,
                    -.00001, -.00005, -.0001, -.001, -.01, -.1):
            yield "wall", dict(gap=gap, reverse=rev)
        for gap, depth in [(0., 12.), (.2, 6.), (.2, 11.)]:
            yield "reject", dict(gap=gap, reverse=rev, depth=depth)
    rng = random.Random(103081)
    for angle in (-17., -39., -61.):
        for gap in (-.000006, -.000025, -.00009, -.000101, -.000125, -.00018, -.0003, -.0008):
            shift = rng.uniform(4., 6.)-5.
            for rev in (False, True):
                yield "nearby", dict(gap=gap, reverse=rev, shift=shift, angle=angle)
    rng = random.Random(104017)
    for scale in (.5, 1., 3.):
        for gap in (.3, .001, -.002, -.015):
            spec = dict(gap=gap*scale, scale=scale, angle=rng.uniform(-60., -30.),
                        shift=rng.uniform(-scale, scale), chord=rng.uniform(-.15, .15),
                        tilt=rng.uniform(-86., 86.))
            for rev in (False, True):
                yield "chord", dict(spec, reverse=rev)


def external(t, q, scale):
    r, x, y, angle, width, height, tilt, offset = t.tolist()
    dx = r*math.sqrt(1.-q*q)
    tool = (cq.Workplane("XY").moveTo(dx, q*r).threePointArc((0., r), (-dx, q*r))
            .close().extrude(12.*scale).val()
            .rotate((0, 0, 0), (0, 0, 1), angle).translate((x, y, -scale)))
    block = cq.Solid.makeBox(width, 10.*scale, height)
    return block.cut(tool).rotate((0, 0, 0), (1, 0, 0), tilt).translate((offset, 0., 0.))


def differences(p, t, handle, gap):
    # Include a small crossing and a well-separated cut. Retain signature failures.
    for j in range(len(t)):
        step = min(abs(gap)/20., 1e-4) if j in (0, 1, 4) else 1e-4
        for h in (step, step/2., step/4.):
            record = dict(index=j, h=h)
            d = torch.zeros_like(t)
            d[j] = h
            try:
                vals = [t.new_tensor(p.capture(t.detach()+sign*d, circle_segments=48,
                                               expected_signature=handle.signature,
                                               retain_for_grad=False).plate_moments())
                        for sign in (1., -1.)]
                record["rate"] = ((vals[0]-vals[1])/(2.*h)).tolist()
            except Exception as exc:
                record["error"] = repr(exc)[:400]
            yield record


def run(row, path, baseline):
    s = row["spec"]
    p = program(**s)
    t = p.initial_theta(dtype=torch.float64)
    if row["group"] != "reject":
        chord, scale = s.get("chord", 0.), s.get("scale", 1.)
        ref = lambda x: reference(x, chord, scale)
        row["target"] = ref(t).tolist()
        row["expected"] = torch.autograd.functional.jacobian(ref, t).tolist()
        if not baseline:
            row["occt"] = describe(external(t, chord, scale), row["target"][0])
    handle = p.capture(t, circle_segments=48)
    m = p.plate_moments(t, pre_captured=handle, circle_segments=48)
    row["moments"] = m.tolist()
    row["stats"] = handle.analytical_seeding_stats()
    row["jacobian"] = handle.plate_moments_jacobian()
    w = t.new_tensor([.2, -.5, .6, .1])
    row["reverse"] = torch.autograd.grad(m@w, t)[0].tolist()
    with torch.no_grad():
        row["fine"] = p.plate_moments(t, circle_segments=128).tolist()
    for key in ("direct", "retained"):
        try:
            if key == "direct":
                p.export_step(t, path)
            else:
                path.write_bytes(handle.export_step_bytes())
            row[key] = describe(cq.importers.importStep(str(path)).val(), row["target"][0])
        except Exception as exc:
            row[key] = dict(failure=repr(exc)[:400])
    if (row["group"] == "wall" and s["gap"] in (.0005, -.00001, -.01)
            or row["group"] == "chord" and s["scale"] == 1.):
        row["fresh"] = list(differences(p, t, handle, s["gap"]))


def collect(folder, baseline):
    data = dict(**header(), rows=[])
    with tempfile.TemporaryDirectory() as tmp:
        for group, spec in cases():
            row = dict(group=group, spec=spec)
            try:
                run(row, Path(tmp)/"solid.step", baseline)
            except Exception as exc:
                row["error"] = repr(exc)[:400]
            data["rows"].append(row)
            print(group, spec["gap"], spec["reverse"], row.get("error", "ok"), flush=True)
            (folder/"integrals.json").write_text(json.dumps(data, allow_nan=False)+"\n")


def normalized(value, expected):
    return ((value-expected).abs()/expected.abs().clamp_min(1.)).amax(dim=-1)


def check(folder):
    before, after = folder/"before", folder/"after"
    for key in ("disk", "motion", "pose", "scale", "contact", "nearby", "strips"):
        a, b = (read(d, key)["rows"] for d in (before, after))
        require(a == b and a, key)
        print(key, len(a), "unchanged")
    old, new = (read(d, "integrals") for d in (before, after))
    require(old["extension"] != new["extension"], "baseline")
    counts = {k: 0 for k in ("wall", "nearby", "chord")}
    jac, reverse, value, probes = [], [], [], []
    solids = {k: [] for k in ("occt", "direct", "retained")}
    tensor = lambda x: torch.tensor(x, dtype=torch.float64)
    for (group, s), a, b in zip(cases(), old["rows"], new["rows"], strict=True):
        require(a["spec"] == b["spec"] == s and a["group"] == b["group"] == group, s)
        require("error" in a and "moments" not in a, a)
        if group == "reject":
            require("error" in b and "moments" not in b, b)
            continue
        require(a["target"] == b["target"] and a["expected"] == b["expected"], s)
        target = tensor(b["target"])
        centroid = (target[1:]/target[0]).tolist()
        for key in solids:
            if key != "occt" and "moments" not in b:
                continue
            z = b[key]
            errors = abs(z["volume"]/b["target"][0]-1.), math.dist(z["centroid"], centroid)
            require(z["valid"] and z["solids"] == 1 and errors[0] < 1e-6 and errors[1] < 1e-5, (s, key, z))
            solids[key].append(errors)
        if s["gap"] == -.000006 or (s["gap"] == -.1 and s["reverse"]):
            require("open boundary" in b["error"] and "moments" not in b, s)
            continue
        require("error" not in b and b["moments"] == b["fine"], s)
        stats = b["stats"]
        require(stats["local_probe_steps"] == stats["full_fallback_params"] == 0, s)
        counts[group] += 1
        m, j, ref = tensor(b["moments"]), tensor(b["jacobian"]), tensor(b["expected"])
        require(j.shape == (8, 4) and ref.shape == (4, 8), s)
        require(math.dist((m[1:]/m[0]).tolist(), centroid) < 1e-5, s)
        value.append(float(normalized(m, target)))
        jac.append(float(normalized(j, ref.T).max()))
        reverse.append(float(normalized(tensor(b["reverse"]), tensor([.2, -.5, .6, .1])@ref)))
        if "fresh" in b:
            q = b["fresh"]
            require(len(q) == 24 and all(z["index"] == i//3 for i, z in enumerate(q)), s)
            fd = tensor([z["rate"] for z in q]).reshape(8, 3, 4)
            richardson = (4*fd[:, 1:]-fd[:, :-1])/3.
            probes.append(normalized(torch.cat((fd, richardson), dim=1), j[:, None]))
    print(counts, "max scaled error, value / Jacobian / transpose", max(value), max(jac), max(reverse))
    require(counts == dict(wall=25, nearby=42, chord=24), counts)
    require(max(value+jac+reverse) < 1e-6, "continuous properties")
    for key, rows in solids.items():
        print(key, len(rows), "max relative volume and centroid distance", *map(max, zip(*rows)))
    errors = torch.cat(probes)
    print("fresh h, h/2, h/4 and both extrapolations", (errors < 1e-6).sum(0).tolist(),
          "max", errors.amax(0).tolist())
    require(errors.shape == (112, 5) and torch.all(errors[:, 3] < 1e-6), "fresh extrapolation")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--collect", action="store_true")
    parser.add_argument("--baseline", action="store_true")
    args = parser.parse_args()
    if args.collect:
        collect(args.folder, args.baseline)
    else:
        check(args.folder)
