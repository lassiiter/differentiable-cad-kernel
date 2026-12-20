"""Recompute geometry, replay and derivative gates for a spinning circular blank."""
import argparse
from collections import Counter, defaultdict
from hashlib import sha256
import json
import math
from pathlib import Path
from statistics import median

from check_blind_motion import export
from check_blind_sampling import pairs, retained
from check_bore_study import require
from check_inclined_tips import motions
from check_separated_motion import read
from probe_blind_sampling import analytical, target, valid
from probe_stock_rotation import samples
from probe_plate_finishes import cases as plates, target as plate_target
from probe_tip_limits import safe
from validate_inclined_tips import angular_rate, passed, selected


def geometry(row, q, key, wrong):
    x = row["spec"]["x"]
    tilt = math.radians(x[7])
    # Bound all rim heights by projecting the entire diameter onto
    # the drill meridian. The floor disk lies between the same bounds.
    reach = (x[1]+x[0]*abs(math.sin(tilt)))/math.cos(tilt)
    require(reach < min(x[3], 16.-x[3]), key)
    lo, hi = q["extent"]
    require(max(abs(lo), abs(hi-16.)) < 1e-6, key)
    mesh = q["mesh"]
    require(mesh["closed"] and mesh["min_area_mm2"] > 0., key)
    err = abs(mesh["signed_mm3"]/row["reference"]["volume"]-1.)
    require(valid(mesh) == (mesh["disagree"] == 0) == (err < .01) == (not wrong), key)
    rim, disk, strip = (q["rings"][k] for k in ("rim", "disk", "strip"))
    require(rim["entrance"] and rim["shared"] and disk["shared"], key)
    require(min(rim["min_step"], disk["min_step"]) > 0., key)
    residual = max(rim["stock"], rim["drill"], disk["drill"], disk["plane"], strip["stock"])
    require(residual < 1e-6 and analytical(q["seeds"]), key)
    return err, residual


def rotation(data, mode, stage):
    reserved = stage == "reserved"
    require(data["grid"] == (mode == "grid") and data["reserved"] == reserved, (mode, stage))
    source = list(samples(reserved))
    if stage == "early":
        source = source[:3]
    failures, timings = Counter(), defaultdict(list)
    errors, steps, rates, probes = [], [], [], []
    for (i, s, angles), row in zip(source, data["rows"], strict=True):
        key = stage, mode, i
        require((i, s, data["grid"]) == (row["i"], row["spec"], row["grid"]), key)
        require(target(s["x"]) == row["reference"], key)
        for angle, q in zip(angles, row["states"], strict=True):
            label = key, angle
            require((q["angle"], q["sign"]) == (angle, s["sign"]) and q["ms"] > 0., label)
            timings[abs(angle)].append(q)
            refused = q.get("error", "").startswith("CadBuildError(")
            wrong = q.get("error", "").startswith("DiffError(")
            require(("mesh" in q) == (not refused), label)
            require(("error" in q) == (wrong or refused), label)
            if not refused:
                errors.append(geometry(row, q, label, wrong))
            if refused or wrong:
                failures["refused" if refused else "wrong"] += 1
            else:
                rates.append(abs(q["rate"]))
                require(q["layout"] == q["signature"], label)
                if not q["layout"]:
                    failures["remeshed"] += 1
            if (reserved and angle) or abs(angle) in (1e-6, 19.):
                for route in ("direct", "captured"):
                    if refused:
                        require((route == "captured" and route not in q) or
                                (route == "direct" and "CadBuildError" in q[route]["error"]), label)
                    else:
                        e = q[route]
                        export(e, s["x"], s["sign"], label)
                        steps.append(e)
            if stage not in ("old", "early"):
                require("error" not in q and q["layout"] and q["signature"], label)
                require(max(q["position_change"], q["normal_change"]) < 1e-7, label)
                require(abs(q["rate"]) < 1e-8, label)
                if not angle:
                    require(max(abs(q[k]) for k in ("speed", "adjoint", "position", "normal")) < 1e-9, label)
                elif not reserved and abs(angle) <= 1e-4:
                    require(len(q["replay"]) == 2 and max(q["replay"]) < 1e-7, label)
        if stage == "current":
            require([(p["h"], p["route"]) for p in row["probes"]] ==
                    [(h, route) for h in (1e-6, 1e-4) for route in ("fresh", "frozen")], key)
            for p in row["probes"]:
                require(max(p[k] for k in ("velocity", "position", "normal")) < 1e-6, (key, p))
        probes.extend(row["probes"])
    expected = {
        ("old", "seam"): dict(refused=193, wrong=26, remeshed=261),
        ("old", "grid"): dict(remeshed=420),
        ("early", "grid"): dict(refused=3, remeshed=21),
    }
    require(failures == expected.get((stage, mode), {}), (stage, mode, failures))
    print(stage, mode, len(errors), "meshes", dict(failures), "peak volume, support",
          max(a for a, _ in errors), max(b for _, b in errors), "abs rate", max(rates))
    print("STEP", len(steps), "max volume, residual", max(e["volume_rel"] for e in steps),
          max(max(e["max_mm"], e["opening"]["max_mm"]) for e in steps))
    for route in ("fresh", "frozen"):
        group = [p for p in probes if p["route"] == route]
        if group:
            print(route, len(group), {k: max(p[k] for p in group) for k in ("velocity", "position", "normal")})
    if reserved:
        timings = {"nonzero": [q for a, qs in timings.items() if a for q in qs], 0: timings[0]}
    for angle, group in timings.items():
        built = [q["mesh"]["vertices"] for q in group if "mesh" in q]
        print("degrees", angle, "returned", len(built), "median vertices", median(built) if built else None,
              "median ms (all attempts)", round(median(q["ms"] for q in group), 2))


def plate_screen(data):
    for s, row in zip(plates(), data["rows"], strict=True):
        ref = row["occt"]
        require(s == row["spec"] and row["target"] == plate_target(s), s)
        require(ref["valid"] and ref["solids"] == 1 and ref["error"] < 1e-8, s)
        if s["rounded"] or s["rim_first"]:
            require("cannot certify the distance" in row["error"] == row["direct"]["error"], s)
            require("mesh" not in row, s)
            continue
        for result in (row["direct"], row["captured"]):
            require(result["valid"] and result["solids"] == 1 and result["error"] < 1e-8, s)
            require(result["kinds"] == ref["kinds"] and
                    math.dist(result["centroid"], ref["centroid"]) < 1e-6, s)
        require("plate_moments requires" in row["error"] and "mass" not in row, s)
        require(analytical(row["seeds"]) and valid(row["mesh"]), s)
        require(abs(row["mesh"]["signed_mm3"]/row["target"]-1.) < .01, s)
        a, b = (.5, 1./3.) if s["rim"] == "chamfer" else (1.-math.pi/4., 5./3.-math.pi/2.)
        c = .375
        rates = (-math.pi*(40.+2.*a*c*c), -20.*(.5 if s["outer"] == "chamfer" else 1.-math.pi/4.),
                 -math.pi*(8.*a*c+3.*b*c*c))
        require(all(abs(r/e-1.) < .01 for r, e in zip(row["rates"], rates, strict=True)), s)
    print("plate pilot 12 refused, 4 missing continuous mass")


def costs(data, seam, grid):
    for source in (seam, grid):
        first = source["rows"][0]
        measured = [r for r in data["rows"] if r["grid"] == source["grid"]]
        times = defaultdict(list)
        require(len(measured) == 4*len(first["states"]), "timings")
        for i, r in enumerate(measured):
            repeat, j = divmod(i, len(first["states"]))
            ref = first["states"][j]
            require(r["run"] == repeat and r["angle"] == ref["angle"] and r["i"] == first["i"], r)
            require(r["ms"] > 0. and ("error" in r) == ("mesh" not in ref), r)
            if "mesh" in ref:
                require(r["vertices"] == ref["mesh"]["vertices"], r)
            if repeat:
                times[abs(r["angle"])].append(r["ms"])
        print("grid" if source["grid"] else "seam", "isolated ms",
              {k: round(median(v), 2) for k, v in times.items()}, "RSS KiB", data["peak_rss_kib"])


def check(folder, development):
    current = read(folder, "grid")["extension"]
    earlier = read(folder, "earlygrid")["extension"]
    old = read(folder, "oldgrid")["extension"]
    require(len({old, earlier, current}) == 3, "builds")
    if (folder/"manifest.json").exists():
        info = json.loads((folder/"manifest.json").read_text())
        require((old, earlier, current) ==
                (info["baseline_extension"], info["candidate_extension"], info["extension"]), "builds")
        for k, digest in info["files"].items():
            require(sha256((folder/k).read_bytes()).hexdigest() == digest, k)

    def load(name, binary=current):
        data = read(folder, name)
        require(data["extension"] == binary, name)
        return data

    for mode in ("seam", "grid"):
        rotation(load("old"+mode, old), mode, "old")
        rotation(load("early"+mode, earlier), mode, "early")
        rotation(load(mode), mode, "current")
        data = load("combined-"+mode)
        require(data["moving"] and data["grid"] == (mode == "grid"), mode)
        for (i, s), row in zip(selected(), data["rows"], strict=True):
            require((i, s, angular_rate(i, s)) == (row["i"], row["spec"], row["stock_rate"]), i)
            require(row["ok"] and passed(row) and row["cap_speed"] < 1e-9 and row["cap_vertices"] > 0, i)
            require([e["side"] for e in row["ends"]] == [-1, 1], i)
        print("combined", mode, len(data["rows"]))
    motions(load("anchor"), "anchor")
    for (i, s), row in zip(selected(), load("limits")["rows"], strict=True):
        require((row["i"], row["spec"]) == (i, s) and "error" not in row, i)
        for factor, end in zip((-1.05, -.95, .95, 1.05), row["ends"], strict=True):
            require(end["factor"] == factor and safe(end), (i, factor))
    retained(load("sizes"), load("aligned"), True)
    for group in ("original", "steps", "neighbors", "reserved", "smaller", "lateral", "tips", "confirmation"):
        pairs(load(group), group)
    plate_screen(load("plate"))
    if (folder/"manifest.json").exists() or (folder/"time.json").exists():
        for prefix, build in (("old", old), ("", current)):
            costs(*(load(prefix+k, build) for k in ("time", "seam", "grid")))
    if not development:
        for mode in ("seam", "grid"):
            rotation(load("reserved-"+mode), mode, "reserved")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--development", action="store_true")
    args = parser.parse_args()
    check(args.folder, args.development)
