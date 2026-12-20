"""Audit near-wall half disks on both sides of tangency."""
import argparse
from itertools import product
import math
from pathlib import Path

from validate_arc_seeding import geometry, pairs
from validate_cap_motion import sliding
from validate_half_disk import disks, measure_motion, reference, trim
from validate_slot_incidence import check_time, motion, read, require, slots


def clearance(folder, expected):
    rows = read(folder, "clearance")["rows"]
    gradients, errors = [], []
    for i, row in enumerate(rows):
        spec = row["spec"]
        gap = [.0005, .00015, .0001, .00008, .00005, .00002, .00001][i % 7]
        require(spec["reverse"] == (i >= 7) and spec["gap"] == gap, i)
        target, center, ends = reference(spec)
        require(row["oriented"] and slots.valid(row["mesh"]) and max(row["endpoints"]) < 1e-8, i)
        for obj in [row["reference"], row["direct"], row["retained"]]:
            require(obj["valid"] and obj["solids"] == 1 and abs(obj["volume"]/target-1.) < 1e-6
                    and math.dist(obj["centroid"], center) < 1e-5, i)
        for k in ("direct", "retained"):
            require(trim(spec, row[k]["walls"], ends), i)
        if "error" in row:
            require(gap <= .0001 and "implicit vertex system inconsistent" in row["error"], i)
        else:
            gradients.append(i)
            require(abs(row["rates"][0]/(-10.*math.pi*spec["radius"])-1.) < .01, i)
            errors.append(row["endpoint_speed_error"])
    print(folder.name, "gradients", len(gradients), "of", len(rows), "peak endpoint error", max(errors))
    require(len(rows) == 14 and len(gradients) == expected and max(errors) < 1e-6, folder)


def contact(folder):
    # For negative gap, subtract the circular segment beyond the stock
    # from the opening. The full half-disk target in the raw probe no
    # longer applies. The wall stays inside the curved portion here.
    rows = read(folder, "contact")["rows"]
    valid, imports, slopes = [], [], []
    for i, row in enumerate(rows):
        spec = row["spec"]
        gap = [0., -1e-5, -5e-5, -.0001, -.001, -.01, -.1][i % 7]
        require(spec["gap"] == gap and spec["reverse"] == (i >= 7), i)
        r = spec["radius"]
        d = r + gap
        segment = r*r*math.acos(d/r) - d*math.sqrt(r*r-d*d)
        target = 1200. - 10.*(math.pi*r*r/2. - segment)
        ref = row["reference"]
        require(ref["valid"] and abs(ref["volume"]/target-1.) < 1e-9, i)
        if not gap:
            require("error" in row and "rates" not in row, i)
        else:
            # The center stays fixed in the radius direction. Only the
            # portion of the circular arc inside the block removes material.
            slope = -10.*r*(math.pi-2.*math.acos(d/r))
            if abs(row["rates"][0]/slope-1.) < .01:
                slopes.append(i)
            else:
                require(not row["mesh"]["closed"], i)
        if row.get("oriented"):
            require(slots.valid(row["mesh"]), i)
            valid.append(i)
        for key in ("direct", "retained"):
            if key not in row:
                require(key+"_error" in row or "error" in row, i)
                continue
            part = row[key]
            require(part["valid"] and part["solids"] == 1 and abs(part["volume"]/target-1.) < 1e-6
                    and math.dist(part["centroid"], ref["centroid"]) < 1e-5, i)
            imports.append(i)
    print(folder.name, "contact and crossing valid meshes", valid, "imports", len(imports))
    require(len(rows) == 14 and slopes == valid == [4, 5, 6, 11, 12] and imports == sorted(valid * 2), folder)


def scales(folder, expected):
    rows = read(folder, "scale")["rows"]
    errors, rates = [], []
    for i, row in enumerate(rows):
        spec = row["spec"]
        require(spec["scale"] == (.5, 1., 3.)[i//16] and spec["reverse"] == bool(i % 2), i)
        require(slots.valid(row["mesh"]) and row["distance"] < 1e-8, i)
        require(not row["seeds"]["local_probe_steps"] and not row["seeds"]["full_fallback_params"], i)
        if "error" in row:
            require("implicit vertex system inconsistent" in row["error"], i)
            continue
        rates.extend(abs(x-1.) for x in row["direct"] + row["grad"])
        for (k, step), q in zip(product((0, 1), (1e-6, 5e-7)), row["pairs"], strict=True):
            require((q["k"], q["step"]) == (k, step) and len(q["ends"]) == 2, i)
            require(all(e["valid"] and e["distance"] < 1e-8 and e["signature"] and e["layout"]
                        for e in q["ends"]), i)
            for key in ("fresh", "frozen"):
                a, b = q["ends"]
                require(q[key] == (a[key]-b[key])/(2.*step), i)
                errors.append(abs(q[key]-1.))
    print(folder.name, "scale pairs", len(errors)//2, "peak FD", max(errors), "native", max(rates))
    require(len(rows) == 48 and len(rates) == expected*4 and len(errors) == expected*8
            and max(errors) < 1e-6 and max(rates) < 1e-8, folder)


def check(root, timing):
    before, after = root/"before", root/"after"
    disks(after, expected_refusals=())
    old, passes, refusals, errors, changes = measure_motion(before)
    new, ok, rejected, failures, switches = measure_motion(after, expected_refusals=())
    require(len(passes) == 176 and passes <= ok and len(ok) == 188, root)
    require(not errors and not failures and rejected == refusals and changes == switches, root)
    for rows, count, misses in ((old, 25, 31), (new, 27, 33)):
        require(sum(len(r.get("probes", [])) == 6 and all(p["ok"] for p in r["probes"])
                    for r in rows) == count, count)
        require(sum(r.get("ok", False) for r in rows) == 4, count)
        require(sum(abs(r["rates"][1]) >= 1e-7 for r in rows if "rates" in r) == misses, count)
    print("peak error on restored pairs", max(max(p["errors"].values()) for r in new[39:] for p in r["probes"]))
    for key in ("dshape", "disk", "clearance", "motion", "contact", "scale", "threshold", "tilt",
                "slot", "edited", "smotion", "pose", "local", "near", "sweep", "micro", "edits", "outer"):
        old, new = [read(path, key)["rows"] for path in (before, after)]
        for i, (a, b) in enumerate(zip(old, new, strict=True)):
            if key == "edits":
                a.pop("reference")
                b.pop("reference")
            if key in ("disk", "clearance", "motion", "scale") and "error" in a:
                a.pop("error")
                for field in ("ok", "probes", "volume", "rates", "endpoint_speed_error", "direct", "grad", "pairs"):
                    if field not in a:
                        b.pop(field, None)
            require(a == b, (key, i))
    for folder in (before, after):
        contact(folder)
        clearance(folder, 4 if folder == before else 14)
        scales(folder, 4 if folder == before else 48)
    sliding(after)
    geometry(after)
    for key in ("pose", "smotion"):
        pairs(after, key)
    for key in ("local", "sweep", "near", "micro"):
        require(motion(after, key) == (0, 4 if key == "micro" else 0), key)
    if timing:
        for folder in (before, after):
            check_time(folder)
            check_time(root/"repeat"/folder.name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    parser.add_argument("--skip-time", action="store_true")
    args = parser.parse_args()
    check(args.root, not args.skip_time)
