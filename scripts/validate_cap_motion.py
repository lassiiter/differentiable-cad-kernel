"""Audit sliding cap vertices, motion comparisons and the slot controls."""
import argparse
import math
from pathlib import Path

from probe_half_disk import cases
from validate_arc_seeding import geometry, pairs
from validate_half_disk import disks, measure_motion
from validate_slot_incidence import check_time, motion, read, require


def sliding(folder):
    rows = read(folder, "outer")["rows"]
    specs = list(cases())
    native, frozen = [], []
    for i, row in zip(range(9, 39), rows, strict=True):
        points = row["points"]
        require(row["index"] == i and len(points) == (4 if specs[i]["reverse"] else 0), i)
        require(len(set(p["index"] for p in points)) == len(points), i)
        cx, cy = specs[i]["center"]
        a = math.radians(specs[i]["angle"])
        for p in points:
            x, y, z = p["point"]
            require(min(abs(z), abs(z-10.)) < 1e-8 and abs(y-cy-(x-cx)*math.tan(a)) < 1e-8, p)
            if min(abs(x), abs(x-12.)) < 1e-8:
                rate = [0., math.radians(x-cx)/math.cos(a)**2, 0.]
            else:
                require(min(abs(y), abs(y-10.)) < 1e-8, p)
                rate = [math.radians(cy-y)/math.sin(a)**2, 0., 0.]
            require(math.dist(rate, p["exact"]) < 1e-10, p)
            native.append(math.dist(p["native"], rate))
            frozen.append(math.dist(p["fd"], rate))
    print(folder.name, "perimeter rates", len(native), "native", max(native), "frozen", max(frozen))
    require(len(native) == 60 and max(frozen) < 1e-6, folder)
    require(min(native) > 1e-6 if folder.name == "before" else max(native) < 1e-9, folder)


def check(root, timing):
    before, after = root/"before", root/"after"
    disks(after)
    old, passes, refusals, errors, changes = measure_motion(before)
    new, ok, rejected, failures, switches = measure_motion(after)
    require((len(passes), len(errors), len(changes)) == (128, 48, 10), root)
    require(ok == passes | {(i, key) for i, key, _ in errors} and len(ok) == 176, root)
    require(not failures and rejected == refusals and changes == switches, root)
    for rows, count in ((old, 16), (new, 25)):
        require(sum(len(r.get("probes", [])) == 6 and all(p["ok"] for p in r["probes"])
                    for r in rows) == count, count)
        require(sum(r.get("ok", False) for r in rows) == 4, count)
        require(sum(abs(r["rates"][1]) >= 1e-7 for r in rows if "rates" in r) == 31, count)
        print(count, "all six pairs, peak measured error",
              max(max(p["errors"].values()) for r in rows for p in r.get("probes", []) if "errors" in p))
    for key in ("dshape", "disk", "motion", "clearance", "threshold", "tilt", "slot", "edited", "smotion",
                "pose", "local", "near", "sweep", "micro", "edits"):
        old, new = [read(path, key)["rows"] for path in (before, after)]
        for i, (a, b) in enumerate(zip(old, new, strict=True)):
            for row in (a, b):
                if key == "edits":
                    row.pop("reference")
                if key == "motion":
                    for p in row.get("probes", []):
                        p.pop("errors", None)
                        p.pop("ok")
            if key in ("motion", "disk", "clearance"):
                require(math.dist(a.pop("rates", []), b.pop("rates", [])) < 1e-12, (key, i))
            require(a == b, (key, i))
    for folder in (before, after):
        sliding(folder)
        geometry(folder)
        for key in ("pose", "smotion"):
            pairs(folder, key)
        for key in ("local", "sweep", "near", "micro"):
            require(motion(folder, key) == (0, 4 if key == "micro" else 0), key)
        if timing:
            check_time(folder)
            check_time(root/"repeat"/folder.name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    parser.add_argument("--skip-time", action="store_true")
    args = parser.parse_args()
    check(args.root, not args.skip_time)
