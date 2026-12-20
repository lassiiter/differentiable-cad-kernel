"""Verify the complete half-disk experiment, including near-contact refusals."""
import argparse
from collections import Counter
from itertools import product
import math
from pathlib import Path

from probe_half_disk import cases
from validate_arc_seeding import geometry, pairs
from validate_slot_incidence import check_time, motion, read, require, slots


def reference(s):
    r = s["radius"]
    a = math.radians(s["angle"])
    x, y = s["center"]
    depth = s["depth"]
    area = math.pi*r*r/2.
    offset = 4.*r/(3.*math.pi)
    u, v = x-offset*math.sin(a), y+offset*math.cos(a)
    if depth == 12.:
        left = 120.-area
        return 10.*left, [(720.-area*u)/left, (600.-area*v)/left, 5.], (0., 10.)
    return abs(depth)*area, [u, v, -1.+depth/2.], tuple(sorted((-1., depth-1.)))


def trim(s, walls, ends):
    theta = math.radians(s["split"])
    radius = s["radius"]
    if len(walls) != 2 or abs(sum(w["sweep"] for w in walls)-math.pi) >= 1e-8:
        return False
    for wall, angle in zip(sorted(walls, key=lambda w: w["sweep"]), sorted([theta, math.pi-theta]), strict=True):
        if (abs(wall["sweep"]-angle) >= 1e-8 or abs(wall["radius"]-radius) >= 1e-8
                or math.dist(wall["center"][:2], s["center"]) >= 1e-8
                or abs(abs(wall["axis"][2])-1.) >= 1e-9
                or abs(wall["area"]-radius*angle*(ends[1]-ends[0])) >= 1e-7
                or len(wall["circles"]) != 2):
            return False
        for (z, r, length), height in zip(sorted(wall["circles"]), ends, strict=True):
            if max(abs(z-height), abs(r-radius), abs(length-radius*angle)) >= 1e-8:
                return False
    return True


def disks(folder, *, expected_refusals=(39, 40)):
    data = read(folder, "disk")
    accepted = Counter()
    volumes, centers, radius, pose, positions, speeds = [], [], [], [], [], []
    refused = []
    for i, (s, q) in enumerate(zip(cases(), data["rows"], strict=True)):
        require(q["spec"] == s, i)
        target, expected, ends = reference(s)
        ref = q["reference"]
        require(ref["valid"] and ref["solids"] == 1 and abs(ref["volume"]/target-1.) < 1e-9
                and math.dist(expected, ref["centroid"]) < 1e-7, i)
        for key in ("direct", "retained"):
            part = q[key]
            require(part["valid"] and part["solids"] == 1, (i, key))
            volume = max(abs(part["volume"]/v-1.) for v in (target, ref["volume"]))
            center = max(math.dist(part["centroid"], c) for c in (expected, ref["centroid"]))
            volumes.append(volume)
            centers.append(center)
            if volume < 1e-6 and center < 1e-5 and trim(s, part["walls"], ends):
                accepted[s["group"]] += 1
        require(slots.valid(q["mesh"]) and abs(q["mesh"]["signed_mm3"]/target-1.) < .01, i)
        require(not q["seeds"]["local_probe_steps"] and not q["seeds"]["full_fallback_params"], i)
        require(len(q["endpoints"]) == 4, i)
        positions.append(max(q["endpoints"]))
        if "error" in q:
            require(s.get("gap") == .00005 and "implicit vertex system inconsistent" in q["error"], i)
            refused.append(i)
            continue
        rate = (-10. if s["depth"] == 12. else abs(s["depth"]))*math.pi*s["radius"]
        radius.append(abs(q["rates"][0]/rate-1.))
        pose.append(abs(q["rates"][1]))
        speeds.append(q["endpoint_speed_error"])
    print(folder.name, "accepted STEP", dict(accepted), "worst relative volume", max(volumes),
          "centroid", max(centers), "endpoint position", max(positions), "speed", max(speeds),
          "radius slope", max(radius), "pose failures", sum(e >= 1e-7 for e in pose), "of", len(pose),
          "max", max(pose), "refused", refused)
    require(tuple(refused) == expected_refusals and max(radius) < .01, folder)
    if folder.name == "before":
        require(accepted == dict(original=12, expanded=24, clearance=8), accepted)
    else:
        require(accepted == dict(original=18, expanded=48, clearance=16), accepted)
        require(max(positions) < 1e-8 and max(speeds) < 1e-6, folder)


def measure_motion(folder, *, expected_refusals=(39, 40)):
    rows = read(folder, "motion")["rows"]
    passes, refusals, errors, switches = set(), [], [], []
    refused = []
    for i, (s, r) in enumerate(zip(cases(), rows, strict=True)):
        require(r["spec"] == s and slots.valid(r["mesh"]), i)
        if "error" in r:
            require(s.get("gap") == .00005 and "implicit vertex system inconsistent" in r["error"], i)
            refused.append(i)
            continue
        require(not r["seeding"]["local_probe_steps"] and not r["seeding"]["full_fallback_params"], i)
        probes = product(("radius", "angle", "mixed"), (1e-5, 5e-6))
        for key, q in zip(probes, r["probes"], strict=True):
            require((q["name"], q["step"]) == key and [e["sign"] for e in q["ends"]] == [1, -1], i)
            if any("error" in e for e in q["ends"]):
                require(not q["ok"] and all("topology changed" in e["error"] for e in q["ends"] if "error" in e), i)
                refusals.append((i, key))
                continue
            stable = all(e["layout"] for e in q["ends"])
            require(all(e["fresh"] and e["signature"] and e["replay"] and max(e["position"], e["normal"]) < 1e-7
                        for e in q["ends"]), (i, key))
            require(len(q["errors"]) == (7 if stable else 4), i)
            err = max(q["errors"].values())
            require(q["ok"] == (stable and err < 1e-6), i)
            if q["ok"]:
                passes.add((i, key))
            if not stable:
                switches.append((i, key))
            if err >= 1e-6:
                errors.append((i, key, err))
    print(folder.name, "pairs", len(passes), "of", len(rows)*6, "skipped programs", refused,
          "topology refusals", len(refusals), "index changes", len(switches), "high errors", len(errors),
          "peak failure", max((e for _, _, e in errors), default=None), "programs", sum(row.get("ok", False) for row in rows))
    require(tuple(refused) == expected_refusals and len(refusals) == 48, folder)
    return rows, passes, set(refusals), errors, set(switches)


def disk_motion(folder):
    rows, passes, refusals, errors, switches = measure_motion(folder)
    if folder.name == "after":
        require((len(passes), len(errors), len(switches)) == (128, 48, 10), folder)
        require(all(rows[i]["spec"]["reverse"] and key[0] != "radius" for i, key, _ in errors), folder)
    else:
        require(len(passes) == 44, folder)
    return passes, refusals


def check(root, timing):
    old_pairs, old_refused = disk_motion(root/"before")
    new_pairs, new_refused = disk_motion(root/"after")
    require(old_pairs <= new_pairs and old_refused == new_refused, root)
    for name in ("before", "trial", "after"):
        folder = root/name
        disks(folder)
        for key in ("slot", "edited", "smotion", "pose", "local", "near", "sweep", "micro", "edits"):
            old, new = [read(path, key)["rows"] for path in (root/"before", folder)]
            for i, (a, b) in enumerate(zip(old, new, strict=True)):
                if key == "edits":
                    a.pop("reference")
                    b.pop("reference")
                require(a == b, (name, key, i))
        geometry(folder)
        for key in ("pose", "smotion"):
            pairs(folder, key)
        for key in ("local", "sweep", "near", "micro"):
            require(motion(folder, key) == (0, 4 if key == "micro" else 0), key)
        if timing and name != "trial":
            check_time(folder)
            check_time(root/"repeat"/name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    parser.add_argument("--skip-time", action="store_true")
    args = parser.parse_args()
    check(args.root, not args.skip_time)
