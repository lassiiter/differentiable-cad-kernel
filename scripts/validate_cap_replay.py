"""Replay the cap correspondence, endpoint and whole-mesh development checks."""
import argparse
from collections import Counter
import math
from pathlib import Path

import numpy as np

from validate_chord_endpoint import check_step, error, read, require, slots, smooth
from validate_corner_incidence import fresh
from validate_weld_corners import audit, controls, normals, solids


RECOVERED = {30, 31, 32, 33, 34, 35, 58, 59}
DISPLACED = {30, 32}


def self_check(folder, accepted):
    failures = set()
    seen = set()
    errors = []
    for key in ("self", "adjself"):
        for r in read(folder, key)["rows"]:
            k = r["group"], r["index"]
            require(k not in seen and r["spec"] == accepted[k]["spec"], k)
            seen.add(k)
            if "position_error" in r:
                require(all("correspondence" in r[m+"_error"] for m in ("position", "normal")), k)
                failures.add(k)
            else:
                errors.extend([r["normal"], r["position"]])
    expected = {("more", i) for i in RECOVERED} if folder.name == "before" else set()
    require(failures == expected and max(errors) < 1e-8 and seen == set(accepted), failures)
    print(folder.name, "unedited positions and normals", len(seen)-len(failures), "max error", max(errors))


def adjacent(folder, accepted, status):
    rows, probes = (read(folder, key)["rows"] for key in ("adjacent", "motion111"))
    require(len(rows) == len(probes) == 96, "adjacent count")
    errors = []
    for i, (r, motion) in enumerate(zip(rows, probes, strict=True)):
        k = "adjacent", i
        require(r["spec"] == motion["spec"] and motion["index"] == i and motion["group"] == k[0], k)
        require(r["offset"] == motion["offset"] > 0. and slots.valid(r["mesh"]), k)
        require(error(r["gradient"], np.array(r["expected"])) < 1e-6, k)
        require(abs(r["moments"][0]/r["volume"]-1.) < 1e-6, k)
        check_step(r, r["volume"])
        seeds = motion["seeds"]
        require(seeds["local_probe_steps"] == seeds["full_fallback_params"] == 0, k)
        require(len(motion["caps"]) == 2 and len(motion["edits"]) == 12, k)
        for cap in motion["caps"]:
            require(cap["loop"] and cap["oriented"] and abs(cap["area_error"]) < 1e-3, k)
            require(max(cap["distance"]) < 1e-8, k)
        for e in motion["edits"]:
            require(math.dist(e["frozen"], e["target"]) < 1e-8, k)
            require(abs(e["volume"]/e["volume_target"]-1.) < 1e-9, k)
        reason, rates = smooth(motion, r)
        require(reason in ("ok", "layout or geometry"), (k, reason))
        errors.extend([fresh(motion), *rates])
        status[k] = reason
        accepted[k] = r
    require(max(errors) < 1e-6, max(errors))
    print(folder.name, "nearby angles, max scaled", max(errors), "incomplete",
          [i for i in range(len(rows)) if status["adjacent", i] != "ok"])


def whole_mesh(folder, accepted):
    """Separate whole-mesh correspondence from agreement at a few endpoints."""
    previous = folder.name == "before"
    missed, stable, partial, hidden = set(), set(), set(), set()
    frozen, rebuilt, full = [], [], []
    for source, key in (("full", "more"), ("adjfull", "adjacent")):
        rows = read(folder, source)["rows"]
        require(len(rows) == 96, source)
        for i, r in enumerate(rows):
            k = key, i
            require(k == (r["group"], r["index"]) and r["spec"] == accepted[k]["spec"], k)
            require([e["j"] for e in r["edits"]] == [0, 1], k)
            displaced = previous and key == "more" and i in DISPLACED
            require((max(r["distance"]) >= 1e-8) == displaced, k)
            if displaced:
                missed.add(k)
            for e in r["edits"]:
                if not displaced:
                    require(max(e["end"], e["reverse"]) < 1e-7, k)
                if e["layout"]:
                    rebuilt.append(e["worst"])
                    if not displaced:
                        require(e["tip_fd"] < 1e-6, k)
                    if e["bad"]:
                        require(e["bad"] == 1 and e["worst"] > 1e-6, k)
                        require(abs(e["point"][2]-5.*r["spec"]["scale"]) < 1e-5, k)
                        hidden.add(k)
                    else:
                        require(e["worst"] <= 1e-6, k)
                else:
                    partial.add(k)
                if "frozen" in e:
                    require(max(e["frozen"], e["tip_replay"]) < 1e-6, k)
                    frozen.append(e["frozen"])
                else:
                    require("replay_error" in e, k)
            if k not in partial:
                stable.add(k)
                if k not in hidden and all("frozen" in e for e in r["edits"]):
                    full.append(k)
    print(folder.name, "whole mesh, two stable edits", len(stable), "both pass", len(full),
          "wall differences", len(hidden), "displaced", sorted(missed))
    print("frozen", len(frozen), "max", max(frozen), "fresh", len(rebuilt), "max", max(rebuilt))
    require((len(stable), len(hidden), len(full)) == (181, 114, 67), "mesh coverage")
    require(len(frozen) == (353 if previous else 369) and len(rebuilt) == 365, "edit coverage")
    return hidden


def centers(folder, hidden):
    rows = read(folder, "centers")["rows"]
    errors = {name: [] for name in ("mesh", "normal", "projected", "direction", "frozen", "frozen_normal")}
    require(len(rows) == 120, "center coverage")
    seen = set()
    probes = {(r["group"], r["index"]): r for source in ("full", "adjfull")
              for r in read(folder, source)["rows"]}
    for r in rows:
        k = r["group"], r["index"]
        require("error" not in r and probes[k]["spec"] == r["spec"], k)
        if not r["fans"]:
            require(k[0] == "more" and 78 <= k[1] <= 83, k)
            continue
        seen.add(k)
        require(all(e["point"] == r["point"] for e in probes[k]["edits"]), k)
        require(r["fans"] == [r["node"]] and r["corners"] == 1 and r["f32"] < 1e-8, k)
        require(r["degrees"][0] == r["degrees"][1], k)
        require([s["j"] for s in r["samples"]] == [0, 1], k)
        for s in r["samples"]:
            j = s["j"]
            require(abs(r["vjp"][j]-s["native"]) < 1e-7 and abs(r["normal_vjp"][j]) < 1e-7, k)
            require(abs(s["native"]-s["projected"]) > 1e-6 and abs(s["angular"]) > 1e-6, k)
            ref = dict(mesh=s["native"], normal=r["normal_vjp"][j], projected=s["projected"],
                       direction=-s["angular"], frozen=s["native"], frozen_normal=r["normal_vjp"][j])
            require(len(s["edits"]) == 3, k)
            for trial in s["edits"]:
                a, b = trial["pair"]
                for name, value in ref.items():
                    if name in a and name in b:
                        fd = (b[name]-a[name])/(2*trial["step"])
                        errors[name].append(abs(fd-value))
    require(seen == hidden, "location of wall discrepancy")
    for name, values in errors.items():
        print(name, len(values), "above 1e-6", sum(e > 1e-6 for e in values), "max", max(values))
        require(len(values) == (684 if name.startswith("frozen") else 680), name)
        if name in ("mesh", "normal"):
            require(sum(e > 1e-6 for e in values) == 668, name)
        else:
            require(max(values) < 1e-6, name)


def tips(root):
    a, b = (read(root/k, "edges")["rows"] for k in ("before", "after"))
    require(len(a) == len(b) == 90, "near-wall controls")
    require([i for i in range(90) if a[i] != b[i]] == [8, 9, 10, 11], "near-wall changes")
    for key, rows in (("before", a), ("after", b)):
        probes = read(root/key, "tips")["rows"]
        require([r["index"] for r in probes] == [8, 9, 10, 11], "tip coverage")
        for r in probes:
            i = r["index"]
            require(r["spec"] == rows[i]["spec"] and slots.valid(rows[i]["mesh"]), i)
            require(dict(a[i], mesh=b[i]["mesh"]) == b[i], i)
            require([e["j"] for e in r["edits"]] == [0, 1], i)
            if key == "before":
                require(max(r["distance"]) > 1e-4 and r["edits"][0]["native"] > 1e-4, i)
                require(all("replay_error" in e for e in r["edits"]), i)
            else:
                require(max(r["distance"]) < 1e-8, i)
                for e in r["edits"]:
                    require(max(e["native"], e["reverse"]) < 1e-7, i)
                    require(max(e["frozen"], e["fresh"]) < 1e-6, i)
        print(key, "worst near-wall tip distance", max(max(r["distance"]) for r in probes))


def check(root):
    controls(root, check_edges=False)
    tips(root)
    builds = []
    for folder in (root/"before", root/"after"):
        old = folder.name == "before"
        accepted = solids(folder, prior=False)
        status = audit(folder, accepted, prior=False)
        adjacent(folder, accepted, status)
        normals(folder, status, (("planes", 170, 680, 677),
                                 ("planar110", 96, 336 if old else 368, 363),
                                 ("planar111", 96, 384, 384)))
        self_check(folder, accepted)
        hidden = whole_mesh(folder, accepted)
        print(folder.name, Counter(status.values()))
        builds.append((accepted, status, hidden))
    (a, before, old_hidden), (b, after, new_hidden) = builds
    require(a.keys() == b.keys() and before.keys() == after.keys(), "coverage")
    require(old_hidden == new_hidden, "wall discrepancies")
    for k, r in a.items():
        if k[0] == "more" and k[1] in DISPLACED:
            require(dict(r, mesh=b[k]["mesh"]) == b[k], k)
        else:
            require(r == b[k], k)
    for k, reason in before.items():
        if k[0] == "more" and k[1] in RECOVERED:
            require(reason == "frozen" and after[k] == "ok", k)
        else:
            require(after[k] == reason, k)
    require(Counter(after.values()) == {"ok": 449, "frozen": 11, "layout or geometry": 11, "velocity": 3},
            "coverage")
    centers(root/"after", new_hidden)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    check(parser.parse_args().folder)
