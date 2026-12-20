"""Verify the split-arc study on raw or compressed measurements."""
import argparse
from collections import Counter, defaultdict
import math
from pathlib import Path

import numpy as np

from test_short_step_rims import check_rim
from validate_chord_endpoint import check_step, error, read, require, slots, smooth
from validate_corner_incidence import fresh
from validate_cylinder_fans import whole_mesh
from validate_short_rims import caps


def arc_errors(row, path):
    spec = row["spec"]
    k = spec["scale"]
    r = 1.7*k
    alpha = math.radians(-spec["angle"])
    beta = math.acos(1.+spec["gap"]/r)
    edges = row[path+"_arcs"]
    spans = defaultdict(list)
    for e in edges:
        a, b = e["ends"]
        z = min((0., 10.*k), key=lambda h: abs(h-a[2]))
        require(e["kind"] == "CIRCLE", e)
        yield abs(e["radius"]-r)
        yield math.dist(e["center"], [0., 0., z])
        for p in (a, b):
            yield abs(p[2]-z)
            yield abs(math.hypot(*p[:2])-r)
        lo, hi = sorted(math.atan2(p[1], p[0]) for p in (a, b))
        yield abs(e["length"]-r*(hi-lo))
        spans[z, hi < 0.].append((lo, hi, e["length"]))
    for z in (0., 10.*k):
        for lower, start, stop in ((True, -alpha, -beta), (False, beta, math.pi-alpha)):
            pieces = sorted(spans[z, lower])
            require(pieces, (spec, path, z, lower))
            cursor = start
            for lo, hi, length in pieces:
                yield abs(cursor-lo)*r
                cursor = hi
            yield abs(stop-cursor)*r
            yield abs(sum(p[2] for p in pieces)-r*(stop-start))


def derivatives(row, errors, *, upper=False):
    k = row["spec"]["scale"]
    r = 1.7*k
    d = r+row["spec"]["gap"]
    s = math.sqrt(r*r-d*d)
    rates = np.array(row["rates"])
    dn = np.zeros((2, 12, 3))
    dn[0, [5, 11]] = [d/r**2, d*d/(s*r*r), 0.]
    dn[1, [5, 11]] = [1./r, d/(s*r), 0.]
    if upper:
        dn[:, :, 1] *= -1.
    require(len(set(row["idx"])) == 4 and len(set(row["loc"])) == 12, row["index"])
    require(max(row["distance"]) < 1e-8, row["index"])
    errors["normal"].append(error(row["normal"], np.array(row["target"])))
    errors["forward"].append(error(row["forward"], rates))
    for target, name in ((rates, "position_vjp"), (dn, "normal_vjp")):
        flat = target.reshape(2, -1)
        errors[name].append(error(row[name], flat @ np.linspace(-.7, .8, flat.shape[1])))
    edits = row["edits"]
    require(len(edits) == 12, row["index"])
    for i, (lo, hi) in enumerate(zip(edits[::2], edits[1::2], strict=True)):
        j, step = i//3, k*(1e-6, 5e-7, 2.5e-7)[i%3]
        require(lo["j"] == hi["j"] == j and hi["step"] == -lo["step"] == step, i)
        for e in (lo, hi):
            require(all(e[t] for t in ("layout", "signature", "valid", "same")), e)
            require(max(e["distance"]) < 1e-8, e)
        for key in ("fresh", "frozen", "fresh_n", "frozen_n", "volume"):
            expected = dn if key.endswith("_n") else np.array(row["expected"]) if key == "volume" else rates
            slope = (np.array(hi[key])-lo[key])/(2*step)
            errors["fd_"+key].append(error(slope, expected[j]))


def openings(root):
    a, b = (read(root/k, "lower_motion")["rows"] for k in ("before", "after"))
    original = [r["spec"] for r in read(root/"after", "chord")["rows"] if r["offset"] < 0.]
    require(len(a) == len(b) == 88 and [r["spec"] for r in b[:24]] == original, "coverage")
    errors = defaultdict(list)
    counts = Counter()
    for i, (old, r) in enumerate(zip(a, b, strict=True)):
        require(old["spec"] == r["spec"] and old["exact"] == r["exact"] and r["index"] == i, i)
        require(slots.valid(r["mesh"]) and r["valid"], i)
        require(r["seeds"]["local_probe_steps"] == r["seeds"]["full_fallback_params"] == 0, i)
        check_step(r, r["volume"])
        errors["gradient"].append(error(r["gradient"], np.array(r["expected"])))
        require(abs(r["moments"][0]/r["volume"]-1.) < 1e-9, i)
        if r["exact"]:
            require(old == r and "inconsistent" in r["velocity_error"], i)
            counts["contact"] += 1
            continue
        counts["old pass" if "forward" in old else "collapsed" if old.get("valid") else "refused"] += 1
        for path in ("direct", "retained"):
            errors["arcs"].extend(arc_errors(r, path))
        derivatives(r, errors)
    print("original and randomized", counts)
    require(counts == {"old pass": 24, "collapsed": 10, "refused": 22, "contact": 32}, counts)
    for key, values in errors.items():
        print(key, len(values), "median, p95, max", *np.quantile(values, [.5, .95, 1.]))
        bound = 1e-6 if key.startswith("fd_") else 1e-8 if key in ("arcs", "normal") else 1e-7
        require(max(values) < bound, key)


def meshes(root):
    after = root/"after"
    specs = {i: r["spec"] for i, r in enumerate(read(after, "lower_motion")["rows"]) if not r["exact"]}
    for key in ("lower_full", "axes"):
        n = 8 if key == "axes" else 2
        for phase in ("before", "after"):
            rows = read(root/phase, key)["rows"]
            if phase == "after":
                require([r["index"] for r in rows] == list(specs), key)
            complete = 0
            maxima = defaultdict(list)
            for r in rows:
                require(specs[r["index"]] == r["spec"], key)
                if "error" in r or len(r["edits"]) != n:
                    continue
                values = []
                for j, e in enumerate(r["edits"]):
                    require(e["j"] == j, j)
                    if not e.get("layout") or "frozen" not in e:
                        break
                    if key == "axes":
                        for path in ("fresh", "frozen"):
                            for metric in ("worst", "normal"):
                                values.append(e[path][metric])
                                maxima[path+"_"+metric].append(values[-1])
                    else:
                        values.extend(e[k] for k in ("end", "reverse", "worst", "tip_fd", "frozen", "tip_replay"))
                else:
                    complete += max(values) < 1e-6
            print(key, phase, "complete", complete, "of 56", {k: max(v) for k, v in maxima.items()})
            if phase == "after":
                require(complete == 56, key)


def moments(root, *, previous=None, expected=182):
    baseline = root/"before" if previous is None else previous
    folder = root/"after"
    refs = read(folder, "precise")["rows"]
    studies = {k: read(folder, k)["rows"] for k in ("integrals", "extended", "endpoint")}
    available = {(k, i) for k, rows in studies.items() for i, r in enumerate(rows) if "jacobian" in r}
    require(len(available) == len(refs) == expected, len(refs))
    for k, rows in studies.items():
        for i, (old, r) in enumerate(zip(read(baseline, k)["rows"], rows, strict=True)):
            require(old["spec"] == r["spec"], (k, i))
            if "jacobian" not in r:
                require(old == r, (k, i))
    for ref in refs:
        k, i = ref["source"], ref["index"]
        available.remove((k, i))
        row = studies[k][i]
        jac = np.array(ref["jacobian"])
        require(error(row["jacobian"], jac) < 1e-6, (k, i))
        require(error(row["reverse"], jac @ [.2, -.5, .6, .1]) < 1e-6, (k, i))
        for t in ("moments", "fine"):
            require(error(row[t], np.array(row["target"])) < 1e-6, (k, i))
        check_step(row, row["target"][0])
    print("moments", len(refs), "max scaled error", max(r["native"] for r in refs))
    for i, r in enumerate(read(folder, "edges")["rows"]):
        base = studies["extended"][i]
        require(r["spec"] == base["spec"], i)
        if "jacobian" in base:
            require(slots.valid(r["mesh"]) and r["valid"], i)
            require(error(r["gradient"], np.array(base["jacobian"])[:2, 0]) < 1e-6, i)
        else:
            require("error" in r and "gradient" not in r, i)


def corpus(root, *, previous=None, build="after", captures=651, passes=463, chord_wall=False, resampled=False):
    groups = ("chord", "extra", "stations", "threshold", "more", "adjacent", "cutoff")
    folder = root/build
    baseline = root/"before" if previous is None else previous
    accepted = {}
    for k in groups:
        a, b = (read(p, k)["rows"] for p in (baseline, folder))
        for i, (x, r) in enumerate(zip(a, b, strict=True)):
            require(x["spec"] == r["spec"] and x["offset"] == r["offset"], (k, i))
            if not r.get("valid"):
                require(r == x and "error" in r and k == "extra" and i in (21, 27, 87), i)
                continue
            accepted[k, i] = r
            require(slots.valid(r["mesh"]), (k, i))
            check_step(r, r["volume"])
            require(error(r["gradient"], np.array(r["expected"])) < 1e-6, (k, i))
            require(abs(r["moments"][0]/r["volume"]-1.) < 1e-6, (k, i))
            if x != r:
                if resampled:
                    require(dict(x, mesh=r["mesh"]) == r, (k, i))
                elif chord_wall:
                    require(r["offset"] > 0., (k, i))
                else:
                    require(k in ("chord", "extra") and r["offset"] < 0., (k, i))
    require(len(accepted) == captures, len(accepted))
    for path in ("direct", "retained"):
        print(path, len(accepted), "max volume and centroid errors",
              max(abs(r[path]["volume"]/r["volume"]-1.) for r in accepted.values()),
              max(math.dist(r[path]["centroid"], r["occt"]["centroid"]) for r in accepted.values()))
    replay = [r for k in ("self", "adjself", "cutself") for r in read(folder, k)["rows"]]
    require(len(replay) == len(accepted) and {(r["group"], r["index"]) for r in replay} == set(accepted), "replay")
    for r in replay:
        require(max(r["normal"], r["position"]) < 1e-8, r)
    whole_mesh(folder, accepted, complete=chord_wall)
    singular = read(folder, "singular")["rows"]
    require(len(singular) == 70, "contacts")
    for r in singular:
        base = accepted[r["group"], r["index"]]
        require(r["spec"] == base["spec"] and r["solid"] == base["gradient"], r["index"])
        for j in ("0", "1", "reverse"):
            require("inconsistent" in r[j+"_error"], j)
    sources = ("motion108", "motion109", "motion110", "motion111")
    def probes(d):
        return {(r["group"], r["index"]): r for key in sources for r in read(d, key)["rows"]}
    old, current = probes(baseline), probes(folder)
    require(set(current) == {k for k in accepted if k[0] != "cutoff"}, "motion coverage")
    outcomes, contact_edits = Counter(), Counter()
    for k, r in current.items():
        base = accepted[k]
        require(base["spec"] == r["spec"] and len(r["edits"]) == 12, k)
        for cap in r["caps"]:
            require(cap["loop"] and cap["oriented"] and abs(cap["area_error"]) < 1e-3, k)
            require(max(cap["distance"]) < 1e-8, k)
        if r["offset"] == 0.:
            for a, e in zip(old[k]["edits"], r["edits"], strict=True):
                if "volume" in e:
                    require(e["valid"] and not e["layout"] and max(e["distance"]) < 1e-8, k)
                    require(abs(e["volume"]/e["volume_target"]-1.) < 1e-9, k)
                else:
                    require("error" in e and "volume" not in a, k)
                contact_edits["pass" if "volume" in e else "refused"] += 1
            continue
        reason, rates = smooth(r, base)
        outcomes[reason] += 1
        require(max(rates[:2]) < 1e-7 and fresh(r) < 1e-6, k)
        if reason != "ok":
            require(r == old[k], (k, reason))
    print("smooth", outcomes, "contact edits", contact_edits)
    if chord_wall:
        require(outcomes == {"ok": 488} and contact_edits == {"pass": 840}, outcomes)
    else:
        require(outcomes == {"ok": passes, "frozen": 11, "layout or geometry": 11}, outcomes)


def controls(root):
    def rows(phase, name):
        return read(root/phase, name)["rows"]

    for key in ("disk", "motion", "pose", "scale", "ops", "endpoint", "step108",
                "tips", "normals", "motion110", "motion111", "singular",
                "planes", "planar110", "planar111", "full", "adjfull", "cutfull",
                "centers", "cutcenters", "posed", "adjself", "cutself", "rims112", "step112", "spans"):
        require(rows("before", key) == rows("after", key), key)
    trims(root/"after")


def trims(folder):
    caps(folder)
    for path in ("direct", "retained"):
        counts = Counter()
        for row in read(folder, "spans")["rows"]:
            s = row[path]
            require(s["valid"] and s["solids"] == 1, path)
            if row["group"] == "polygon":
                require(s["edges"] == ["LINE"]*(3*row["n"]), path)
                counts["line"] += 1
            else:
                check_rim(s["rim"], row["spec"])
                check_step(row, row["volume"])
                counts["circle"] += 1
        require(counts == {"line": 12, "circle": 86}, path)



def crossing_controls(root):
    def rows(phase, name):
        return read(root/phase, name)["rows"]

    for name in ("contact", "nearby", "strips", "repairs", "finer", "new", "moments"):
        for i, (a, b) in enumerate(zip(rows("before", name), rows("after", name), strict=True)):
            if a == b:
                continue
            if name == "moments":
                require(a["values"] == b["values"] and error(a["slope"], np.array(b["slope"])) < 1e-7, i)
                continue
            require(a["spec"] == b["spec"] and slots.valid(b["mesh"]), (name, i))
            if name in ("contact", "nearby"):
                require(b["endpoint_speed_error"] < 1e-7 and max(b["endpoints"]) < 1e-8, (name, i))
                for path in ("direct", "retained"):
                    s = b[path]
                    require(s["valid"] and s["solids"] == 1, i)
                    require(abs(s["volume"]/b["reference"]["volume"]-1.) < 1e-6, i)
                continue
            require(max(b["junctions"]) < 1e-8, (name, i))
            for field in ("forward", "reverse"):
                require(error(b[field], np.array(a[field])) < 1e-7, (name, i))
            for q in b["pairs"]:
                hi, lo = q["ends"]
                j = q["j"]
                for e in (hi, lo):
                    require(e["layout"] and e["signature"] and e["valid"], (name, i))
                for path in ("fresh", "frozen"):
                    fd = (np.array(hi[path])-lo[path])/(2*q["step"])
                    require(error(fd, np.array(b["forward"])[j, :, 1]) < 1e-6, (name, i))


def check(root):
    openings(root)
    meshes(root)
    moments(root)
    crossing_controls(root)
    controls(root)
    corpus(root)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    check(parser.parse_args().folder)
