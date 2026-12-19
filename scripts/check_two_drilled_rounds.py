"""Audit two independent through-cuts, including unavailable and unsafe results."""

import argparse
from collections import Counter
import hashlib
from itertools import product
import json
from pathlib import Path
from statistics import median

import numpy as np

from check_bore_study import require
from check_drilled_rounds import controls, double, static as single
from check_selective_chamfers import audit_motion, discrepancy
from probe_rounded_clearance import OFFSETS, target
from validate_bore_arrays import analytical, RESOLUTIONS, STEPS
from validate_drilled_rounds import double_inputs, DOUBLE_SEED, inputs, reference, SCOPES
from validate_opening_replay import valid


def records(data, mode, reserved=False):
    require(data["mode"] == mode and data["seed"] == (DOUBLE_SEED if reserved else None), mode)
    for r, case in zip(data["rows"], double_inputs(mode, reserved), strict=True):
        require(all(r[k] == v for k, v in case.items()), case)
        yield r


def unavailable(r):
    return "uncertified surface-surface intersection for Sphere × Cylinder" in r["error"]


def static(data, reserved=False, old=False):
    maxima, count = Counter(), Counter()
    slopes = []
    for row in records(data, "static", reserved):
        k = dict(one=1, vertical=4, all=12)[row["scope"]]
        blocked = old and k == 12 and row["x"][3] == 2.5
        missed_fine = old and k == 12 and row["x"][3] == .25
        require(row["ok"] == (not blocked and not missed_fine), row["id"])
        for key, delta in (("nominal", 0.), ("edited", .01)):
            x = row["x"].copy()
            x[9] += delta
            p = row[key]
            expected = json.loads(json.dumps(reference(row["scope"], x, row["shift"])))
            require(discrepancy(p["expected"], expected) < 1e-10, row["id"])
            for name in ("occt", "dcad"):
                c = p[name]
                if blocked and name == "dcad":
                    require(not c["ok"] and unavailable(c), c)
                    continue
                require(c["ok"] and c["valid"] and c["contacts"] == k*(4 if k == 12 else 2)
                        and c["curves"] == dict(CIRCLE=2*k+4, LINE=14+k)
                        and c["surfaces"] == dict(PLANE=6, CYLINDER=k+2, **({"SPHERE": 8} if k == 12 else {})), c)
                count[name] += 1
                for field in ("center_mm", "bounds_mm", "vertex_mm", "rim_mm", "arc_mm",
                              "radius_mm", "axis", "normal", "volume_rel"):
                    require(0 <= c[field] < (1e-8 if field == "volume_rel" else 1e-6), field)
                    maxima[field] = max(maxima[field], c[field])
        ref = row["nominal"]["expected"]
        for n in RESOLUTIONS:
            q = row[str(n)]
            if blocked:
                require(not q["ok"] and unavailable(q), q)
                continue
            require(valid(q["mesh"]) and valid(q["rounded"]) and analytical(q["seeding"]), (n, row["id"]))
            count["native"] += 1
            g = np.array(ref["gradient"])
            err = abs(q["gradient"]-g)/np.maximum(1., abs(g))
            vol = abs(q["mesh"]["signed_mm3"]/ref["mm3"]-1)
            require(abs(vol-q["volume_rel"]) < 1e-10 and max(abs(err-q["scaled"])) < 1e-10, row["id"])
            continuous = max(*err, vol) < .01
            count[str(n)] += int(continuous)
            require(q["ok"] == (n < 48 or continuous) and (n != 48 or continuous != missed_fine), row["id"])
            for label, v in [("volume", vol), ("size", max(err[:3])), ("fillet", err[3]),
                             ("bores", max(err[4], err[9])), ("position", max(err[5], err[6], *err[10:])),
                             ("rotation", max(err[7:9]))]:
                maxima[f"{n}_{label}"] = max(maxima[f"{n}_{label}"], float(v))
            if n == 48:
                slopes.append(float(max(err)))
    print("Static", dict(count), "median max slope", median(slopes), "worst", dict(maxima))


def before(data):
    count, worst = Counter(), Counter()
    for r in records(data, "motion"):
        if r["scope"] == "all" and r["x"][3] == 2.5:
            require(not r["ok"] and unavailable(r), r["id"])
            count["unavailable"] += 1
            continue
        require(valid(r["base"]) and analytical(r["seeding"]) and r["ok"] == (r["scope"] == "one"), r["id"])
        for q, (i, h) in zip(r["probes"], product(range(12), STEPS), strict=True):
            require((q["parameter"], q["h"]) == (i, h) and "error" not in q, q)
            for b, sign in zip(q["ends"], (1, -1), strict=True):
                require(b["sign"] == sign and b["signature"] and valid(b["mesh"]) and valid(b["replay"])
                        and min(b["rounded_cos"], b["rounded_replay_cos"]) > 0 and b["normal"] < 1e-7, b)
                moved = b["position_mm"] >= 1e-7
                require(b["ok"] == (b["same_layout"] and not moved), b)
                count["moved"] += moved
                count["layout"] += not b["same_layout"]
                count["both"] += moved and not b["same_layout"]
                worst["position"] = max(worst["position"], b["position_mm"])
            if all(b["ok"] for b in q["ends"]):
                error = max(q["errors"].values())
                require(q["ok"] == (error < 1e-6) and len(q["errors"]) == 7, q)
                count["derivatives"] += not q["ok"]
                worst["derivatives"] = max(worst["derivatives"], error)
            else:
                require(not q["ok"] and "errors" not in q, q)
            count["passed"] += q["ok"]
    require(count == Counter(unavailable=8, moved=32, layout=420, both=20, derivatives=12, passed=1234), count)
    print("Old motion", dict(count), dict(worst))


def clearance(data, stage):
    accepted = []
    for offset, q in zip(OFFSETS, data["rows"], strict=True):
        ref = target(offset, data.get("width", 10.))
        require(q["offset"] == offset and abs(q["expected"]-ref) < 1e-10, offset)
        occt = q["occt"]
        require(occt["valid"] and abs(occt["volume"]-ref) < 1e-8*ref, occt)
        step = q["step"]
        overlap = stage in ("candidate", "wide") and offset in (-.0001, -.001)
        if overlap or (offset > 0 and stage != "before"):
            error = abs(step["volume"]-ref)
            require(step["valid"] and "vertices" in q["capture"] and abs(error-step["error_mm3"]) < 1e-10, offset)
            require((error >= 1e-8*ref) == (overlap and offset == -.001), offset)
            accepted.append((offset, error))
        else:
            require(all("refused" in q[k] for k in ("capture", "step")), q)
        require(q["ok"] == (not (stage == "before" and offset > 0 or overlap and offset == -.001)), offset)
    print("Clearance", stage, accepted)


def costs(a, b):
    pairs = []
    for old, new in zip(records(a, "cost"), records(b, "cost"), strict=True):
        for r in (old, new):
            require(len(r["trials"]) == 6, r["id"])
        require(new["ok"], new["id"])
        for row in (new, old):
            if row["ok"]:
                for trial in row["trials"]:
                    require(all(0 < trial[k] < float("inf") for k in ("build_ms", "plan_ms", "capture_ms",
                                                                       "replay_ms", "reverse_ms")), row["id"])
                    # The boundary of a box with two through-holes has
                    # genus two. A closed triangular mesh has F = 2V+4.
                    require(trial["triangles"] == 2*trial["vertices"]+4, trial)
        if old["scope"] == "all" and old["x"][3] == 2.5:
            require(not old["ok"] and all(unavailable(t) for t in old["trials"]), old["id"])
            continue
        require(old["ok"], old["id"])
        pairs.append((old, new))
    for key in ("vertices", "triangles", "build_ms", "plan_ms", "capture_ms", "replay_ms", "reverse_ms"):
        values = [[median(t[key] for t in r["trials"][1:]) for r in pair] for pair in pairs]
        ratios = [y/x for x, y in values]
        print(key, list(map(median, zip(*values))), "ratio", median(ratios), "max", max(ratios),
              "over 10%", [p[0]["id"] for p, v in zip(pairs, ratios) if v > 1.1])


def fingerprint(data):
    return hashlib.sha256(json.dumps(data["rows"], sort_keys=True, allow_nan=False).encode()).hexdigest()



def verify(folder, candidate=None):
    def read(key):
        return json.loads((folder/(key+".json")).read_bytes())

    if candidate is None:
        info = read("suites")
    else:
        info = dict(revision=read("static")["revision"], sha256=read("static")["sha256"],
                    candidate_sha256=read("clearance-candidate")["sha256"],
                    previous_sha256=read("static-before")["sha256"], unchanged={})
        for name in ("static", "static-reserved", "motion", "motion-reserved", "pilot"):
            first = json.loads((candidate/(name+".json")).read_bytes())
            require(first["sha256"] == info["candidate_sha256"], name)
            info["unchanged"][name] = fingerprint(first)
    require(len({info["sha256"], info["candidate_sha256"], info["previous_sha256"]}) == 3, "build identities")

    def report(key):
        data = read(key)
        saved = key.endswith("-before")
        intermediate = key.endswith("-candidate")
        build = "previous_sha256" if saved else "candidate_sha256" if intermediate else "sha256"
        require(data["sha256"] == info[build], key)
        if not saved and not intermediate:
            require(data["revision"] == info["revision"], key)
        if key in info["unchanged"]:
            require(fingerprint(data) == info["unchanged"][key], key)
        return data

    static(report("static-before"), old=True)
    before(report("motion-before"))
    previous = Path(__file__).resolve().parents[1]/"docs/results/drilled-rounds/double.json"
    double(json.loads(previous.read_bytes()), report("pilot-before"))
    names = {"pilot"}
    for reserved, suffix in ((False, ""), (True, "-reserved")):
        static(report("static"+suffix), reserved)
        motion = report("motion"+suffix)
        audit_motion(list(records(motion, "motion", reserved)),
                     ((q["id"], q, q["segments"]) for q in double_inputs("motion", reserved)))
        names.update(("static"+suffix, "motion"+suffix))
    require(set(info["unchanged"]) == names, "candidate comparison")
    for key, stage in (("clearance-before", "before"), ("clearance-candidate", "candidate"), ("clearance", "final")):
        clearance(report(key), stage)
    wide = report("wide")
    require(wide["width"] == 16 and wide["rows"] == report("wide-before")["rows"], "wide baseline")
    clearance(wide, "wide")
    for row, offset in zip(report("wide-edges")["rows"], (-.0001, -.001), strict=True):
        require(row["offset"] == offset, offset)
        for source in ("dcad", "occt"):
            body = row[source]
            edges = [e for e in body["edges"] if e["neighbors"] == ["CYLINDER"]]
            require(body["valid"] and len(edges) == 2, source)
            for e in edges:
                if source == "dcad":
                    require(e["curve"] == "LINE" and abs(e["radial_error_mm"]+offset) < 1e-10, e)
                else:
                    require(e["curve"] == "BSPLINE" and max(e["radial_error_mm"], e["height_error_mm"]) < 1e-8, e)
    pilot = report("pilot")
    for scope, r in zip(SCOPES, pilot["rows"], strict=True):
        original = next(q for q in report("motion")["rows"] if q["scope"] == scope and q["x"] == r["x"]
                        and q["shift"] == r["shift"] and q["segments"] == r["segments"])
        require(r["ok"] and r["mesh"]["ok"] and r["step"]["ok"] and r["motion"]
                and r["probes"] == original["probes"], scope)
    controls(report)
    single(report("controls/single-static"))
    audit_motion(report("controls/single-motion")["rows"],
                 ((q["id"], q, q["segments"]) for q in inputs("motion", False)))
    costs(report("cost-before"), report("cost"))
    costs(report("repeat-before"), report("repeat"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--candidate", type=Path, help="Fresh first-candidate runs in place of archived hashes")
    args = parser.parse_args()
    verify(args.folder, args.candidate)
