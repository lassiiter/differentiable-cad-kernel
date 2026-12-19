"""Recompute integrated joined-opening gates from the archived CPU runs."""

import argparse
from collections import Counter, defaultdict
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from check_bore_study import require
from check_joined_bores import check_shape
from check_joined_torch import controls
from validate_bore_web import steps
from validate_joined_integrated import cases, reference, theta
from validate_joined_solver import BACKTRACKS, RATIO, STEPS, TOL, plan
from validate_joined_motion import PARAMS


class Audit:
    def __init__(self):
        self.counts = Counter()
        self.metrics = defaultdict(list)
        self.misses = defaultdict(list)
        self.failures = []

    def record(self, name, value):
        require(np.isfinite(value), name)
        self.metrics[name].append(value)

    def gate(self, name, value, threshold):
        self.record(name, value)
        if value >= threshold:
            self.misses[name].append(self.where)

    def check(self, label, record, fn):
        self.counts[label] += 1
        try:
            require("failure" not in record, record.get("failure"))
            if "elapsed" in record:
                self.record(label+"_s", record["elapsed"])
            fn(record)
        except (ValueError, KeyError, TypeError, IndexError) as exc:
            self.failures.append([self.where, label, repr(exc)[:250]])

    def summary(self):
        def distribution(xs):
            return dict(n=len(xs), median=float(np.median(xs)), p95=float(np.percentile(xs, 95)),
                        maximum=float(max(xs)), minimum=float(min(xs)))
        return dict(counts=dict(self.counts), metrics={k: distribution(v) for k, v in self.metrics.items()},
                    failures=self.failures, misses={k: dict(n=len(v), first=v[0]) for k, v in self.misses.items()})


def fit(a, r, row):
    goal, bounds, _ = plan(row, "height")
    history = r["history"]
    require(goal == r["goal"] and 0 < len(history) <= STEPS, "target or budget")
    require(sum(z[1] for z in history) == r["backtracks"], "backtracks")
    require(r["stopped"] == (history[-1][4] is None) and (r["stopped"] or len(history) == STEPS), "stop")
    for j, (loss, rejects, layout, high, accepted, calls) in enumerate(history):
        require(0 <= layout+high <= rejects <= BACKTRACKS and calls == high+int(bool(accepted)), j)
        if accepted is None:
            require(j+1 == len(history) and loss < TOL and not rejects, j)
        else:
            after = history[j+1][0] if j+1 < len(history) else r["final"]["loss"]
            require(loss >= TOL and accepted == (rejects < BACKTRACKS), j)
            require(after <= loss*RATIO+1.1e-12 if accepted else abs(after-loss) < 1e-12, j)
        a.counts.update(iterations=1, accepted=int(bool(accepted)), layout_rejections=layout,
                        loss_rejections=high, other_rejections=rejects-layout-high, loss_calls=1+calls)
    require(abs(history[0][0]-.137**2/2) < 1e-12, "initial loss")
    for name in ("best", "final"):
        z = r[name]
        require(all(lo <= val <= hi for val, (lo, hi) in zip(theta(row, z["x"]), bounds, strict=True)),
                "changed priors")
        error = abs(z["x"][2]-goal[2])
        require(z["field"] < 1e-7 and abs(z["loss"]-error**2/2) < 1e-12, "fit field")
        a.gate(name+"_mm", error, .001)
    require(r["error"] == abs(r["best"]["x"][2]-goal[2]) and r["reached"] == (r["error"] < .001)
            and abs(r["best"]["loss"]-min([z[0] for z in history]+[r["final"]["loss"]])) < 1e-12, "best")
    a.record("solver_s", r["seconds"])


def boundary(b):
    v, e, f, loops, _ = b["signature"]
    require(b["paired"] and b["shells"] == 1 and b["half_edges"] == 2*e and b["inner"] == [1, 1]
            and b["reversed_cylinders"] == 2 and not b["independent"] and v-e+f == 2 and loops == f+2, b)


def mesh(a, m, expected, faces):
    require(m["vertices"] == m["unique"] and m["triangles"] == 2*m["vertices"]
            and m["bad_counts"] == m["unmatched"] == 0 and m["faces"] == faces
            and m["min_cos"] > 0 and abs(m["volume"]-m["reported"]) < 1e-8, m)
    a.record("min_cos", m["min_cos"])
    a.gate("mesh_volume", abs(m["volume"]/expected-1), .01)


def solid(a, key, s, expected):
    check_shape(s, expected, False, True)
    require(all(len(e["support"]) in (1, 2) for e in s["trims"]), "support count")
    for field in ("center_mm", "volume_rel", "max_mm", "endpoint_mm", "arc_mm", "angle_rad", "support_mm"):
        a.record(key+"_"+field, s[field])
    a.gate(key+"_mass", abs(s["mass"]/expected-1), 1e-8)


def inertia(a, s):
    ref, step = s["occt"], s["step"]
    moment = np.array(ref["inertia"])
    a.gate("inertia", np.linalg.norm(moment-step["inertia"])/np.linalg.norm(moment), 1e-8)
    a.gate("centroid_mm", np.linalg.norm(np.array(ref["center"])-step["center"]), 1e-6)


def direction(a, rec, i, gap, slope, n):
    require(rec["i"] == i and "error" not in rec, rec.get("error", i))
    a.record("direction_s", rec["seconds"])
    for key, value, scale in zip(("position", "normal"), rec["absolute"], rec["scale"], strict=True):
        a.gate(key, value, 1e-6)
        if scale:
            a.record(key+"_rel", value/scale)
    a.gate("adjoint", abs(rec["pull"]-rec["push"]), 1e-6)
    a.gate("independent", abs(rec["pull"]-rec["independent"]), 1e-6)
    error = abs(rec["slope"]-slope)
    a.gate("slope_"+n, error/max(1., abs(slope)), .01)
    if i in (7, 8, 12, 13, 14):
        a.gate("rigid", error, 1e-6)
    hs = steps(abs(gap)) if i in PARAMS else (1e-4, 1e-5)
    for j, (trial, h) in enumerate(zip(rec["probes"], hs, strict=True)):
        require(trial["h"] == h and "error" not in trial, trial.get("error", h))
        require(len(trial["seconds"]) == 2, "signs")
        for t in trial["seconds"]:
            a.record("trial_s", t)
        kind = "tools" if i in PARAMS else "other"
        a.gate(f"trial_{kind}_{j}", max(trial["error_abs"]), 1e-6)
        if i in PARAMS:
            ref = rec["reference"][j]
            a.gate(f"ordinary_{j}", max(ref["ordinary"]), 1e-6)
            a.gate("extended", max(ref["extended"]), 1e-6)
        if i == 4 and j == 1:
            require(len(trial["fresh"]) == 2, "fresh count")
            for other in trial["fresh"]:
                require("error" not in other, other.get("error"))
                a.record("fresh_s", other["seconds"])
                a.gate("fresh_mm", other["distance"], 1e-7)
                a.counts["fresh_owner_mismatches"] += int(not other["layout"])


def motion(a, m, row, ref, n):
    a.gate("fields", max(m["fields"]), 1e-7)
    a.gate("unit", m["unit"], 1e-10)
    for field in ("forward_s", "backward_s"):
        a.record(field, m[field])
    original = a.where
    for rec, i, slope in zip(m["directions"], theta(row, list(range(15))), ref["gradient"]+[0.]*3, strict=True):
        a.where = [*original, i]
        a.check("direction", rec, lambda r: direction(a, r, i, row["gap"], slope, n))
    a.where = original


def review(a, case, r):
    index, row, n = case["index"], case["row"], case["segments"]
    a.where = [index, n]
    a.counts["programs"] += 1
    a.record("total_s", r["seconds"])
    a.record("peak_kib", r["peak_kib"])
    a.check("capture", r["capture"], lambda c: require(len(c["graph"]) == 64, "graph"))
    if "fit" in r:
        a.check("fit", r["fit"], lambda z: fit(a, z, row))
    if "missing" in r:
        a.failures.append([a.where, "missing", r["missing"]])
    for name in ("base", "best"):
        a.where = [index, n, name]
        if name not in r:
            require(name == "best" and "missing" in r, "unexplained missing state")
            continue
        s = r[name]
        require(s["x"] == (row["x"] if name == "base" else r["fit"]["best"]["x"]), "state inputs")
        ref = reference(row["scope"], s["x"], row["shift"])
        require(ref == s["ref"], "reference")
        v = ref["mm3"]
        a.check("occt", s["occt"], lambda z: solid(a, "occt", z, v))
        if "missing" in s:
            require("failure" in r["capture"], "unexplained missing capture")
            continue
        a.check("boundary", s["boundary"], boundary)
        a.check("mesh", s["mesh"], lambda z: mesh(a, z, v, s["boundary"]["signature"][2]))
        a.check("step", s["step"], lambda z: solid(a, "step", z, v))
        a.check("mass", s, lambda z: inertia(a, z))
        a.check("motion", s["motion"], lambda z: motion(a, z, row, ref, n))


def layout(a, z, gap):
    require(len(z["signs"]) == 2 and z["h"] == steps(abs(gap))[1], "fresh probe")
    identical = True
    for sign in z["signs"]:
        require(sign["signature"] and not sign["same_parent"], "independent owner expected")
        a.gate("fresh_slot_mm", sign["slot_mm"], 1e-7)
        a.counts["fresh_f32_changes"] += int(not sign["f32"])
        if sign["indices"] and sign["owners"]:
            a.gate("fresh_corner", sign["normal"], 1e-7)
        else:
            identical = False
            a.counts["buffer_changes"] += 1
    a.gate("fresh_position_fd", z["position_fd"], 1e-6)
    if identical:
        a.gate("fresh_normal_fd", z["normal_fd"], 1e-6)
    else:
        require("missing" in z, "missing reason")
        a.counts["unpaired_normals"] += 1


def collect(root, held):
    layout_script = Path(__file__).with_name("compare_joined_layout.py")
    digest = sha256(layout_script.read_bytes()).hexdigest()
    wanted = list(cases(held))
    require(len(wanted) == (128 if held else 464), "case count")
    data = dict(layout_script=digest, rows=[])
    for k, case in enumerate(wanted):
        raw = (root/f"{k:04}.json").read_bytes()
        item = json.loads(raw)
        side = json.loads((root/f"layout-{k:04}.json").read_bytes())
        require(side["source"] == sha256(raw).hexdigest() and side["script"] == digest, k)
        if not k:
            data["header"] = item["header"]
        require(item["header"] == data["header"] and item["case"] == case, k)
        data["rows"].append(dict(case=case, result=item["result"], layout=side["result"]))
    require(len(list(root.glob("*.json"))) == 2*len(wanted), "unexpected inputs")
    return data


def audit(data, held):
    meta = data["header"]
    require(meta["reserved"] == held and len(meta["revision"]) == 40 and len(meta["extension"]) == 64, "build")
    groups = {name: Audit() for name in ("all", "original", "reversed", "24", "48")}
    for item, case in zip(data["rows"], cases(held), strict=True):
        require(item["case"] == case, case)
        row, n = case["row"], case["segments"]
        for key in ("all", "reversed" if row["reverse"] else "original", n):
            a = groups[key]
            review(a, case, item["result"])
            side = item["layout"]
            for name in ("base", "best"):
                a.where = [case["index"], n, name]
                a.check("layout", side.get(name, side), lambda z: layout(a, z, row["gap"]))
    require(groups["all"].counts["programs"] == (128 if held else 464), "incomplete")
    return {key: a.summary() for key, a in groups.items()}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("folder", type=Path)
    ap.add_argument("--reserved", action="store_true")
    ap.add_argument("--collect", type=Path, help="directory of completed runs, including layout probes")
    ap.add_argument("--guards", type=Path, help="recomputed public control files")
    args = ap.parse_args()
    folder = args.folder
    folder.mkdir(parents=True, exist_ok=True)
    path = folder/"runs.json.gz"
    stats = folder/"summary.json"
    if args.collect:
        data = collect(args.collect, args.reserved)
    else:
        data = json.loads(gzip.decompress(path.read_bytes()))
    summary = audit(data, args.reserved)
    controls(folder, {"rows": [data["header"]]}, args.guards, bool(args.collect and args.guards))
    if args.collect:
        raw = json.dumps(data, separators=(",", ":"), allow_nan=False).encode()
        path.write_bytes(gzip.compress(raw, compresslevel=6, mtime=0))
        stats.write_text(json.dumps(summary, indent=2, allow_nan=False)+"\n")
    else:
        require(summary == json.loads(stats.read_bytes()), "archive summary mismatch")
    for key, values in summary.items():
        print(key, values["counts"], "failed checks", len(values["failures"]))
        print("misses", {k: v["n"] for k, v in values["misses"].items()})
    require(not summary["all"]["failures"], "see failures in summary")
    # Ordinary differences and coarse slopes are scored separately.
    primary = [k for k in summary["all"]["misses"]
               if not k.startswith(("trial_tools_", "ordinary_"))
               and k not in ("slope_24", "fresh_position_fd", "fresh_normal_fd")]
    require(not primary, primary)


if __name__ == "__main__":
    main()
