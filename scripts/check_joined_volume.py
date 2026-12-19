"""Audit solid and mesh volume, fitted STEP, solver and timing evidence."""

import argparse
from collections import defaultdict
import gzip
import json
from pathlib import Path

import numpy as np

from check_bore_study import require
from check_joined_bores import check_shape
from check_joined_integrated import Audit, boundary
from check_joined_torch import controls
from probe_cross_drill import OFFSETS, exact
from probe_joined_api import cases
from probe_joined_volume import baseline, datasets
from time_joined_replay import inputs
from validate_bore_web import reference, steps
from validate_joined_motion import PARAMS
from validate_joined_replay import load
from validate_joined_torch import RES, theta


def disk_area(x):
    """Independent lens-area formula in extended precision for probe diagnosis."""
    a, u, v, b, s, t = x[[4, 5, 6, 9, 10, 11]]
    d = np.hypot(u-s, v-t)
    z = np.sqrt((a+b-d)*(a+b+d)*(d+a-b)*(d-a+b))/(2*d)
    p = (d+(a-b)*(a+b)/d)/2
    lens = a*a*np.arctan2(z, p)+b*b*np.arctan2(z, d-p)-z*d
    return np.arccos(np.longdouble(-1))*(a*a+b*b)-lens


def area_differences(x, i, h):
    """Remove the fixed stock term and isolate truncation by halving h."""
    params = np.array(x, dtype=np.longdouble)
    axis = np.eye(len(x), dtype=np.longdouble)[i]
    estimates = []
    for k in range(4):
        step = np.longdouble(h)/2**k
        left, right = disk_area(params-step*axis), disk_area(params+step*axis)
        estimates.append(x[2]*(left-right)/(2*step))
    original = estimates[0]
    for factor in (4, 16, 64):
        estimates = [(factor*b-a)/(factor-1) for a, b in zip(estimates, estimates[1:])]
    return float(original), float(estimates[0])


def review_state(a, case, state, old):
    row, n = case["row"], case["segments"]
    x = old["x"]
    ref = reference(row["scope"], x, row["shift"])
    require(ref == old["ref"], "changed reference")
    volume = state["volume"]
    require(volume == state["torch_volume"] and state["gradient"] == state["torch_gradient"], "torch")
    boundary(dict(state["boundary"], signature=state["signature"]))
    require(dict(state["boundary"], signature=state["signature"], elapsed=old["boundary"]["elapsed"])
            == old["boundary"], "boundary")
    shape = state["step"]
    check_shape(shape, ref["mm3"], False, True)
    require(shape == {k: old["step"][k] for k in shape}, "STEP regression")
    require(state["mesh"] == old["mesh"]["reported"]
            and state["mesh_slope"] == [d["slope"] for d in old["motion"]["directions"]], "mesh regression")
    a.gate("analytic_rel", abs(volume/ref["mm3"]-1), 1e-8)
    for k, solid in (("step", shape), ("occt", old["occt"])):
        a.gate(k+"_rel", abs(volume/solid["volume"]-1), 1e-8)
    a.record("mesh_rel_"+n, abs(state["mesh"]/ref["mm3"]-1))
    a.record("probes_s", state["probes_s"])
    a.counts["states"] += 1
    where = a.where
    for i, g, d, exact in zip(theta(row, list(range(15))), state["gradient"], state["directions"],
                              ref["gradient"]+[0.]*3, strict=True):
        a.where = [*where, i]
        require(d["i"] == i, "parameter order")
        a.gate("rate", abs(d["rate"]-exact), 1e-6)
        a.gate("pull", abs(g-exact), 1e-6)
        a.gate("dual", abs(g-d["rate"]), 1e-6)
        if i in (7, 8, 12, 13, 14):
            require(g == d["rate"] == 0., "pose")
        tool = i in PARAMS
        hs = steps(abs(row["gap"])) if tool else (1e-4, 1e-5)
        for j, (h, probe) in enumerate(zip(hs, d["probes"], strict=True)):
            require(probe["h"] == h, "step size")
            plus, minus = probe["values"]
            if isinstance(plus, dict) or isinstance(minus, dict):
                a.failures.append([a.where, "refused", probe])
                continue
            a.counts["signed"] += 2
            fd = (plus-minus)/(2*h)
            kind = "tool" if tool else "other"
            a.gate(f"fd_{kind}_{j}", abs(fd-g), 1e-6)
            if tool:
                central, extrapolated = area_differences(x, i, h)
                a.gate(f"extrapolated_{j}", abs(extrapolated-g), 1e-6)
                a.gate(f"extended_{j}", abs(central-g), 1e-6)
                a.record(f"rounding_{j}", abs(fd-central))
                a.counts[f"disagree_{j}"] += int((abs(fd-g) >= 1e-6) != (abs(central-g) >= 1e-6))
    a.where = where


def review(data):
    audits = {}
    for name, digest, rows in datasets():
        a = Audit()
        programs = data[name]
        require(programs["archive"] == digest, "source")
        previous = None
        for item, source in zip(programs["rows"], rows, strict=True):
            case = item["case"]
            require(case == source["case"], "case")
            r = item["result"]
            if "failure" in r:
                a.failures.append([case, r["failure"]])
                continue
            a.counts["captures"] += 1
            a.record("elapsed_s", r["elapsed"])
            a.record("peak_kib", r["peak_kib"])
            for key in ("base", "best"):
                a.where = [case["index"], case["segments"], key]
                a.check("evaluated", r[key], lambda state: review_state(a, case, state, source["result"][key]))
                if case["segments"] == "48" and "volume" in r[key] and previous:
                    require(previous["case"]["row"] == case["row"], "resolution pair")
                    first = previous["result"][key]
                    a.record("resolution_mm3", abs(first["volume"]-r[key]["volume"]))
                    a.record("resolution_grad", max(abs(x-y) for x, y in
                             zip(first["gradient"], r[key]["gradient"], strict=True)))
            previous = item
        audits[name] = a.summary()
    return audits


def collect(root):
    data = {}
    for name, digest, rows in datasets():
        raw = []
        for k, src in enumerate(rows):
            z = json.loads((root/f"{name}-{k:04}.json").read_bytes())
            meta = data.setdefault("header", z["header"])
            require(meta == z["header"] and digest == z["archive"] and src["case"] == z["case"], k)
            raw.append(dict(case=z["case"], result=z["result"]))
        data[name] = dict(archive=digest, rows=raw)
    require(len(list(root.glob("*.json"))) == 592, "row count")
    return data


def recovery(folder, meta):
    data = load(folder, "recovery")
    require(all(data[k] == meta[k] for k in ("extension", "revision", "torch")), "recovery build")
    expected = ((row, n) for row in inputs() if row["scope"] == "all" for n in RES)
    for z, (row, n) in zip(data["rows"], expected, strict=True):
        require(z["case"] == row and z["segments"] == n, row)
        x = row["x"].copy()
        x[3] = 1.4
        target = reference("all", x, row["shift"])["mm3"]
        require(abs(z["target"]/target-1) < 1e-8, "target")
        for name in ("continuous", "mesh"):
            fit = z["result"][name]
            trace = fit["history"]
            require(1 <= len(trace) <= 9 and trace[0][0] == 1.25, "initial")
            for (r, e, slope), after in zip(trace, trace[1:]):
                require(abs(e) >= 1e-9 and min(1.55, max(1.05, r-e/slope)) == after[0], "Newton")
            x[3], residual, _ = trace[-1]
            require(abs(residual) < 1e-9, "residual")
            volume = reference("all", x, row["shift"])["mm3"]
            require(abs(fit["expected"]-volume) < 1e-9, "fitted volume")
            check_shape(fit["step"], volume, False, True)
            error = abs(x[3]-1.4)
            print(name, n, row["reverse"], len(trace)-1, error, fit["step"]["volume"]-target)
            if name == "continuous":
                require(error < 1e-4, "recovery")


def timing(folder, meta):
    old, new = (load(folder, name) for name in ("time-before", "time-after"))
    require(old["cpu"] == new["cpu"] and new["study"] and not old["study"]
            and new["extension"] == meta["extension"], "timing build")
    values, changes = defaultdict(list), defaultdict(list)
    expected = (row for row in cases() if row["mask"] == 7)
    for a, b, row in zip(old["rows"], new["rows"], expected, strict=True):
        require(a["case"] == b["case"] == row and a["mesh"] == b["mesh"], "timing geometry")
        for name, times in b["ns"].items():
            require(len(times) == 7 and min(times) > 0, name)
            values[name].append(np.median(times))
            if name in a["ns"]:
                ref = a["ns"][name]
                require(len(ref) == 7 and min(ref) > 0, name)
                changes[name].append(np.median(times)/np.median(ref))
    for name, series in values.items():
        print(name, "ns", np.percentile(series, [0, 50, 95, 100]).tolist(),
              "median ratio", np.median(changes[name]) if changes[name] else None)


def screening(folder):
    data = load(folder, "cross")
    for y, row in zip(OFFSETS, data["rows"], strict=True):
        expected, _ = exact(y)
        require(row["offset"] == y and abs(row["expected"]-expected) < 1e-9, "cross input")
        require(row["occt"]["ok"], "OCCT control")
        for key in ("occt", "step"):
            solid = row[key]
            residual = max(v for e in solid["trims"] for _, v in e["support"])
            require(solid["max_mm"] == residual and solid["valid"], key)
            delta = abs(solid["volume"]/expected-1)
            require(solid["ok"] == (residual < 1e-6 and delta < 1e-8), key)
        for n in RES:
            sample = row[n]
            require(abs(abs(sample["volume"]/expected-1)-sample["rel"]) < 1e-12, n)
        bad = [e for e in row["step"]["trims"] if max(v for _, v in e["support"]) >= 1e-6]
        require(all(e["curve"] == "LINE" and [f for f, _ in e["support"]] == ["CYLINDER"]*2
                    for e in bad), "trim diagnosis")
        print("cross", y, len(bad), row["step"]["max_mm"], row["step"]["volume_rel"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("folder", type=Path)
    ap.add_argument("--collect", type=Path)
    ap.add_argument("--guards", type=Path)
    args = ap.parse_args()
    folder = args.folder
    path = folder/"runs.json.gz"
    require(load(folder, "before") == baseline(), "baseline")
    data = collect(args.collect) if args.collect else json.loads(gzip.decompress(path.read_bytes()))
    meta = data["header"]
    summary = review(data)
    if args.collect:
        path.write_bytes(gzip.compress(json.dumps(data, separators=(",", ":"), allow_nan=False).encode(),
                                       compresslevel=6, mtime=0))
        (folder/"summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False)+"\n")
    else:
        require(load(folder, "summary") == summary, "different summary")
    controls(folder, {"rows": [meta]}, args.guards, bool(args.guards and args.collect))
    recovery(folder, meta)
    timing(folder, meta)
    screening(folder)
    for name, s in summary.items():
        print(name, s["counts"], s["misses"], "errors", len(s["failures"]))
        require(not s["failures"], "see summary for failed stages")
        require(all(k.startswith(("fd_tool_", "extended_")) for k in s["misses"]), "primary miss")
        require(s["metrics"]["resolution_mm3"]["maximum"] == s["metrics"]["resolution_grad"]["maximum"] == 0,
                "resolution dependence")


if __name__ == "__main__":
    main()
