"""Replay through-intersection integrals on saved JSON. Run with PYTHONPATH=tests."""
from collections import Counter, defaultdict
from pathlib import Path
import sys

import numpy as np

from validate_lower_arcs import moments, read, require


PRIOR = Path(__file__).resolve().parents[1]/"docs/results/clip-clearance"


def scaled(actual, expected):
    a, b = np.asarray(actual), np.asarray(expected)
    require(a.shape == b.shape and np.isfinite(a).all() and np.isfinite(b).all(), (a, b))
    return np.max(abs(a-b)/np.maximum(1., abs(b)))


def summary(name, values):
    print(name, len(values), "median, p95, max", *np.quantile(values, [.5, .95, 1.]))


def native(s):
    require(s["local_probe_steps"] == s["full_fallback_params"] == 0, s)


def check(root):
    def rows(folder, name):
        return read(folder, name)["rows"]

    old = rows(root/"before", "integrals134")
    new = rows(root/"after", "integrals134")
    data = read(root/"after", "captures")
    require(old == rows(PRIOR/"verified", "integrals134"), "baseline")
    require(Counter(r["group"] for r in old) == {"contact": 168, "stations134": 1120}, len(old))
    metrics, ns, differences = defaultdict(list), defaultdict(list), defaultdict(list)
    for i, (a, b, c, ref) in enumerate(zip(old, new, data["rows"], rows(root, "expected"), strict=True)):
        require("plate_moments requires" in a["failure"], i)
        require({k: v for k, v in a.items() if k != "failure"} ==
                {k: v for k, v in b.items() if k not in ("moments", "jacobian")}, i)
        for k in ("group", "index"):
            require(a[k] == c[k] == ref[k], i)
        exact = a["group"] == "contact"
        y = np.array(ref["value"])
        jac = np.array(ref["rates"])[::2]
        metrics["sided limits"].append(scaled(jac, ref["rates"][1::2]))
        metrics["previous values"].append(scaled(a["target"]*np.array([1., *a["center"]]), y))
        metrics["previous volume rates"].append(scaled(a["rate"], jac[:, 0]))
        metrics["autograd"].append(scaled(b["jacobian"], jac.T))
        metrics["moments"].append(scaled(b["moments"], y))
        require([s["n"] for s in c["samples"]] == [48, 128], i)
        for s in c["samples"]:
            native(s["stats"])
            metrics["fresh"].append(scaled(s["fresh"], y))
            metrics["retained"].append(scaled(s["m"], y))
            metrics["retained jacobian"].append(scaled(s["jac"], jac))
            metrics["reverse"].append(scaled(s["grad"], jac @ [.3, -.5, .2, .7]))
            ns[s["n"]].append(s["ns"])
            if exact:
                require("arc endpoint contact" in s["vertex"], i)
        if exact:
            require(len(c["sides"]) == 8, i)
            for j, (probe, value) in enumerate(zip(c["sides"], ref["finite"], strict=True)):
                step = (2e-7, 2e-8)[j % 2]*a["spec"]["k"]*(-1 if j % 4 < 2 else 1)
                require(probe["j"] == j//4 and probe["step"] == step, i)
                metrics["fresh contact edits"].append(scaled(probe["m"], value))
                slope = (np.array(probe["m"])-b["moments"])/step
                label = "endpoint" if a["spec"]["depth"] else "tangent"
                differences[label, j % 2].append(scaled(slope, jac[j//4]))
    for key, values in metrics.items():
        summary(key, values)
        require(max(values) < 1e-8, key)
    for key, values in differences.items():
        summary(("finite secants", key), values)
    for n, values in ns.items():
        print(n, "capture, retained value, backward in ms, median and p95",
              np.quantile(values, [.5, .95], axis=0)/1e6)
    print("Peak process KiB", data["maxrss_kib"])

    posed = rows(root/"after", "posed135")
    require(len(posed) == 96, len(posed))
    errors = defaultdict(list)
    for i, r in enumerate(posed):
        require(r["index"] == i and len(r["theta"]) == 8 and r["same"], i)
        native(r["stats"])
        for k in ("m", "fine"):
            errors[k].append(scaled(r[k], r["expected"]))
        for k in ("jac", "fd"):
            errors[k].append(scaled(r[k], np.array(r["rates"]).T))
        step = r["step"]
        require(step["valid"] and step["solids"] == 1 and step["kinds"] == {"CYLINDER": 2, "PLANE": 4}, i)
        errors["step"].append(step["error"])
        errors["centroid"].append(r["centroid"])
    for key, values in errors.items():
        summary("posed "+key, values)
        if key != "fd":
            require(max(values) < 1e-8, key)

    fits = rows(root/"after", "recover135")
    require(len(fits) == 144 and Counter(r["side"] for r in fits) == {-1: 72, 1: 72}, len(fits))
    for i, r in enumerate(fits):
        s = r["spec"]
        initial = np.array([1.7, 10.3])*s["k"]+[0., s["depth"]]
        require(scaled(r["steps"][0]["t"], initial) < 1e-14, i)
        require(scaled(r["truth"], initial+r["side"]*s["k"]*np.array([.012, .02])) < 1e-14, i)
        target = np.array(r["target"])
        require(r["fit"] == r["steps"][-1]["t"] and len(r["steps"]) <= 10, i)
        require(scaled(r["steps"][-1]["y"], [target[0], target[1]/target[0]]) < 1e-10, i)
        step = r["step"]
        require(r["same"] and step["valid"] and step["solids"] == 1, i)
        require(r["centroid"] < 1e-8 and step["error"] < 1e-8, i)
    offsets = [np.linalg.norm(np.subtract(r["fit"], r["truth"])) for r in fits]
    require(max(offsets) < 1e-8, "recovery")
    summary("parameter error in mm", offsets)
    summary("fit STEP relative volume", [r["step"]["error"] for r in fits])
    summary("fit STEP centroid in mm", [r["centroid"] for r in fits])
    print("evaluations per fit", Counter(len(r["steps"]) for r in fits))

    previous = PRIOR/"verified-controls/after"
    moments(root/"controls", previous=previous, expected=188)
    for key in ("extended", "endpoint", "integrals", "edges", "precise"):
        require(rows(root/"controls/after", key) == rows(previous, key), key)
    slots = rows(root/"after", "slots135")
    require(len(slots) == 112 and sum(r["spec"]["cut"] for r in slots) == 56, len(slots))
    for r in slots:
        native(r["stats"])
        require("plate_moments requires" in r["failure"] and "m" not in r, r)
    print("Unsupported slot integrals", len(slots))


if __name__ == "__main__":
    check(Path(sys.argv[1]))
