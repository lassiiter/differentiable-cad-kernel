"""Replay the slot mass studies. Run with PYTHONPATH=tests."""
from collections import Counter, defaultdict
from pathlib import Path
import sys

import numpy as np

from validate_clip_moments import native, read, require, scaled, summary


PRIOR = Path(__file__).resolve().parents[1]/"docs/results/clip-moments"


def rows(folder, name):
    return read(folder, name)["rows"]


def study(folder):
    old = rows(folder/"before", "slots135")
    new = rows(folder/"after", "slots135")
    require(old == rows(PRIOR/"after", "slots135") and len(old) == 112, "baseline")
    for i, (a, b) in enumerate(zip(old, new, strict=True)):
        require("plate_moments requires" in a["failure"], i)
        require({k: v for k, v in a.items() if k != "failure"} ==
                {k: v for k, v in b.items() if k not in ("m", "jac")}, i)
        require(scaled(b["m"], b["target"]) < 1e-8, i)
        require(scaled(b["jac"], np.array(b["rates"]).T) < 1e-8, i)
    ns = defaultdict(list)
    for group, count in (("original", 112), ("taper", 96), ("confirmation", 96)):
        data = read(folder/"after", group)
        require(len(data["rows"]) == count, group)
        measures = defaultdict(list)
        sets = Counter()
        for i, r in enumerate(data["rows"]):
            s = r["spec"]
            require(i == r["index"], i)
            sets[s["cut"], s["split"]] += 1
            if group == "original":
                require(all(r[k] == old[i][k] for k in ("spec", "target", "rates")), i)
            jac = np.array(r["rates"]).T
            require(jac.shape == (4+(group == "taper"), 4), i)
            require([a["n"] for a in r["samples"]] == [48, 128], i)
            for a in r["samples"]:
                native(a["stats"])
                ns[a["n"]].append(a["ns"])
                for key in ("fresh", "m"):
                    measures[key].append(scaled(a[key], r["target"]))
                measures["jac"].append(scaled(a["jac"], jac))
                measures["reverse"].append(scaled(a["reverse"], jac @ [-.2, .4, .3, -.6]))
            measures["fresh central"].append(scaled(r["central"], jac))
            mesh = r["mesh"]
            require(mesh["closed"] and mesh["min_cos"] > 0 and mesh["signed_mm3"] > 0., i)
            measures["triangle slope"].append(scaled(r["mesh_rate"], jac[:, 0]))
            require(r["same"], i)
            for key in ("external", "step"):
                shape = r[key]
                require(shape["solids"] == 1 and shape["valid"], i)
                measures[key].append(shape["error"])
                measures[key+" centroid"].append(shape["distance"])
            require(r["step"]["kinds"] == {"PLANE": 8 if s["cut"] else 4,
                                            "CYLINDER": 4 if s["split"] else 2}, i)
        require(len(sets) == 4 and set(sets.values()) == {count//4}, sets)
        print(group, count, "peak KiB", data["maxrss_kib"])
        for key, values in measures.items():
            summary(key, values)
            limit = {"fresh central": 1e-6, "triangle slope": .01}.get(key, 1e-8)
            require(max(values) < limit, (key, max(values)))
    for n, times in ns.items():
        print(n, "capture, value, backward ms at median and p95", np.quantile(times, [.5, .95], axis=0)/1e6)


def wall(folder):
    checks = rows(folder, "wall136")
    require(len(checks) == 56, "wall")
    results = Counter()
    for r in checks:
        if r["gap"] <= 1e-8:
            require("CadBuildError" in r["failure"] and "m" not in r, r)
            results["refused"] += 1
            continue
        s = r["spec"]
        native(r["stats"])
        x, length = s["q"]
        q = s["shift"]
        v = -10.*(np.pi*x*x+2.*length*x)
        total = 3000.+v
        expected = np.array([total, 10.*total+q*v, 7.5*total, 5.*total])
        jac = np.outer([-20.*(np.pi*x+length), -20.*x, 0., 0.], [1., 10.+q, 7.5, 5.])
        jac[3, 1] = v
        require(max(scaled(r["m"], expected), scaled(r["jac"], jac)) < 1e-8, s)
        results["verified"] += 1
    require(results == {"refused": 28, "verified": 28}, results)
    print("clearance", results)


def inertia(folder):
    ref = rows(folder, "original")+rows(folder, "confirmation")
    metrics = defaultdict(list)
    for i, (r, a, b) in enumerate(zip(ref, rows(folder, "inertia136"), rows(folder, "accuracy136"), strict=True)):
        require(r["spec"] == a["spec"] and b["index"] == i, i)
        require(scaled(a["target"][:4], r["target"]) < 1e-10, i)
        require(scaled(a["rates"][:4], r["rates"]) < 1e-10, i)
        jac = np.array(a["rates"])
        for block, n in ((jac[:4], 2), (jac, 4)):
            require(np.linalg.matrix_rank(block, tol=1e-8) == n, i)
        metrics["smallest extended singular value"].append(a["singular"][1][-1])
        require([s["n"] for s in a["samples"]] == [48, 128], i)
        for s in a["samples"]:
            metrics["inertia", s["n"]].append(scaled(s["m"], a["target"][4:]))
            metrics["rates", s["n"]].append(scaled(s["jac"], jac[4:]))
        require([s["step"] for s in b["samples"]] == [1e-10, 1e-12, 1e-14], i)
        require(scaled(a["occt"], b["samples"][0]["m"]) < 1e-8, i)
        for s in b["samples"]:
            metrics["OCCT", s["step"]].append(scaled(s["m"], a["target"][4:]))
    for k, values in metrics.items():
        summary(k, values)
        if isinstance(k, tuple):
            print("within 1e-8", int(np.sum(np.asarray(values) < 1e-8)))
    require(max(metrics["OCCT", 1e-14]) < 1e-8, "independent reference")


def regression(folder):
    for group, cases in (("after", ("integrals134", "captures", "posed135", "recover135")),
                         ("controls/after", ("extended", "endpoint", "integrals", "edges", "precise"))):
        for name in cases:
            a, b = (rows(f/group, name) for f in (folder/"previous", PRIOR))
            if name == "captures":
                for r in a+b:
                    for s in r["samples"]:
                        del s["ns"]
            require(a == b, name)
            print("unchanged", name, len(a))


if __name__ == "__main__":
    root = Path(sys.argv[1])
    study(root)
    wall(root/"after")
    inertia(root/"after")
    regression(root)
