"""Verify the local-output experiments, including refusals and unaligned probes."""
import argparse
from collections import Counter, defaultdict
import json
import math
from pathlib import Path
from statistics import median

from validate_mesh_precision import read, require, rows, step_reference, usable

PRIOR = Path(__file__).resolve().parents[1]/"docs/results/mesh-precision/after"


def rate_error(actual, reference):
    return abs(actual-reference)/max(1., abs(reference))


def check_outputs(root):
    folder = root/"after"
    for name in ("screen","roof","stl"):
        require(rows(folder, name) == rows(PRIOR, name), name)
    for name in ("frames","motion","sweep"):
        require(rows(folder, name) == rows(root/"trial", name), name)
    baseline = rows(PRIOR, "screen")[::2]
    fixtures = rows(folder, "frames")
    return check_frames(fixtures, baseline)


def check_frames(fixtures, baseline):
    require(len(fixtures) == 414 and len(baseline) == 366, "frames")
    metrics = defaultdict(list)
    for i, r in enumerate(fixtures):
        case = r["case"]
        if i < len(baseline):
            require(case == baseline[i]["case"], i)
        else:
            require(case["group"] == "rotated" and len(case["spec"]["angles"]) == 3, i)
        require(i == r["index"] and "error" not in r and usable(r["mesh"]), i)
        require(all(r[k] for k in ("same","metadata","identity","world")) and r["replay"] == [True,True], i)
        for k in ("pos_error", "normal_error"):
            metrics[k].append(r[k])
        require([s["key"] for s in r["rates"]] == ["v","n","plain"], i)
        for s in r["rates"]:
            metrics["transport"].append(max(rate_error(x,y) for x,y in zip(s["grad"], s["reference"], strict=True)))
        if "spec" not in case:
            continue
        spec = case["spec"]
        metrics["translation"].append(r["translation"])
        require(r["seeding"]["local_probe_steps"] == r["seeding"]["full_fallback_params"] == 0, i)
        if spec["gap"] > 0.:
            require(r["side"] == 4 and min(r["gap"]) > 0., i)
            metrics["clearance"].append(max(abs(g/spec["gap"]-1.) for g in r["gap"]))
        volume, center = step_reference(case)
        if "angles" in spec:
            center = [sum(a*b for a,b in zip(center,col)) for col in zip(*r["axes"])]
        for key in ("direct","retained"):
            s = r[key]
            require(s["valid"] and s["solids"] == 1, (i,key))
            metrics["volume"].append(abs(s["volume"]/volume-1))
            metrics["center"].append(math.dist(s["center"],center))
    for key, size, limit in (("pos_error",414,3.e-6),("normal_error",414,1.e-7),
                             ("transport",1242,1.e-7),("translation",366,1.e-7),
                             ("clearance",286,1.e-6),("volume",732,1.e-6),("center",732,1.e-5)):
        v = sorted(metrics[key])
        print(key,len(v),"median p95 max",median(v),v[int(.95*len(v))],max(v))
        require(len(v) == size and max(v) < limit, key)
    return {r["index"]: r["case"] for r in fixtures if "spec" in r["case"]}


def motion(folder, cases, sweep, *, restored=False):
    name = "sweep" if sweep else "motion"
    data = rows(folder, name)
    require([r["index"] for r in data] == list(cases), name)
    cross, ends, outcomes, errors = Counter(), Counter(), defaultdict(Counter), defaultdict(list)
    for r in data:
        i = r["index"]
        case = cases[i]
        spec = case["spec"]
        cross[r["cross"]] += 1
        require(max(r["analytic"]) < 1e-7, i)
        if sweep:
            factors = (.02,.005,.00125,.0003125) if spec["gap"] < 0. else (.25,.5,.75)
            plan = [(1,abs(spec["gap"])*z) for z in factors]
            if case["group"] == "junction":
                plan.extend((3,x) for x in (5.e-6,2.5e-6,1.25e-6))
        else:
            shift = 1.e-4*spec.get("scale", 1.)
            plan = [(3,.001),(6,.001),(7,shift),(2,shift),(1,abs(spec["gap"])/8.)]
        for (j,step), e in zip(plan, r["edits"], strict=True):
            require((j,step) == (e["j"],e["step"]) and e["forward"] < 1e-7, (i,j))
            require([q["sign"] for q in e["ends"]] == [-1.,1.], i)
            for q in e["ends"]:
                require(q["valid"] and q["fresh32"] and q["actual"]*q["sign"] > 0, i)
                ends["built"] += 1
                if not q["layout"]:
                    require(case["group"] == "junction", i)
                    ends["layout"] += 1
                if not q["signature"]:
                    ends["signature"] += 1
                if "frozen_error" in q:
                    require(not sweep and (case["group"],j) in (("junction",3),("through",1)), i)
                    ends["refused"] += 1
                else:
                    require(q["frozen32"], i)
                    if q["layout"]:
                        require(q["difference"] < 1e-8, i)
            for key in ("fresh","frozen","fresh32","frozen32"):
                expected = all(q["layout"] if key.startswith("fresh") else "frozen_error" not in q for q in e["ends"])
                require((key in e) == expected, (i,j,key))
                if not expected:
                    outcomes[key]["missing"] += 1
                    continue
                err = max(e[key])
                outcomes[key]["pass" if err < 1e-6 else "miss"] += 1
                errors[key, j, case["group"]=="through", step if j==3 else None].append(err)
                if not key.endswith("32") and j != 1:
                    require(err < 1e-6, (i,j,err))
                if sweep and j == 1 and spec["gap"] > 0 and step >= spec["gap"]/2 and not key.endswith("32"):
                    require(err < 1e-6, (i,j,err))
    expected_cross = {"TopologyChangedError":366} if restored else {"TopologyChangedError":336,"CadBuildError":30}
    require(cross == expected_cross, cross)
    expected = (2536,38,0,0) if sweep else (3660,30,12,40)
    print(name, cross, ends)
    require(tuple(ends[k] for k in ("built","layout","signature","refused")) == expected, ends)
    for k, (passed,missing) in zip(("fresh","frozen","fresh32","frozen32"),
            ((1046,38),(1084,0),(0,38),(0,0)) if sweep else ((1720,18),(1720,26),(2,18),(2,26))):
        print(name,k,outcomes[k])
        require((outcomes[k]["pass"],outcomes[k]["missing"]) == (passed,missing), k)
    for k,v in errors.items():
        print(name,k,len(v),"median max",median(v),max(v))


def stencil(folder, cases):
    data = rows(folder, "stencil")
    require([r["index"] for r in data] == list(range(142,222)), "through")
    errors = []
    for r in data:
        i = r["index"]
        require(r["step"] == .02*abs(cases[i]["spec"]["gap"]), i)
        require([q["mode"] for q in r["checks"]] == ["fresh","frozen"], i)
        for q in r["checks"]:
            require(abs(q["widths"][1]/q["widths"][0]-2.) < 1e-5, i)
            peak = max(rate_error(x,y) for x,y in zip(q["fd"], q["reference"], strict=True))
            require(abs(peak-q["worst"]) < 1e-14, i)
            errors.append(max(peak, *(rate_error(q[k+"_weighted"],q[k+"_rate"]) for k in ("n","v"))))
    print("four point",len(errors),"median max",median(errors),max(errors))
    require(max(errors) < 1e-6, "through differences")


def timing(root):
    data = [json.loads(read(root/(k+"Time.json")))["rows"] for k in ("before","after","local")]
    indices = {r["index"] for r in rows(PRIOR,"screen")[::2]
               if r["plain"] is True and (r["index"]<142 or r["index"]>=318)}
    require(len(indices) == 146, "timing inputs")
    expected = {(i,k) for i in indices for k in range(10)}
    for block in zip(*data, strict=True):
        pairs = {(r["index"],r["iteration"]) for r in block}
        require(len(pairs)==1 and {r["order"] for r in block}=={0,1,2}, block)
        expected.remove(pairs.pop())
    require(not expected, "timing coverage")
    for group in (True,False):
        for k in ("fresh","reused","pull","velocity"):
            x = [sorted(r[k] for r in side if r["iteration"] and (r["index"]>=318)==group) for side in data]
            print("ordinary" if group else "enclosed",k,len(x[0]),"median and p95",*[(median(v),v[int(.95*len(v))]) for v in x])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    args = parser.parse_args()
    cases = check_outputs(args.root)
    for sweep in (False,True):
        motion(args.root/"after",cases,sweep)
    stencil(args.root/"after",cases)
    timing(args.root)
