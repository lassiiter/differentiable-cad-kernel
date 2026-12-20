"""Recheck the single-precision output boundary from saved development measurements."""
import argparse
from collections import Counter
import gzip
import json
import math
from pathlib import Path
from statistics import median


def read(path):
    if path.exists():
        return path.read_text()
    return gzip.decompress(path.with_suffix(path.suffix+".gz").read_bytes()).decode()


def rows(folder, name):
    return json.loads(read(folder/(name+".json")))["rows"]


def require(test, detail):
    if not test:
        raise AssertionError(detail)


def usable(mesh):
    return (mesh["closed"] and mesh["signed_mm3"] > 0 and mesh["min_area_mm2"] > 0 and
            mesh["min_cos"] > 0 and mesh["disagree"] == 0)


def step_reference(case):
    """Integrate the half disk, adding back any circular segment beyond the stock."""
    s = case["spec"]
    k = s.get("scale", 1.)
    w, h, r = 12.*k, 10.*k, 1.7*k
    x, y = w-r-s["gap"], 5.*k+s.get("shift", 0.)
    d = w-x
    a = math.radians(s["angle"])
    area, first = math.pi*r*r/2, 2*r**3/3
    span = math.sqrt(max(0., (r-d)*(r+d)))
    area -= r*r*math.atan2(span, d)-d*span
    net = w*h-area
    u = (w*w*h/2-x*area+first*math.sin(a)+2*span**3/3)/net + case["placement"]
    v = (w*h*h/2-y*area-first*math.cos(a))/net
    z = h/2
    angle = math.radians(37.)
    c, b = math.cos(angle), math.sin(angle)
    return net*h, [(u,v,z), (-v,u,z), (z,v,-u), (c*u-b*v,b*u+c*v,z)][s.get("axis", 0)]


def screen(root):
    before, after = (rows(root/k, "screen") for k in ("before", "after"))
    prior = Path(__file__).resolve().parents[1]/"docs/results/thin-stock/after"
    thin, through = rows(prior, "thin"), rows(prior, "near")
    require(len(before) == len(after) == 732, "sample count")
    counts, valid_ids, volumes, centers = Counter(), set(), [], []
    for j, (a, b) in enumerate(zip(before, after, strict=True)):
        i, dtype = j//2, ("torch.float64", "torch.float32")[j%2]
        case = b["case"]
        require(a["index"] == b["index"] == i and a["dtype"] == b["dtype"] == dtype, j)
        require(case == a["case"] == after[2*i]["case"], i)
        group = case["group"]
        if i < 142:
            old = thin[i]
            require(case == dict(group=old["group"], spec=old["spec"], placement=old["placement"]), i)
        elif i < 222:
            require(group == "through" and case["spec"] == through[i-142]["spec"], i)
        elif i < 318:
            require(group == "axis" and case["spec"]["axis"] == (i-222)//24, i)
        else:
            require(group == ("box", "cylinder")[i%2], i)
        if "failure" in b:
            require(a == b and i in (108, 109) and j%2 == 1 and "CadBuildError" in b["failure"], j)
            counts[dtype, "input refusal"] += 1
            continue
        for key in ("base", "rounded", "vertices", "faces", "normals", "flat", "inverted", "replay"):
            require(a[key] == b[key], (j, key))
        require(usable(b["base"]) and b["replay"] < 1e-8, j)
        if i < 318 and j%2 == 0:
            vol, center = step_reference(case)
            for key in ("step", "direct"):
                s = b[key]
                require(a[key] == s and s["valid"] and s["solids"] == 1, j)
                volumes.append(abs(s["volume"]/vol-1))
                centers.append(math.dist(s["center"], center))
        unsafe = bool(b["flat"] or b["inverted"])
        require(usable(b["rounded"]) == (not unsafe), j)
        outcome = "collapse" if b["flat"] else "inversion" if b["inverted"] else "usable"
        counts[dtype, outcome] += 1
        for key in ("plain", "normal", "retained", "frozen", "stl"):
            if key != "frozen":
                require(a[key] is True, (j, key))
            if unsafe:
                require(b[key].startswith("CadBuildError('float32") and "triangle" in b[key], (j,key))
            else:
                require(b[key] is True, (j, key))
        if unsafe:
            require(b["untouched"], j)
            continue
        require(usable(b["frozen_mesh"]) and b["stl_norm_error"] < 1e-6, j)
        require(b["normals_match"] and b["grad"] == a["grad"] == 0., j)
        require(b.get("gap", 1.) > 0. and b["max_fresh"] < 1e-8, j)
        if j%2 == 0:
            valid_ids.add(i)
    print("screen", counts)
    for dtype, values in (("torch.float64", [278,80,8,0]), ("torch.float32", [282,74,8,2])):
        require([counts[dtype,k] for k in ("usable","collapse","inversion","input refusal")] == values, dtype)
    print("STEP count and worst relative volume and centroid errors", len(volumes), max(volumes), max(centers))
    require(len(volumes) == 636 and max(volumes) < 1e-6 and max(centers) < 1e-5, "STEP")
    print("fresh and replay differ", sum(b.get("same_fresh") is False for b in after),
          "maximum", max(b.get("max_fresh", 0.) for b in after))
    require(len(valid_ids & set(range(142))) == 98 and set(range(142,222)) <= valid_ids and
            set(range(318,366)) <= valid_ids, "controls")
    return valid_ids


def display(root, valid_ids):
    legacy = read(root/"initial.txt").splitlines()
    current = read(root/"display.txt").splitlines()
    require(len(legacy) == len(current) == 318, "display coverage")
    missed = []
    for i, (a, b) in enumerate(zip(legacy, current, strict=True)):
        fields = b.split()
        require(int(fields[0]) == i and fields[4:] == a.split()[4:], i)
        flat, wrong, repeated, unmatched = map(int, fields[4:8])
        require(not (repeated or unmatched) and (i in valid_ids) == (flat == wrong == 0), i)
        require(fields[1:4] == [str(i in valid_ids).lower()]*3, i)
        if a != b:
            require(flat == 0 and wrong == 2 and a.split()[1:4] == ["true"]*3, i)
            missed.append(i)
    print("display", len(valid_ids & set(range(318))), "usable, first trial misses", missed)
    require(len(missed) == 8 and read(root/"display.log").replace("vcad: float32", "SolidGrad: float32").count("SolidGrad: float32") == 88, "display warnings")


def roofs(root):
    a, b = (rows(root/k, "roof") for k in ("before", "after"))
    counts = Counter()
    require(len(a) == len(b) == 28, "widths")
    for x,y in zip(a, b, strict=True):
        for key in ("width", "circle", "segments"):
            require(x[key] == y[key], key)
        require(len(y["trials"]) == 2, y)
        for old,r in zip(x["trials"], y["trials"], strict=True):
            require(old["returned"] and usable(r["base"]), r)
            require(all(old[k] == r[k] for k in ("base","rounded","flat","flips")), r)
            good = usable(r["rounded"])
            require(good == (r["flat"] == r["flips"] == 0), r)
            require(r.get("returned") if good else "CadBuildError" in r["error"], r)
            counts[y["circle"], good] += 1
    print("roof circle and usable", counts)
    require(counts == {(True,False):28,(False,False):6,(False,True):22}, counts)


def stl(root, valid_ids):
    before, after = (rows(root/k, "stl") for k in ("before", "after"))
    require(len(before) == len(after) == 366, "STL cases")
    for i, (a,b) in enumerate(zip(before, after, strict=True)):
        require(a["index"] == b["index"] == i and a["closed"] and a["winding"], i)
        if i in valid_ids:
            require(a == b and b["area"] > 0. and b["volume"] > 0. and b["triangles"] == b["expected"], i)
        else:
            require("CadBuildError" in b["error"], i)
    print("STL unchanged", len(valid_ids), "old flat", sum(r["area"] == 0. for r in before))


def local(root, valid_ids):
    data = rows(root/"after", "local")
    expected = set(range(142)) | set(range(222,318))
    require(len(data) == len(expected) and {r["index"] for r in data} == expected, "frames")
    for r in data:
        require((r["index"] in valid_ids) == usable(r["global"]["mesh"]), r["index"])
    for name, good, close in (("global",150,0),("bounds",212,0),("shift",238,214),("local",238,238)):
        q = [r[name] for r in data]
        count = sum(usable(s["mesh"]) and s["lower"] > 0 for s in q)
        precise = sum(s["relative"] < 1e-6 for s in q)
        print(name, count, "positive and oriented,", precise, "within relative tolerance, worst gap and position",
              max(s["relative"] for s in q), max(s["position"] for s in q))
        require((count, precise) == (good, close), name)



def timing(root, ids):
    cases = {i for i in ids if i < 142 or i >= 318}
    before, after = (rows(root/k, "timing") for k in ("before", "after"))
    expected = {(i,k) for i in cases for k in range(10)}
    for a,b in zip(before, after, strict=True):
        require((a["index"], a["iteration"]) == (b["index"], b["iteration"]) and a["order"] != b["order"], a)
        expected.remove((a["index"], a["iteration"]))
    require(not expected and len(cases) == 146, "timing")
    for ordinary in (True, False):
        for key in ("fresh","reused","pull","stl"):
            values = [[r[key] for r in rows_ if r["iteration"] and (r["index"] >= 318) == ordinary]
                      for rows_ in (before,after)]
            print("ordinary" if ordinary else "enclosed", key, len(values[0]),
                  "median and p95 ms", *[(median(v),sorted(v)[int(len(v)*.95)]) for v in values])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--skip-timing", action="store_true")
    args = parser.parse_args()
    ids = screen(args.root)
    display(args.root, ids)
    roofs(args.root)
    stl(args.root, ids)
    local(args.root, ids)
    if not args.skip_timing:
        timing(args.root, ids)
