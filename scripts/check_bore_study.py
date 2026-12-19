"""Check coverage and outcomes of the two-bore study, including negative controls."""

import argparse
from collections import Counter
import itertools
import json
from pathlib import Path


def read(path):
    return json.loads(path.read_text())["rows"]


def require(condition, context):
    if not condition:
        raise ValueError(context)


def check(folder):
    baseline = Path(__file__).resolve().parents[1]/"docs/results/mixed-openings/paired.json"
    published = read(folder/"paired.json")
    require(len(published) == 18, "incomplete paired controls")
    for old, new in zip(read(baseline), published, strict=True):
        label = old["stock"], old["tools"]
        if label == ("raised", "C"):
            # The default two height segments add one 384-station row
            # on the curved wall as well as on the flat control.
            for level in ("24", "48"):
                a, b = old[level], new[level]
                require(b["vertices"] == a["vertices"]+384 and b["triangles"] == a["triangles"]+768,
                        (label, level, "wall subdivision"))
                for field in ("gradient", "gradient_rel"):
                    require(max(abs(u-v) for u, v in zip(a[field], b[field], strict=True)) < 1e-9,
                            (label, level, field))
                require(abs(a["mesh_rel"]-b["mesh_rel"]) < 1e-12, (label, level, "volume"))
                a.update({k: b[k] for k in ("vertices", "triangles", "gradient", "gradient_rel", "mesh_rel")})
        if label not in (("flat", "CC"), ("raised", "CC")):
            require(new == old, f"control changed at {label}")
            continue
        require((new["stock"], new["tools"]) == label, f"missing {label}")
        for k in ("step", "edit"):
            a = new[k]
            require(a["valid"] and a["solids"] == 1 and a["volume_rel"] < 1e-6, (label, k))
        for k in ("24", "48"):
            require(new[k]["closed"] and not new[k]["disagree"], (label, k))
        require(max(new["48"]["gradient_rel"]+[new["48"]["mesh_rel"]]) < .01, label)
    print("18 published controls passed")

    native = read(folder/"native.json")
    for group, n in (("dev", 3), ("reserved", 16)):
        rows = read(folder/(group+".json"))
        expected = list(itertools.product(range(n), (False, True)))
        require([(r["id"], r["reverse"]) for r in rows] == expected, group)
        require(all(r["ok"] and r["disk"] == "both" for r in rows), group)
        mesh = [r for r in native if r["group"] == group]
        require([r["index"] for r in mesh] == list(range(2*n)) and all(r["ok"] for r in mesh),
                f"{group} native checks")
        print(group, len(rows), "ordered evaluations passed")

    flat = read(folder/"flat.json")
    require([(r["reverse_order"], r["height_segments"], r["lift_mm"]) for r in flat]
            == list(itertools.product((False, True), (1, 2, 4), (-1e-5, 1e-5))), "flat coverage")
    require(all(r["tools"] == "CC" and r["ok"] for r in flat), "flat correspondence")
    print(len(flat), "zero-lift cases passed")

    spacing = read(folder/"spacing.json")
    negative = {"shallow", "overlap", "touch", "submargin"}
    positive = {"control", "near", "thin", "medium", "wide", "vertical", "diagonal"}
    require(Counter((r["name"], r["reverse"]) for r in spacing)
            == Counter(itertools.product(positive | negative, (False, True))), "spacing coverage")
    for r in spacing:
        if r["name"] in negative:
            require(all("uncertified" in r.get(k, "") for k in ("step_error", "build_error")), r["name"])
        else:
            require(r["step"]["ok"], r["name"])
            require(r.get("valid") or "orientation" in r.get("build_error", ""), r["name"])
        if r["name"] == "control":
            for kind in ("positions", "normals"):
                require(r["replay"]["local_"+kind] == "returned"
                        and "uncertified" in r["replay"]["crossing_"+kind], kind)
    print("spacing outcomes", Counter("valid" if r.get("valid") else
          "capture refused" if r.get("step") else "build refused" for r in spacing))

    angles = read(folder/"angles.json")
    require([(r["gap_mm"], r["angle_deg"], r["reverse"]) for r in angles]
            == list(itertools.product((.1, .5, 1.25), range(0, 91, 15), (False, True))), "angle coverage")
    for r in angles:
        require((r["solid"] and r["mesh"]) or (r["box_gap_mm"] <= 1e-5 and r["refused"]),
                (r["gap_mm"], r["angle_deg"], r["reverse"]))
    print("angle outcomes", Counter((r["solid"], r["mesh"], r["refused"]) for r in angles))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    check(parser.parse_args().folder)
