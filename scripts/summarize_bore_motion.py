"""Count all signed edits, replacing interrupted case prefixes with full diagnostics."""

import argparse
from collections import Counter
import itertools
import json
from pathlib import Path

from check_bore_study import read, require


def summarize(directory, group):
    cases = read(directory/(group+".json"))
    failed = [r for r in cases if not r["ok"]]
    source = directory/(group+"-failures.json" if group != "reserved" else "failures.json")
    probes = read(source) if failed else []
    ordered = list(itertools.product(range(16), (False, True)))
    require([(r["id"], r["reverse"]) for r in cases] == ordered, "incomplete orders")
    passed = sum(r["replay"]["edits"] for r in cases if r["ok"])
    require(passed == 52*(len(cases)-len(failed)), "motion coverage")
    counts = Counter(valid=passed, same_layout=passed, matching=passed, total=passed)
    results = []
    for case, probe in zip(failed, probes, strict=True):
        label = case["id"], case["reverse"]
        require(all(case[k] == probe[k] for k in ("x", "id", "reverse")), label)
        edits = probe["edits"]
        expected = [(i, h*sign) for h, i, sign in itertools.product((1e-5, 5e-6), range(13), (1, -1))]
        require([(e["parameter"], e["delta"]) for e in edits] == expected, label)
        for edit in edits:
            valid = edit.get("fresh", False) and edit.get("frozen", False)
            same = all(edit.get(key, False) for key in ("signature", "faces", "corners"))
            matched = valid and same and max(edit["position_mm"], edit["normal"]) < 1e-7
            counts.update(valid=int(valid), same_layout=int(same), matching=int(matched), total=1)
        for plus, minus in zip(edits[::2], edits[1::2], strict=True):
            if all(e.get("faces") and e.get("corners") and e.get("signature") for e in (plus, minus)):
                continue
            i, delta = plus["parameter"], plus["delta"]
            row = dict(id=case["id"], reverse=case["reverse"], parameter=i, delta=delta,
                       changed=[e.get("changed_triangles") for e in (plus, minus)])
            if all(k in e for k in ("fresh_mm3", "frozen_mm3") for e in (plus, minus)):
                x = case["x"]
                exact = case["expected_gradient"]
                scale = [exact[0], *([120/16]*4)]
                for j in (7, 10):
                    scale.extend([2*x[0]*x[j], 2*x[0]*x[j], abs(exact[j])])
                row.update(native=case["24"]["gradient"][i],
                           reference=exact[i] if i < 11 else 0., scale=scale[i] if i < 11 else 1.)
                for method in ("fresh", "frozen"):
                    key = method+"_mm3"
                    row[method] = (plus[key]-minus[key])/(2*delta)
                    row[method+"_vs_native"] = abs((row[method]-row["native"])/row["scale"])
                    row[method+"_vs_reference"] = abs((row[method]-row["reference"])/row["scale"])
            results.append(row)
    return dict(group=group, complete=len(cases)-len(failed), orders=len(cases),
                signed_edits=dict(counts), changed_stencils=results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("directory", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--group", choices=("reserved", "confirmation", "audit", "verification"), default="audit")
    args = parser.parse_args()
    result = summarize(args.directory, args.group)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    print(result["complete"], "complete orders", result["signed_edits"])
