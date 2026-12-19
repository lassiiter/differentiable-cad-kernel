"""Paired diagnostics for the frozen joined-bore evaluation.

Apply only to the archived outputs. Compare geometry and physical volume
rates, not mixed losses whose slot weights change with ordering.
"""

import argparse
from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path

import numpy as np

from check_bore_study import require


def describe(xs):
    return dict(n=len(xs), median=float(np.median(xs)), p95=float(np.percentile(xs, 95)),
                max=float(max(xs)))


def diagnose(data):
    rows = data["rows"]
    require(data["header"]["reserved"] and len(rows) == 128, "reserved archive")
    by_case = {}
    for z in rows:
        case = z["case"]
        row = case["row"]
        key = row["id"], case["segments"], row["reverse"]
        require(key not in by_case, key)
        by_case[key] = z
    comparison = defaultdict(list)
    failure = Counter()
    unpaired = []
    misses = Counter()
    spans = defaultdict(list)
    worst = {}
    for order in (False, True):
        label = "reversed" if order else "original"
        for i in range(32):
            for n in ("24", "48"):
                record = by_case[i, n, order]
                row = record["case"]["row"]
                result = record["result"]
                for name in ("base", "best"):
                    state = result.get(name, {})
                    directions = state.get("motion", {}).get("directions", [])
                    for d, slope in zip(directions, state.get("ref", {}).get("gradient", [])+[0.]*3):
                        if abs(d["slope"]-slope) >= .01*max(1., abs(slope)):
                            failure[f"{label}/{row['scope']}/{n}/{d['i']}"] += 1
                        if "reference" not in d:
                            continue
                        for j, (p, ref) in enumerate(zip(d["probes"], d["reference"])):
                            if "error_abs" not in p:
                                continue
                            e = max(p["error_abs"])
                            ordinary = max(ref["ordinary"])
                            if (e >= 1e-6) != (ordinary >= 1e-6):
                                misses["different"] += 1
                            if e >= 1e-6:
                                misses[f"{label}/{j}"] += 1
                                spans[f"{label}/{j}"].append(abs(row["gap"]))
                            if e > worst.get("error", -1):
                                worst = dict(error=e, independent=ordinary, extended=max(ref["extended"]),
                                             case=i, reverse=order, state=name, gap=row["gap"],
                                             segments=n, parameter=d["i"], step=p["h"])
    # Remap physical parameter indices, including a possible absent fillet.
    remap = dict(zip((4, 5, 6, 9, 10, 11), (9, 10, 11, 4, 5, 6)))
    for i in range(32):
        for n in ("24", "48"):
            left, right = (by_case[i, n, order] for order in (False, True))
            x, y = (z["case"]["row"] for z in (left, right))
            require(all(x[k] == y[k] for k in ("scope", "shift", "gap")), i)
            require(all(v == y["x"][remap.get(k, k)] for k, v in enumerate(x["x"])), i)
            for name in ("base", "best"):
                try:
                    a, b = (z["result"][name] for z in (left, right))
                    other = {d["i"]: d["slope"] for d in b["motion"]["directions"]}
                    rates = [abs(d["slope"]-other[remap.get(d["i"], d["i"])])
                             for d in a["motion"]["directions"]]
                    require(len(rates) == len(other) == 15-(x["scope"] == "plain"), i)
                    metrics = dict(height_mm=abs(a["x"][2]-b["x"][2]),
                                   step_mm3=abs(a["step"]["volume"]-b["step"]["volume"]),
                                   centroid_mm=np.linalg.norm(np.subtract(a["step"]["center"], b["step"]["center"])),
                                   mesh_mm3=abs(a["mesh"]["volume"]-b["mesh"]["volume"]))
                    for k, v in metrics.items():
                        comparison[k].append(v)
                    comparison["slope"].extend(rates)
                except (KeyError, ValueError) as exc:
                    unpaired.append([i, n, name, repr(exc)])
    return dict(paired={k: describe(v) for k, v in comparison.items()}, unpaired=unpaired,
                slope_misses=dict(failure), ordinary_misses=dict(misses), worst=worst,
                overlap_mm={k: [min(v), max(v)] for k, v in spans.items()})


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    args = parser.parse_args()
    data = json.loads(gzip.decompress((args.folder/"runs.json.gz").read_bytes()))
    print(json.dumps(diagnose(data), indent=2, allow_nan=False))
