"""Audit the joined-bore evidence, including the stock mismatch and fresh failures."""

import argparse
from collections import Counter
from itertools import product
import json
from math import pi
from pathlib import Path
from statistics import median

from check_bore_study import require
from validate_joined_bores import programs
from validate_joined_motion import PARAMS, reference, steps


def headers(folder, key):
    data = json.loads((folder/(key+".json")).read_bytes())
    require(len(data["sha256"]) == 64 and len(data["revision"]) == 40, key)
    if key in ("motion", "fresh", "layout"):
        require(data["mantissa"] >= 63, key)
    return data


def records(data, subset=False, generate=programs):
    expected = (q for q in generate() if not subset or q["gap"] < 0)
    for r, case in zip(data["rows"], expected, strict=True):
        require(all(r[k] == v for k, v in case.items()), case)
        yield r


def check_shape(s, expected, wrong, detail):
    delta = abs(s["volume"]/expected-1.)
    require(s["valid"] and s["ok"] != wrong and abs(delta-s["volume_rel"]) < 1e-12, s["volume"])
    if wrong:
        # End-point selection rounded a 12 mm edge instead of the intended 8 mm edge.
        expected -= (12.-8.)*(1.-pi/4)*1.25**2
    require(abs(s["volume"]/expected-1.) < 1e-8 and s["matches"] == [1, 1], s["volume"])
    require(wrong or s["center_mm"] < 1e-6, s["center_mm"])
    require(max(s["endpoint_mm"], s["arc_mm"]) < 1e-6, s["arc_mm"])
    if detail:
        require(max(s["support_mm"], s["angle_rad"]) < 1e-6, s["angle_rad"])
    require(Counter(e["curve"] for e in s["trims"]) == s["curves"], "curves")
    residual = max(v for e in s["trims"] for _, v in e["support"])
    require(residual == s["max_mm"] and residual < 1e-6, residual)


def static(data, key, generate=programs):
    study = key not in ("guard", "before")
    detail = key == "static"
    require(data["study"] == study, key)
    cuts = []
    for r in records(data, generate=generate):
        g, q = r["gap"], r["native"]
        wrong = key == "first" and r["scope"] == "one" and g < 0
        require(r["ok"] != wrong and "error" not in r and q["us"] > 0, r["id"])
        require(q["refusal"] is None if g > 0 else "uncertified" in q["refusal"], r["id"])
        require(q["built"] == (study and g < 0), r["id"])
        if not q["built"]:
            continue
        cuts.append(r)
        k = dict(plain=0, one=1, vertical=4, all=12)[r["scope"]]
        t = q["shell"]
        require(r["boundary"] and t["paired"] and t["inner"] == [1, 1] and t["shells"] == 1
                and t["vertices"]+t["faces"] == t["edges"]+2 and t["half_edges"] == 2*t["edges"]
                and t["faces"] == 8+k+8*(k == 12), r["id"])
        if key != "first":
            require(not t["independent"] and t["reversed"] == 2, r["id"])
        expected = reference(r["scope"], r["x"], r["shift"])["mm3"]
        require(abs(r["expected"]-expected) < 1e-10 and q["step_error"] is None, r["id"])
        check_shape(r["occt"], expected, False, detail)
        check_shape(r["step"], expected, wrong, detail)
        require(r["step"]["curves"] == dict(LINE=14+k, CIRCLE=4+2*k), r["id"])
        for n in ("24", "48"):
            m = q[n]
            require(m["ok"] and m["open"] == m["overused"] == 0 and abs(m["volume"]/expected-1) < .01, m)
            if key != "first":
                require(m["unmatched"] == 0 and m["triangles"] == 2*m["unique"], m)
            if detail:
                require(m["by_face_cos"] > 0, m)
    print(key, len(data["rows"]), len(cuts), "failed", sum(not r["ok"] for r in data["rows"]))
    if detail:
        for tag in ("occt", "step"):
            print(tag, {k: max(r[tag][k] for r in cuts) for k in (
                "volume_rel", "max_mm", "center_mm", "endpoint_mm", "arc_mm", "support_mm", "angle_rad")})
        for n in ("24", "48"):
            meshes = [r["native"][n] for r in cuts]
            print(n, "face cosine", min(m["by_face_cos"] for m in meshes), "welded failures",
                  sum(m["min_cos"] <= 0 for m in meshes), min(m["min_cos"] for m in meshes),
                  "volume", max(abs(r["native"][n]["volume"]/r["expected"]-1) for r in cuts))
        for tag in ("us", "study_us", "step_us"):
            calls = [r["native"][tag] for r in cuts]
            print(tag, min(calls), median(calls), max(calls))


def motion(data, generate=programs):
    columns = []
    for row in records(data, True, generate):
        require(row["ok"] and max(row["base"]) < 1e-7 and row["junction"] < 1e-6, row["id"])
        ref = reference("plain", row["x"], row["shift"])["gradient"]
        for q, i in zip(row["probes"], PARAMS, strict=True):
            require(q["parameter"] == i and abs(q["exact"]-ref[i-1]) < 1e-10, i)
            require(max(*q["complex_step"], q["reverse"], q["adjoint"]) < 1e-6, i)
            require(abs(q["gradient"]-q["exact"]) < .01*max(1., abs(q["exact"])), i)
            for s, h in zip(q["steps"], steps(abs(row["gap"])), strict=True):
                require(s["h"] == h and max(s["extended"]) < 1e-6, i)
            columns.append(q)
    probes = [p for q in columns for p in q["steps"]]
    print("Motion", len(columns), len(probes), "ordinary misses", sum(max(p["ordinary"]) >= 1e-6 for p in probes))
    for group, keys in ((columns, ("complex_step", "relative", "scales")), (probes, ("ordinary", "extended"))):
        print({k: [max(q[k][j] for q in group) for j in range(2)] for k in keys})
    print("Adjoint", max(q["adjoint"] for q in columns), "reverse", max(q["reverse"] for q in columns),
          "slope", max(abs(q["gradient"]-q["exact"])/max(1., abs(q["exact"])) for q in columns))


def fresh(data, layout):
    entries, differences = [], []
    failed = Counter()
    for row, test in zip(records(data, True), records(layout, True), strict=True):
        require(max(row["base"]) < 1e-7, row["id"])
        expected = product(PARAMS, steps(abs(row["gap"])))
        changed = []
        missed = False
        for p, (i, h) in zip(row["probes"], expected, strict=True):
            require((p["parameter"], p["h"]) == (i, h), row["id"])
            differences.append(p["ordinary"])
            missed |= max(p["ordinary"]) >= 1e-6
            for e, sign in zip(p["ends"], (1, -1), strict=True):
                require(e["sign"] == sign and max(e["residuals"]) < 1e-7, i)
                entries.append(e)
                for n in ("24", "48"):
                    m = e[n]
                    require(m["open"] == m["overused"] == 0 and m["volume_rel"] < .01, m)
                    require(m["layout"] == m["same_triangles"], m)
                require(e["24"]["layout"] == e["48"]["layout"], i)
                if not e["24"]["layout"]:
                    changed.append((i, h, sign))
        require(row["ok"] == (not missed and not changed), row["id"])
        failed[missed, bool(changed)] += 1
        for q, name in zip(test["changes"], changed, strict=True):
            require((q["parameter"], q["h"], q["sign"]) == name, name)
            for n in ("24", "48"):
                m = q[n]
                require(m["identity"] and m["max_mm"] < m["second_mm"] and m["only_caps"]
                        and m["removed"] == m["added"] > 0 and set(m["faces"]).issubset(q["caps"]), name)
        require(test["ok"], row["id"])
    print("Fresh", len(entries), "miss and layout", failed, "changed", sum(not e["24"]["layout"] for e in entries))
    print("Readback", [max(e["residuals"][j] for e in entries) for j in (0, 1)],
          "ordinary", sum(max(v) >= 1e-6 for v in differences), [max(v[j] for v in differences) for j in (0, 1)])
    for n in ("24", "48"):
        mismatches = [c[n] for r in layout["rows"] for c in r["changes"]]
        print(n, "fresh mass", max(e[n]["volume_rel"] for e in entries), "changed triangles",
              min(m["removed"] for m in mismatches), max(m["removed"] for m in mismatches),
              "displacement", max(m["max_mm"] for m in mismatches), min(m["second_mm"] for m in mismatches))


def compare(folder, rerun):
    # Timings, build IDs and binary digests vary across checkouts.
    for name in ("guard", "static", "motion", "fresh"):
        left, right = [headers(d, name) for d in (folder, rerun)]
        for data in (left, right):
            data.pop("revision")
            data.pop("sha256")
            for r in data["rows"]:
                if "native" in r:
                    for key in ("us", "step_us", "study_us"):
                        r["native"].pop(key, None)
        require(left == right, name)
        print("Repeated exactly except times and build identifiers", name, len(left["rows"]))


def verify(folder):
    for k in ("before", "first", "guard", "geometry", "static"):
        static(headers(folder, k), k)
    rates = headers(folder, "motion")
    require(headers(folder, "static")["sha256"] == rates["sha256"], "different study binaries")
    motion(rates)
    fresh(headers(folder, "fresh"), headers(folder, "layout"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--rerun", type=Path)
    args = parser.parse_args()
    verify(args.folder)
    if args.rerun:
        compare(args.folder, args.rerun)
