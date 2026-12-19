"""Audit extrusion screen denominators. Return nonzero for any unmet gate."""

import argparse
import itertools
import json
from pathlib import Path

from check_bore_study import require
from validate_opening_replay import valid
from validate_polygon_extrusion import cases, SEED, CONFIRMATION


def check(path, seed=SEED):
    report = json.loads(path.read_text())
    rows = report["rows"]
    allowed = (None, SEED) if seed == SEED else (seed,)
    require(report["seed"] in allowed and len(rows) == 24, path)
    for r, case in zip(rows, cases(report["seed"] is not None, seed), strict=True):
        require(all(r[k] == v for k, v in case.items()), r["id"])
        holes = {"one": [1, 1], "two": [2, 2]}.get(r["kind"], [])
        geometry = all(s["valid"] and s["volume_rel"] < 1e-6 and s["center_mm"] < 1e-5
                       and s["inner_loops"] == holes for s in (r["step"], r["edited"]))
        require(geometry == r["geometry"], r["id"])
        directions = itertools.product(range(len(r["x"])), (1e-5, -1e-5, 5e-6, -5e-6))
        for e, key in zip(r["edits"], directions, strict=True):
            require((e["parameter"], e["step"]) == key, key)
            q = e.get("replay", {})
            ok = ("error" not in e and valid(e["fresh"]) and "errors" not in q and valid(q["mesh"])
                  and q["same_signature"] and q["same_indices"] and e["layout"]
                  and max(q["position_mm"], q["normal"]) < 1e-7)
            require(ok == e["ok"], key)
        stable = valid(r["base"]) and all(e["ok"] for e in r["edits"])
        require(stable == r["stable"], r["id"])
        motion, analytical = stable, True
        for h, q in zip((1e-4, 1e-8, 1e-6), r["probes"], strict=True):
            require(h == q["h"] and len(q["gradient"]) == len(r["gradient"]) == len(r["x"]), h)
            require(q["grad_abs"] == max(abs(a-b) for a, b in zip(q["gradient"], r["gradient"])), h)
            motion &= max(q["volume_abs"], q["grad_abs"]) < 1e-6
            analytical &= q["seeding"]["local_probe_steps"] == q["seeding"]["full_fallback_params"] == 0
        if stable:
            for h, q in zip((1e-5, 5e-6), r["differences"], strict=True):
                require(q["delta"] == h and len(q) == 8, h)
                motion &= max(v for k, v in q.items() if k != "delta") < 1e-6
        require(motion == r["motion"] and analytical == r["analytical"], r["id"])
        require(r["ok"] == (geometry and motion and analytical), r["id"])
    for kind in ("box", "notch", "one", "two", "all"):
        group = [r for r in rows if kind == "all" or r["kind"] == kind]
        edits = [e for r in group for e in r["edits"]]
        print(kind, "valid base", sum(valid(r["base"]) for r in group), "/", len(group),
              "STEP pairs", sum(r["geometry"] for r in group),
              "edits", sum(e["ok"] for e in edits), "/", len(edits),
              "invalid fresh", sum("fresh" in e and not valid(e["fresh"]) for e in edits),
              "invalid replay", sum("mesh" in e.get("replay", {}) and not valid(e["replay"]["mesh"])
                                    for e in edits),
              "layout changes", sum(e.get("layout") is False for e in edits))
    for probes in zip(*(r["probes"] for r in rows), strict=True):
        print(probes[0]["h"], "gradient pass", sum(q["grad_abs"] < 1e-6 for q in probes),
              "worst", max(q["grad_abs"] for q in probes),
              "local probes", sum(q["seeding"]["local_probe_steps"] for q in probes),
              "fallback", sum(q["seeding"]["full_fallback_params"] for q in probes))
    print("full pass", sum(r["ok"] for r in rows), "/", len(rows))
    return all(r["ok"] for r in rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("report", type=Path)
    parser.add_argument("--confirmation", action="store_true")
    args = parser.parse_args()
    raise SystemExit(int(not check(args.report, CONFIRMATION if args.confirmation else SEED)))
