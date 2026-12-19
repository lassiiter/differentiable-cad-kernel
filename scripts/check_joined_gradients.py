"""Audit all actual mesh derivative directions, accepted edits and refusals."""

import argparse
import hashlib
from collections import Counter
from pathlib import Path
from statistics import median

from check_bore_study import require
from check_joined_replay import controls, posed, replay
from time_joined_replay import inputs
from validate_joined_gradients import accurate, cases, edit, PARAMS, reference, steps
from validate_joined_replay import load, SOURCES


def describe(v):
    v = sorted(v)
    return median(v), v[(95*len(v)-1)//100], max(v)


def gradients(data):
    rows = data["rows"]
    require(len(rows) == 232 and data["mantissa"] >= 63, "gradient coverage")
    for r, case in zip(rows, (r for r in cases() if r["gap"] < 0), strict=True):
        require(r["ok"] and all(r[k] == v for k, v in case.items()), case)
        for n in ("24", "48"):
            require(r[n]["capture_us"] > 0, case)
            for state, x in zip(r[n]["states"], [case["x"], edit(case)], strict=True):
                require(accurate(state) and min(state["errors"]) >= 0 and len(state["errors"]) == 3
                        and state["vertices"] >= 384 and state["corners"] == 6*state["vertices"]
                        and state["wall_corners"] == 2*96*6 and len(state["push_us"]) == 6
                        and min(state["replay_us"], state["pull_us"], *state["push_us"]) > 0, case)
                g = reference("plain", x, case["shift"])["gradient"]
                for q, i in zip(state["probes"], PARAMS, strict=True):
                    require(q["parameter"] == i and q["exact"] == g[i-1], (case, i))
                    for a, b, rel in zip(q["complex_step"], q["scales"], q["relative"], strict=True):
                        require(a >= 0 and b > 0 and a/b == rel, (case, i))
                    for s, h in zip(q["steps"], steps(abs(case["gap"])), strict=True):
                        require(s["h"] == h and min(*s["ordinary"], *s["extended"]) >= 0, (case, i))
    for n in ("24", "48"):
        for index in (0, 1):
            states = [r[n]["states"][index] for r in rows]
            cols = [q for state in states for q in state["probes"]]
            probes = [s for q in cols for s in q["steps"]]
            print(n, index, "directions", len(cols), "field maxima",
                  [max(z) for z in zip(*(s["errors"] for s in states))])
            for src, key in ((cols, "complex_step"), (cols, "relative"), (probes, "extended"),
                             (probes, "ordinary")):
                print(key, [describe(z) for z in zip(*(s[key] for s in src))])
            print("adjoint", describe(abs(q["pull"]-q["forward"]) for q in cols),
                  "reverse", describe(abs(q["pull"]-q["reference"]) for q in cols),
                  "volume", describe(abs(q["gradient"]-q["exact"])/max(1., abs(q["exact"])) for q in cols))
            print("ordinary misses", sum(max(s["ordinary"]) >= 1e-6 for s in probes),
                  "of", len(probes), "by source", Counter(
                      ("angle" if "angle" in row else "confirmation" if row["seed"] == 619783 else "original")
                      for row, state in zip(rows, states) for q in state["probes"] for s in q["steps"]
                      if max(s["ordinary"]) >= 1e-6))


def timing(folder, data, baseline=None):
    timed = load(folder, "time")
    prior = (hashlib.sha256(baseline.read_bytes()).hexdigest() if baseline else
             load(folder.parent/"joined-replay", "suites")["example_sha256"])
    require(timed["binaries"] == [prior, data["sha256"]], "timing binary")
    matches = {(r["id"], r["reverse"]): r for r in data["rows"] if "angle" in r}
    print("Peak KiB", [r["peak_kib"] for r in timed["rows"]])
    for n in ("24", "48"):
        pairs = []
        for r, case in zip(timed["rows"], inputs(), strict=True):
            require(all(r[k] == v for k, v in case.items()) and len(r["blocks"]) == 8
                    and min(r["peak_kib"]) > 0, case)
            ref = matches[r["id"], r["reverse"]][n]["states"]
            captures, replays, derivative = [], [], []
            for i, block in enumerate(r["blocks"]):
                old, new, grad = [block[k][n] for k in ("old", "new", "gradient")]
                require(min(old["capture_us"], new["capture_us"], grad["capture_us"]) > 0, case)
                for a, b in zip(old["edits"], new["edits"], strict=True):
                    require(a["vertices"] and a["layout"] and a["cos"] > 0 and b["cos"] > 0
                            and min(a["us"], b["us"]) > 0 and all(a[k] == b[k] for k in
                            ("vertices", "layout", "fresh_changed", "stats")), case)
                for state, expected in zip(grad["states"], ref, strict=True):
                    dual = [q["pull"] for q in expected["probes"]]
                    require(state["pull"] == [dual[:3], dual[3:]] and len(state["push_us"]) == 6
                            and min(*state["push_us"], state["pull_us"], state["replay_us"]) > 0, case)
                    if i >= 2:
                        derivative.append([median(state["push_us"]), state["pull_us"]])
                if i >= 2:
                    captures.append([old["capture_us"], new["capture_us"]])
                    replays.extend([a["us"], b["us"]] for a, b in zip(old["edits"], new["edits"]))
            c0, c = map(median, zip(*captures))
            r0, t = map(median, zip(*replays))
            f, b = map(median, zip(*derivative))
            pairs.append([c0, c, c/c0, r0, t, t/r0, f, b])
            print(n, r["scope"], r["reverse"], pairs[-1])
        print(n, "medians", [median(x) for x in zip(*pairs)], "worst ratios",
              max(x[2] for x in pairs), max(x[5] for x in pairs))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--rerun", type=Path)
    parser.add_argument("--baseline", type=Path, help="locally rebuilt round 49 example for a fresh run")
    parser.add_argument("--write-controls", action="store_true")
    args = parser.parse_args()
    if args.write_controls and not args.rerun:
        parser.error("--write-controls requires --rerun")
    data = load(args.folder, "gradients")
    gradients(data)
    for name in SOURCES:
        replay(args.folder, name, data["sha256"])
    posed(args.folder, data["sha256"])
    controls(args.folder, data["sha256"], args.rerun, args.write_controls)
    timing(args.folder, data, args.baseline)
