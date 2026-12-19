"""Recheck the posed fields, paired edits, controls and outer arc study."""

import argparse
import hashlib
from collections import Counter
from itertools import product
from pathlib import Path
from statistics import median

from check_bore_study import require
from check_joined_bores import static
from check_joined_caps import guards
from check_joined_gradients import describe, gradients
from check_joined_replay import posed, replay
from probe_joined_outer_arcs import inputs as arc_inputs
from probe_joined_stock import inputs as stock_inputs
from time_joined_replay import inputs
from validate_joined_gradients import accurate, cases, edit, PARAMS, reference, steps
from validate_joined_placement import passes
from probe_joined_reuse import DEGREES, targets
from validate_joined_replay import archived, confirmation, load, passed, programs


def arcs(folder, before, binary):
    for source, digest, count in [("arcs-before", before, 8), ("arcs", binary, 48)]:
        data = load(folder, source)
        require(data["sha256"] == digest, source)
        for r, case in zip(data["rows"], arc_inputs(), strict=True):
            require(all(r[k] == v for k, v in case.items()), case)
        for n in ("24", "48"):
            meshes = [r[n] for r in data["rows"]]
            require(all(m["open"] == m["overused"] == 0 for m in meshes), n)
            caps = [q for m in meshes for q in m["caps"]]
            matches = sum(q["error_mm"] is not None and q["error_mm"] < 2e-6 for q in caps)
            ok = sum(m["layout"] for m in meshes)
            sag = max(q["sag_mm"] for q in caps)
            require(sag < .001 and matches == count and ok == (8 if count == 8 else 24), n)
            print(source, n, matches, "arcs", ok, "layouts, sag", sag)


def stock(folder, binary):
    data = load(folder, "stock")
    require(data["sha256"] == binary, "stock build")
    for r, (case, edits) in zip(data["rows"], stock_inputs(), strict=True):
        require(all(r[k] == v for k, v in case.items()), case)
        for j, (probe, (i, value)) in enumerate(zip(r["probes"], edits, strict=True)):
            require(probe["parameter"] == i and probe["value"] == value, case)
            for n in ("24", "48"):
                q = probe[n]
                added = (2 if case["scope"] == "one" else 8) if j == 5 else 0
                require(q["open"] == q["overused"] == 0 and q["same"] == (added == 0)
                        and q["vertices"] == q["base"]+added, case)
                if i == 3 and case["scope"] in ("one", "vertical"):
                    require(len(q["caps"]) == 2 and all(
                        a["segments"] == a["expected"] == 20+(j == 5) and a["error_mm"] < 2e-6
                        and a["sag_mm"] < .001 for a in q["caps"]), case)
    print("Stock layout changes only above the 20-segment quarter-circle threshold")


def placement(data, initial):
    rows = data["rows"]
    require(len(rows) == 232 and data["mantissa"] >= 63, "coverage")
    for row, case in zip(rows, (r for r in cases() if r["gap"] < 0), strict=True):
        require(all(row[k] == v for k, v in case.items()), case)
        ok = True
        for n in ("24", "48"):
            for s, x in zip(row[n], (row["x"], edit(row)), strict=True):
                q = s["placement"]
                require(s["vertices"]*6 == s["corners"] and s["wall_corners"] == 1152
                        and len(s["push_us"]) == 11 and min(*s["push_us"], s["pull_us"], s["place_us"]) > 0
                        and accurate(s) and q["collapse_refused"] and q["cosine"] > 0
                        and max(q["field"]) < 1e-7 and len(q["axes"]) == 5, case)
                for i, v in enumerate(q["axes"]):
                    require(len(v["fd"]) == 2 and all(len(a) == 2 for a in v["fd"])
                            and max(*v["errors"], *v["fd"][0], *v["fd"][1], abs(v["volume"]),
                                    abs(v["pull"]-v["reference"]), abs(v["pull"]-v["forward"])) < 1e-6
                            and (i < 2 or v["errors"][1] == 0), case)
                g = reference("plain", x, row["shift"])["gradient"]
                for i, v in zip(PARAMS, s["probes"], strict=True):
                    require(i == v["parameter"] and v["exact"] == g[i-1] and
                            [a["h"] for a in v["steps"]] == list(steps(abs(row["gap"]))), case)
                ok &= passes(s)
        require(ok == row["ok"] and ok == (not initial or row["scope"] in ("plain", "all")), case)
    for n, j in product(("24", "48"), range(2)):
        states = [r[n][j] for r in rows]
        qs = [s["placement"] for s in states]
        print("Initial" if initial else "Final", n, j, "failures", sum(not passes(s) for s in states),
              "nonbijective", sum(not q["fresh_bijective"] for q in qs),
              "max mm", max(q["fresh_max_mm"] for q in qs),
              "identical", sum(q["fresh_identical"] for q in qs),
              "changed", Counter(r["scope"] for r in rows if r[n][j]["placement"]["fresh_changed"]))
        if initial:
            continue
        require(all(q["fresh_identical"] and q["fresh_max_mm"] == 0 for q in qs), "fresh vertex order")
        require(sum(q["fresh_changed"] for q in qs) == 5*j, "fresh layout count")
        axes = [v for q in qs for v in q["axes"]]
        cols = [v for s in states for v in s["probes"]]
        steps_all = [a for v in cols for a in v["steps"]]
        print("fields", [max(x) for x in zip(*(q["field"] for q in qs))],
              "rounded stock", describe(q["rounded_stock"] for q in qs),
              "outside gate", sum(q["rounded_stock"] >= 1e-7 for q in qs))
        print("pose", [describe(x) for x in zip(*(v["errors"] for v in axes))],
              "FD", [max(max(v["fd"][k]) for v in axes) for k in (0, 1)],
              "volume", max(abs(v["volume"]) for v in axes),
              "adjoint", max(abs(v["pull"]-v["forward"]) for v in axes),
              "reverse", max(abs(v["pull"]-v["reference"]) for v in axes))
        print("tools", max(max(v["complex_step"]) for v in cols),
              max(max(v["extended"]) for v in steps_all),
              "reverse", max(abs(v["pull"]-v["reference"]) for v in cols),
              "slope", max(abs(v["gradient"]-v["exact"])/max(1., abs(v["exact"])) for v in cols),
              "ordinary misses", sum(max(v["ordinary"]) >= 1e-6 for v in steps_all))


def phase(folder, binary):
    data = load(folder, "phase")
    rotation = load(folder, "rotation")
    require(data["sha256"] == rotation["sha256"] == binary, "phase build")
    lookup = {}
    for row, case in zip(rotation["rows"], targets(), strict=True):
        require(row["ok"] and all(row[k] == v for k, v in case.items()), case)
        lookup[row["id"], row["reverse"]] = row["probes"]
    for n in ("24", "48"):
        counts = Counter()
        prior = archived(folder.parent/"joined-caps", "phase")
        for r, (case, trials) in zip(data["rows"], prior, strict=True):
            require(all(r[k] == v for k, v in case.items()), case)
            extra = lookup.get((r["id"], r["reverse"]), [])
            rotations = [q for q in extra if "degrees" in q]
            if rotations:
                require([q["degrees"] for q in rotations] == [a*b for a in DEGREES for b in (-1, 1)], case)
            exact_repeat = True
            current = r["result"][n]
            require(current["capture_us"] > 0 and len(trials) == 25+len(rotations), case)
            for i, (sample, (x, old_change, safe)) in enumerate(zip(current["edits"], trials, strict=True)):
                changed = old_change
                if 24 <= i < 24+len(rotations):
                    # A new sampling schedule can avoid a previously observed
                    # switch. Check both the original prediction and the new
                    # independent area and boundary readback.
                    q = rotations[i-24]
                    m = q[n]
                    require(m["material"] and m["boundary"] and m["error_mm2"] < 1e-8 and
                            (m["min_mm2"] > 0) == m["safe"] == safe, case)
                    changed = not m["same"]
                    counts["rotated" if safe else "refused"] += 1
                    if old_change != changed:
                        require(old_change and not changed and q["degrees"] == -1., q)
                        exact_repeat = False
                        counts["avoided"] += 1
                elif i < 24:
                    counts["switch" if changed else "steady"] += 1
                else:
                    counts["base"] += 1
                vol = reference(case["scope"], x, case["shift"])["mm3"]
                require(passed(sample, safe, changed, vol), (case, n, i, sample))
            require(r["ok"] == exact_repeat, case)
        require(counts == dict(avoided=8, base=56, rotated=230, refused=122, switch=104, steady=1240), counts)
        print(n, "Angle stress", counts)


def cost(folder, data, key, baseline=None):
    prior = (hashlib.sha256(baseline.read_bytes()).hexdigest() if baseline else
             load(folder.parent/"joined-gradients", "suites")["example_sha256"])
    timed = load(folder, key)
    require(timed["binaries"] == [prior, data["sha256"]], "cost binaries")
    lookup = {(r["id"], r["reverse"]): r for r in data["rows"] if "angle" in r}
    print("Peak KiB", [r["peak_kib"] for r in timed["rows"]])
    for n in ("24", "48"):
        rows = []
        for r, case in zip(timed["rows"], inputs(), strict=True):
            require(all(r[k] == v for k, v in case.items()) and len(r["blocks"]) == 8
                    and min(r["peak_kib"]) > 0, case)
            ref = lookup[r["id"], r["reverse"]][n]
            capture, replay_time, rates = [], [], []
            for i, block in enumerate(r["blocks"]):
                a, b = block["old"][n], block["new"][n]
                require(min(a["capture_us"], b["capture_us"]) > 0 and len(a["edits"]) == 2, case)
                if i >= 2:
                    capture.append((a["capture_us"], b["capture_us"]))
                for x, y in zip(a["edits"], b["edits"], strict=True):
                    require(all(e["vertices"] and e["layout"] and e["cos"] > 0 and e["us"] > 0 for e in (x, y)), case)
                    if i >= 2:
                        replay_time.append((x["us"], y["us"]))
                for q, s in zip(block["gradient"][n], ref, strict=True):
                    g = [p["pull"] for p in s["probes"]]
                    h = [p["pull"] for p in s["placement"]["axes"]]
                    require(len(q["push_us"]) == 11 and min(*q["push_us"], q["pull_us"], q["place_us"]) > 0, case)
                    require(q["pull"] == [g[:3], g[3:]] and q["angle"]+q["translation"] == h, case)
                    if i >= 2:
                        rates.append((q["place_us"], median(q["push_us"]), q["pull_us"]))
            c0, c = map(median, zip(*capture))
            r0, t = map(median, zip(*replay_time))
            rows.append([c0, c, c/c0, r0, t, t/r0, *map(median, zip(*rates))])
            require(min(rows[-1]) > 0, case)
            print(n, case["scope"], case["reverse"], rows[-1])
        print(n, "medians", [median(z) for z in zip(*rows)], "worst ratios",
              max(z[2] for z in rows), max(z[5] for z in rows))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--guards", type=Path)
    parser.add_argument("--write-guards", action="store_true")
    parser.add_argument("--baseline", type=Path, help="locally rebuilt round 50 example")
    args = parser.parse_args()
    if args.write_guards and not args.guards:
        parser.error("--write-guards requires --guards")
    folder = args.folder
    before, current = (load(folder, k) for k in ("placement", "placed"))
    binary = current["sha256"]
    arcs(folder, before["sha256"], binary)
    stock(folder, binary)
    placement(before, True)
    placement(current, False)
    phase(folder, binary)
    for name in ("fresh", "fresh-confirm"):
        replay(folder, name, binary)
    posed(folder, binary)
    for name, source in (("static", programs), ("static-confirm", confirmation)):
        data = load(folder, name)
        require(data["sha256"] == binary, name)
        static(data, "static", source)
    grad = load(folder, "gradients")
    require(grad["sha256"] == binary, "tool binary")
    gradients(grad)
    guards(folder, args.guards, args.write_guards)
    for name in ("time-first", "time"):
        if name == "time" or (folder/(name+".json")).exists():
            print(name)
            cost(folder, current, name, args.baseline)
