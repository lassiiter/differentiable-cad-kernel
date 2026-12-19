"""Audit the cap sweeps, deliberate angle ties and retained-triangle experiment."""

import argparse
from collections import Counter
import hashlib
from itertools import product
import json
from pathlib import Path
from statistics import median

from check_bore_study import require
from check_joined_bores import records, static, motion
from probe_joined_phase import cases
from time_joined_caps import outliers
from probe_joined_reuse import targets, DEGREES
from validate_joined_caps import programs, confirmation
from validate_joined_motion import PARAMS, steps


def load(folder, name):
    return json.loads((folder/(name+".json")).read_bytes())


def validate_mesh(m):
    require(m["open"] == m["overused"] == m["unmatched"] == 0
            and m["triangles"] == 2*m["unique"] and m["by_face_cos"] > 0
            and m["volume"] > 0 and m["mesh_us"] > 0, m)


def edits(data, generate, key, expected):
    changes, rows, ends, ordinary = Counter(), [], [], []
    for row in records(data, True, generate):
        require(max(row["base"]) < 1e-7, row["id"])
        for m in row["meshes"].values():
            validate_mesh(m)
        failed = []
        bad = False
        directions = product(PARAMS, steps(abs(row["gap"])))
        for q, (i, h) in zip(row["probes"], directions, strict=True):
            require((q["parameter"], q["h"]) == (i, h), i)
            ordinary.append(max(q["ordinary"]))
            bad |= max(q["ordinary"]) >= 1e-6
            for e, sign in zip(q["ends"], (1, -1), strict=True):
                require(e["sign"] == sign and max(e["residuals"]) < 1e-7, i)
                for n in ("24", "48"):
                    m = e[n]
                    validate_mesh(m["checks"])
                    require(m["layout"] == m["same_triangles"] == e["24"]["layout"]
                            and m["volume_rel"] < .01 and m["open"] == m["overused"] == 0, i)
                ends.append(e)
                if not e["24"]["layout"]:
                    changes[row["seed"], row["id"]] += 1
                    failed.append((i, h, sign))
        require(row["ok"] == (not failed and not bad), row["id"])
        rows.append((bad, failed))
    print(key, len(ends), "changed", sum(changes.values()), "misses", sum(v >= 1e-6 for v in ordinary),
          "programs", Counter((bad, bool(failed)) for bad, failed in rows))
    for n in ("24", "48"):
        print(n, "worst volume", max(e[n]["volume_rel"] for e in ends),
              "min split cosine", min(e[n]["checks"]["by_face_cos"] for e in ends),
              "welded misses", sum(e[n]["checks"]["min_cos"] <= 0 for e in ends))
    require((sum(changes.values()), sum(v >= 1e-6 for v in ordinary)) == expected, key)
    return rows


def partition(data, generate, expected):
    count = Counter()
    for r in records(data, True, generate):
        for k in ("24", "48"):
            q = r["base"][k]
            require(0 <= q["max_mm"] < 2e-6 and len(q["depth"]) == 4
                    and len(set(q["depth"])) == 1 and r["ok"] == (min(q["depth"]) >= 18), r["id"])
        require(r["base"]["24"]["depth"] == r["base"]["48"]["depth"], r["id"])
        count[r["base"]["24"]["depth"][0]] += 1
    print("Pocket depths", count)
    require(count == expected, count)


def reuse(data, phases):
    counts = Counter()
    failures = {(r["id"], r["reverse"]): item for r, (_, item) in zip(cases(), phases, strict=True)}
    for r in records(data, True, targets):
        expected = failures[r["id"], r["reverse"]]
        expected = expected + [d*s for d, s in product(DEGREES, (-1, 1))]
        require(r["ok"], r["id"])
        for q, label in zip(r["probes"], expected, strict=True):
            name = q["degrees"] if "degrees" in q else (q["parameter"], q["h"], q["sign"])
            require(name == label, label)
            for n in ("24", "48"):
                m = q[n]
                require(m["material"] and m["boundary"] and m["error_mm2"] < 1e-8
                        and m["safe"] == (m["min_mm2"] > 0) and m["safe"] == q["24"]["safe"], q)
                if "parameter" in q:
                    require(m["safe"] and not m["same"], q)
            counts[abs(q.get("degrees", 0)), q["24"]["safe"]] += 1
    print("Retained caps by angle and validity", counts)
    require(counts[0, True] == 104 and sum(counts.values()) == 104+32*len(DEGREES), counts)


def cost(data, old, current):
    require(data["binaries"] == [old, current], "cost binaries")
    rows = list(records(data, True))
    for j, n in enumerate(("24", "48")):
        pairs = []
        for r in rows:
            require(len(r["trials"]) == 6 and all(q["order"] == ([0, 1] if k in (0, 2, 5) else [1, 0])
                    and min(*q["old"], *q["new"]) > 0 for k, q in enumerate(r["trials"])), r["id"])
            pairs.append([median(v[k][j] for v in r["trials"][2:]) for k in ("old", "new")])
        ratios = [b/a for a, b in pairs]
        print("Mesh", n, "microseconds", [median(group) for group in zip(*pairs)],
              "paired median", median(ratios), "worst", max(ratios))


def recheck(folder):
    prior = load(folder, "time")
    data = load(folder, "recheck")
    require(data["source"] == hashlib.sha256((folder/"time.json").read_bytes()).hexdigest()
            and data["binaries"] == prior["binaries"] and data["cpu"] == prior["cpu"], "recheck")
    for row, expected in zip(data["rows"], outliers(prior), strict=True):
        require(all(row[k] == v for k, v in expected.items()) and len(row["blocks"]) == 5, expected)
        for block in row["blocks"]:
            require(len(block) == 6 and all(t["order"] == ([0, 1] if k in (0, 2, 5) else [1, 0])
                    and min(*t["old"], *t["new"]) > 0 for k, t in enumerate(block)), expected)
        ratios = []
        for j in range(2):
            times = [t for block in row["blocks"] for t in block[2:]]
            a, b = (median(t[k][j] for t in times) for k in ("old", "new"))
            ratios.append(b/a)
        print("Recheck", row["seed"], row["id"], row["reverse"], ratios)


def guards(folder, rerun=None, write=False):
    manifest = {} if write else load(folder, "guards")
    for suffix in ("", "-reserved", "-confirm"):
        name = "guard"+suffix
        prev = load(folder.parent/"bore-web", "static"+suffix)
        data = load(rerun, name) if rerun else None
        times = []
        for i, row in enumerate(prev["rows"]):
            for call in ("capture", "step"):
                row["calls"][call].pop("ms")
                if data:
                    times.append(data["rows"][i]["calls"][call].pop("ms"))
        if data:
            require(data["rows"] == prev["rows"], name)
        digest = hashlib.sha256(json.dumps(prev["rows"], sort_keys=True).encode()).hexdigest()
        if write:
            manifest[name] = dict(header={k: v for k, v in data.items() if k != "rows"},
                                  sha256=digest, calls_ms=times)
        item = manifest[name]
        require(item["sha256"] == digest and len(item["calls_ms"]) == 2*len(prev["rows"])
                and min(item["calls_ms"]) > 0, name)
    if write:
        (folder/"guards.json").write_text(json.dumps(manifest, indent=2)+"\n")
    print("Unchanged public web controls", sum(len(q["calls_ms"])//2 for q in manifest.values()))


def verify(folder, rerun=None, write=False):
    guards(folder, rerun, write)
    old, initial = load(folder, "before"), load(folder, "initial")
    final = load(folder, "fresh")["sha256"]
    edits(old, programs, "before", (272, 608))
    edits(initial, programs, "initial", (16, 608))
    partition(load(folder, "partition-initial"), programs, {1: 6, 24: 106})
    for suffix, generate, depths, misses in [("", programs, {18: 6, 24: 106}, 608),
                                              ("-confirm", confirmation, {18: 2, 24: 62}, 360)]:
        a, b, c, d = [load(folder, f+suffix) for f in ("static", "motion", "fresh", "partition")]
        require(all(x["sha256"] == final for x in (a, b, c, d)), suffix)
        static(a, "static", generate)
        motion(b, generate)
        partition(d, generate, depths)
        edits(c, generate, "candidate"+suffix, (0, misses))
        if not suffix:
            require(b["rows"] == load(folder.parent/"joined-bores", "motion")["rows"], "station motion")
            baseline = load(folder.parent/"joined-bores", "static")["rows"]
            for r in baseline+a["rows"]:
                for k in ("us", "study_us", "step_us", "24", "48"):
                    r["native"].pop(k, None)
            require(baseline == a["rows"], "STEP results")
    require(load(folder, "phase")["sha256"] == load(folder, "reuse")["sha256"] == final,
            "angle binaries")
    phases = edits(load(folder, "phase"), cases, "phase", (104, 0))
    reuse(load(folder, "reuse"), phases)
    cost(load(folder, "time"), old["sha256"], final)
    recheck(folder)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--guards", type=Path)
    parser.add_argument("--write-guards", action="store_true")
    args = parser.parse_args()
    verify(args.folder, args.guards, args.write_guards)
