"""Audit both candidates and summarize retained accuracy and CPU samples."""

import argparse
import json
from pathlib import Path
from statistics import median

from check_bore_study import require
from check_three_bores import check
from validate_opening_replay import valid


def load(path):
    return json.loads(path.read_text())


def summarize(directory):
    check(directory)
    check(directory/"initial")
    runs = {name: load(directory/(name+".json")) for name in
            ("dev", "reserved", "native-dev", "native-reserved", "spacing", "flat", "feature-seeds")}
    final = runs["dev"]
    for name, run in runs.items():
        require(run["revision"] == final["revision"], name)
        if not name.startswith("native"):
            require(run["sha256"] == final["sha256"], name)
    require(runs["spacing"]["native_sha256"] == runs["native-dev"]["sha256"], "native builds")

    for name in ("dev", "reserved"):
        rows = runs[name]["rows"]
        for row in rows:
            for n in ("24", "48"):
                stats = row["seeding"][n]
                require(stats["analytical_steps"] > 0 and stats["boolean_provenance_steps"] > 0, name)
                require(row[n]["census"]["cylinder"] == 3, name)

        def report(metric, values):
            values = list(values)
            print(name, metric, "median %.6g max %.6g" % (median(values), max(values)))

        for key in ("volume_rel", "center_mm"):
            report(key, (r[s][key] for r in rows for s in ("step", "edit")))
        for n in ("24", "48"):
            report(n+" mesh", (r[n]["mesh_rel"] for r in rows))
            report(n+" scaled derivative", (max(r[n]["scaled_grad"]) for r in rows))
            report(n+" pose", (r[n]["pose_abs"] for r in rows))
        for key in rows[0]["differences"][0]:
            if key != "delta":
                report(key, (e[key] for r in rows for e in r["differences"]))
        print(name, "min projected area", min(q["min_area_mm2"] for r in
              runs["native-"+name]["rows"] for q in r["result"]["rows"]))

    for key in ("position_mm", "normal"):
        print("flat max", key, max(r[b][key] for b in ("forward", "reverse") for r in runs["flat"]["rows"]))
    spacing = runs["spacing"]["rows"]
    require(len(spacing) == 8 and all(r["ok"] for r in spacing), "spacing")
    for trial in ("spacing", "pair", "bridge", "flip"):
        rows = load(directory/"initial"/(trial+".json"))["rows"]
        require(all(r["x"] == s["x"] and r["order"] == s["order"]
                    for r, s in zip(rows, spacing, strict=True)), trial)
        print(trial, sum(r["ok"] for r in rows), "of", len(rows))
    replay = load(directory/"replay.json")
    require(replay["sha256"] == final["sha256"], "replay build")
    for r, (case, n) in zip(replay["rows"], ((s, n) for s in spacing for n in (24, 48)), strict=True):
        require((r["x"], r["order"], r["segments"]) == (case["x"], case["order"], n), n)
        require([(e["parameter"], e["step_mm"]) for e in r["edits"]] ==
                [(i, h) for i in (11, 12, 13) for h in (5e-6, -5e-6, 1e-6, -1e-6)], n)
        for e in r["edits"]:
            q = e["replay"]
            require(e["same_layout"] and q["same_indices"] and q["same_signature"]
                    and valid(e["fresh"]) and valid(q["mesh"]), e)
            require(e["ok"] == (max(q["position_mm"], q["normal"]) < 1e-7), e)
    edits = [e for r in replay["rows"] for e in r["edits"]]
    print("extra edits", sum(e["ok"] for e in edits), "of", len(edits),
          "max errors", *(max(e["replay"][key] for e in edits) for key in ("position_mm", "normal")))

    occt = load(directory/"occt.json")["rows"]
    inputs = ((name, s, edit) for name in ("dev", "reserved") for s in runs[name]["rows"] for edit in (0., .2))
    for r, (name, case, edit) in zip(occt, inputs, strict=True):
        x = case["x"].copy()
        x[7+3*case["order"][-1]] += edit
        require((r["x"], r["group"], r["id"], r["order"], r["edit"]) ==
                (x, name, case["id"], case["order"], edit), name)
        for kind in ("direct", "step"):
            m = r[kind]
            require(m["valid"] and m["inner_loops"] == [3, 3]
                    and m["volume_rel"] < 1e-6 and m["center_mm"] < 1e-5, r)
    print("OCCT direct and STEP", len(occt), "max errors",
          *(max(r[k][key] for r in occt for k in ("direct", "step")) for key in ("volume_rel", "center_mm")))

    old = load(Path(__file__).resolve().parents[1]/"docs/results/bore-rows/native.json")
    new = load(directory/"single-native.json")
    for a, b in zip(old["rows"], new["rows"], strict=True):
        require(a["mesh"]["loops"] == 0 and b["mesh"]["loops"] == 2, "matched cap count")
        a["mesh"]["loops"] = 2
        require(a == b, "single-bore mesh change")
    print("matched cap count changed on", len(old["rows"]), "single-bore builds")
    probes = runs["feature-seeds"]["rows"]
    for h in (1e-4, 1e-6, 1e-8):
        group = {r["feature"]: r["seeding"] for r in probes if r["h"] == h}
        require(len(group) == 13 and all(s["full_fallback_params"] == 0 for s in group.values()), h)
        print(h, "local probes", {k: s["local_probe_steps"] for k, s in group.items() if s["local_probe_steps"]})

    for cuts in (2, 3):
        trials = [load(directory/f"time-{cuts}{i}.json") for i in (1, 2, 3)]
        require(all(t["revision"] == final["revision"] and t["sha256"] == final["sha256"]
                    and t["cuts"] == cuts for t in trials), cuts)
        print(cuts, "peak MiB", [t["peak_rss_kib"]/1024 for t in trials])
        for n, samples in zip((24, 48), zip(*(t["rows"] for t in trials), strict=True), strict=True):
            require(all(s["x"] == samples[0]["x"] and s["segments"] == n for s in samples), n)
            for stage in ("build_step", "capture", "replay", "normals", "velocity", "reverse"):
                ms = [s["ms"][stage] for s in samples]
                require(all(len(m["warm"]) == 5 for m in ms), stage)
                times = [median(m["warm"]) for m in ms]
                print(cuts, n, stage, "first %.4g warm %.4g [%.4g, %.4g]" %
                      (median(m["first"] for m in ms), median(times), min(times), max(times)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("directory", type=Path)
    summarize(parser.parse_args().directory)
