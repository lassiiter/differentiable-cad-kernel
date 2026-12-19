"""Recreate every planned history and verify the array study, including negative runs."""

import argparse
import itertools
from pathlib import Path
from statistics import median

import numpy as np

from check_bore_study import require
from check_divider import load
from check_three_bore_base import matches, RESULTS
from probe_array_spacing import cases as spacing_cases
from probe_bore_arrays import cases as screen, reference
from validate_bore_arrays import analytical, cases, inputs, parameters, RESOLUTIONS, SEED, STEPS
from validate_opening_replay import valid
from verify_kernel_rechecks import verify

COUNTS = (4, 6, 9, 12)
PROBES = {3: 0, 4: 17, 6: 60, 9: 147, 12: 261}
FOURTH = "node 12 boolean Difference: boolean operation failed: uncertified"


def history(d, mode, suffix=""):
    path = d/(mode+suffix+".json")
    report = load(path)
    reserved = suffix == "-reserved"
    shard = [0, 3] if mode == "motion" and suffix == "-initial" else [0, 1]
    require(report["mode"] == mode and report["shard"] == shard and report["count"] is None
            and report["seed"] == (SEED if reserved else None), path)
    for r, case in zip(report["rows"], inputs(mode, reserved, shard, None), strict=True):
        require(matches(r, case), path)
        yield r


def step(data, n):
    return (data["ok"] and data["valid"] and data["wires"] == [n, n]
            and data["volume_rel"] < 1e-6 and data["center_mm"] < 1e-5)


def screens(d):
    for name in ("before", "initial", "after"):
        rows = load(d/f"{name}.json")["rows"]
        if name == "before":
            require(rows == load(RESULTS/"staggered-roofs/arrays.json")["rows"], name)
        for r, case in zip(rows, screen(), strict=True):
            n = len(r["order"])
            require(matches(r, case), case)
            if n > 3 and name == "before":
                require(not r["ok"] and all(FOURTH in r[k]["error"] for k in ("step", "24", "48")), case)
                continue
            expected = PROBES[n] if name == "initial" else 0
            require(step(r["step"], n) and r["ok"] == (expected == 0), case)
            for key in ("24", "48"):
                q = r[key]
                require(valid(q) and q["volume_rel"] < .01 and q["seeding"]["local_probe_steps"] == expected
                        and q["seeding"]["full_fallback_params"] == 0, case)
        print(name, sum(r["ok"] for r in rows), "/", len(rows), "screen")
    for mode in ("static", "native"):
        for r in history(d, mode, "-before"):
            require(not r["ok"] and FOURTH in r.get("result", r)["error"], mode)
    for suffix in ("-initial", ""):
        for r in history(d, "controls", suffix):
            # The final difference is node 3N. An earlier refusal would
            # hide a broken prefix rather than test the intended contact.
            failure = f'node {3*len(r["order"])} boolean Difference'
            require(r["ok"] and all(failure in r[k] and "uncertified" in r[k] for k in ("step", "capture")), r)


def native(d, suffix):
    cosines = []
    initial = suffix == "-initial"
    for r in history(d, "native", suffix):
        n = len(r["order"])
        data = r["result"]
        require(r["ok"] != initial and data["loops"] == 2 and data["stations"] == 0, n)
        for q, resolution in zip(data["rows"], RESOLUTIONS, strict=True):
            require(q["segments"] == resolution and q["complete"] and q["paired"] and q["same_buffers"]
                    and q["faces"] == n+6 and q["shared"] == n*384+4*resolution and q["min_cos"] > 0
                    and q["disagree"] == 0 and q["min_area_mm2"] > 0 and q["seeding"]["fallback"] == 0
                    and q["seeding"]["probes"] == (PROBES[n] if initial else 0), n)
            cosines.append(q["min_cos"])
    print("native"+suffix, len(cosines), "closed, minimum cosine", min(cosines))


def static(d, suffix):
    metrics = []
    initial = suffix == "-initial"
    for r in history(d, "static", suffix):
        x = np.array(r["x"])
        n = len(r["order"])
        require(r["ok"] != initial and step(r["step"], n) and step(r["edit"], n), n)
        require(abs(reference(x)[0]-r["expected_mm3"]) < 1e-9, n)
        grad = np.array(r["expected_gradient"])
        independent = [reference(x+1e-20j*e)[0].imag/1e-20 for e in np.eye(len(x))[:-2]]
        require(grad.size == len(x)-2 and np.allclose(grad, independent, rtol=1e-11, atol=1e-11), n)
        scales = [grad[0], *([120/16]*4),
                  *[s for i in range(7, len(x)-2, 3) for s in (2*x[0]*x[i], 2*x[0]*x[i], abs(grad[i]))]]
        for k in ("24", "48"):
            q = r[k]
            stats = q["seeding"]
            require(valid(q) and valid(q["rounded"]) and stats["full_fallback_params"] == 0
                    and stats["local_probe_steps"] == (PROBES[n] if initial else 0), n)
            g = np.array(q["gradient"])
            require(len(g) == 7+3*n and np.isfinite(g).all() and q["ok"] != initial, n)
            require(np.array_equal(np.abs(g[:-2]-grad)/scales, q["scaled_grad"])
                    and max(abs(g[-2:])) == q["pose_abs"], n)
        require(q["volume_rel"] < .01 and max(q["scaled_grad"]) < .01
                and (q["pose_abs"] < 1e-6) != initial, n)
        metrics.append((max(r[k]["volume_rel"] for k in ("step", "edit")),
                        max(r[k]["center_mm"] for k in ("step", "edit")),
                        q["volume_rel"], max(q["scaled_grad"]), q["pose_abs"]))
    print("static"+suffix, len(metrics), "STEP volume, centroid, mesh volume, gradient, pose",
          [(median(q), max(q)) for q in zip(*metrics)])


def motion(d, suffix):
    initial = suffix == "-initial"
    passed = failures = 0
    edits, errors = [], []
    for r in history(d, "motion", suffix):
        n = len(r["order"])
        require(valid(r["base"]) and r["ok"] != initial and r["seeding"]["full_fallback_params"] == 0
                and r["seeding"]["local_probe_steps"] == (PROBES[n] if initial else 0), n)
        for q, (i, h) in zip(r["probes"], itertools.product(parameters(r["order"]), STEPS), strict=True):
            require((q["parameter"], q["h"]) == (i, h), n)
            for e, sign in zip(q["ends"], (1, -1), strict=True):
                require(e["sign"] == sign and e["ok"] and e["signature"] and e["same_layout"]
                        and valid(e["mesh"]) and valid(e["replay"])
                        and max(e["position_mm"], e["normal"]) < 1e-7, (n, i, h))
                edits.append((e["position_mm"], e["normal"]))
            err = q["errors"]
            require(len(err) == 7 and all(np.isfinite(v) and v >= 0 for v in err.values()), n)
            if initial and i == len(r["x"])-1:
                require(not q["ok"] and err["fresh_velocity"] > 1e-6, n)
                failures += 1
            else:
                require(q["ok"] and max(err.values()) < 1e-6, (n, i, h))
                passed += 1
            errors.append(max(err.values()))
    print("motion"+suffix, passed, "passed,", failures, "failed, median/max", median(errors), max(errors),
          "edits", len(edits), "worst replay", [max(q) for q in zip(*edits)])


def spacing(d):
    passed = closed = aligned = 0
    message = "multiple openings require a conforming trimmed graph grid"
    for r, case in zip(load(d/"spacing.json")["rows"], spacing_cases(), strict=True):
        require(matches(r, case) and step(r["step"], 4), case)
        data = r["result"]
        for n, mesh in zip(RESOLUTIONS, data["rows"], strict=True):
            q = r[str(n)]
            supported = r["gap"] >= .5 or (r["gap"] == .2 and r["shift"] == 0 and n == 48)
            if supported:
                require(q["ok"] and valid(q) and analytical(q["seeding"]) and q["volume_rel"] < .01, case)
                passed += 1
            else:
                require(not q["ok"] and message in q["error"] and message in mesh["capture_error"], case)
            # Keep the ordinary mesh failures visible even when frozen capture refuses.
            tiny = r["gap"] == .00002
            inverted = r["axis"] == 1 and r["gap"] == 1 and r["shift"] == 0
            require(mesh["segments"] == n and mesh["paired"] != tiny and (mesh["min_cos"] > 0) != inverted
                    and mesh["shared"] == 4*(384+n)-16*tiny and mesh["complete"]
                    and mesh["faces"] == 10 and mesh["same_buffers"] and mesh["disagree"] == 0, case)
            closed += mesh["paired"]
            aligned += mesh["min_cos"] > 0
    print("spacing, out of 40", passed, "captured,", closed, "paired,", aligned, "oriented")


def provenance(d):
    suites = load(d/"suites.json")
    for name in ("prior", "single", "bores", "mixed", "web"):
        verify(d/(name+".json"))
    for path in d.glob("*.json"):
        if path.stem == "suites":
            continue
        report = load(path)
        build = (suites["initial"] if path.stem.endswith("initial") else
                 suites["baseline"] if path.stem.endswith("before") else suites)
        if "rechecks" in report:
            entries = ((k, v["header"]) for k, v in report["rechecks"].items())
        else:
            entries = [(path.stem, report)]
        for key, h in entries:
            binaries = {build["inspect_square_pair"], build.get("test_binary")}
            require(h["revision"] == build["revision"], (path, key))
            if "rechecks" in report and (key == "native" or key.startswith("orders/native")):
                require(h["sha256"] in binaries, (path, key))
            else:
                require(h["sha256"] == build["sha256"], (path, key))
            for field in ("binary_hash", "native_sha256"):
                if h.get(field):
                    require(h[field] in binaries, (path, key))


def cost(d):
    for n in COUNTS:
        data = load(d/f"cost-{n}.json")
        require(data["mode"] == "cost" and data["count"] == n and data["seed"] is None, n)
        r, = data["rows"]
        require(r["ok"] and matches(r, next(c for c in cases() if len(c["order"]) == n)), n)
        for q, segments in zip(r["samples"], RESOLUTIONS, strict=True):
            require(q["x"] == r["x"] and q["segments"] == segments, n)
            for timing in q["ms"].values():
                require(len(timing["warm"]) == 5 and min(timing["warm"]) > 0 and timing["first"] > 0, n)
            print(n, segments, "RSS MiB", r["peak_rss_kib"]/1024, "median ms",
                  {k: median(v["warm"]) for k, v in q["ms"].items()})


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("directory", type=Path)
    parser.add_argument("--geometry-only", action="store_true")
    args = parser.parse_args()
    d = args.directory
    screens(d)
    spacing(d)
    for suffix in ("-initial", "", "-reserved"):
        native(d, suffix)
        static(d, suffix)
        if not args.geometry_only:
            motion(d, suffix)
    if not args.geometry_only:
        cost(d)
        provenance(d)
