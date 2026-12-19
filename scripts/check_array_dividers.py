"""Reconstruct each program and verify its STEP, mesh, seeding and edit checks."""

import argparse
import hashlib
import itertools
from pathlib import Path
from statistics import median

import numpy as np

from check_bore_arrays import step
from check_bore_study import require
from check_divider import load
from check_three_bore_base import matches
from probe_bore_arrays import reference
from validate_array_dividers import directions, inputs, pairs, SEED
from validate_array_spacing import REFUSAL
from validate_bore_arrays import analytical, RESOLUTIONS, STEPS
from validate_opening_replay import valid
from verify_kernel_rechecks import verify


def study(folder, name, mode, reserved=False, shard=(0, 1), seed=SEED):
    path = folder/(name+".json")
    data = load(path)
    require(data["mode"] == mode and data["shard"] == list(shard)
            and data["seed"] == (seed if reserved else None), path)
    for r, case in zip(data["rows"], inputs(mode, reserved, shard, seed), strict=True):
        require(matches(r, case), (name, case))
        yield r


def geometry(folder, name, reserved=False, *, seed=SEED):
    before = name == "before"
    accepted, measures, cosines = [], [], []
    for r in study(folder, name, "static", reserved, seed=seed):
        x = np.array(r["x"])
        count = len(r["order"])
        key = r["group"], r["id"]
        require(step(r["step"], count) and step(r["edit"], count), key)
        require(r["result"]["loops"] == 2 and r["result"]["stations"] == 0, key)
        expected = np.array([reference(x+1e-20j*e)[0].imag/1e-20 for e in np.eye(len(x))[:-2]])
        require(abs(reference(x)[0]-r["expected_mm3"]) < 1e-9
                and np.allclose(expected, r["expected_gradient"], rtol=1e-11, atol=1e-11), key)
        scale = [expected[0], *([120/16]*4),
                 *[s for i in range(7, len(x)-2, 3) for s in (2*x[0]*x[i], 2*x[0]*x[i], abs(expected[i]))]]
        for n, ordinary in zip(RESOLUTIONS, r["result"]["rows"], strict=True):
            require(ordinary["segments"] == n and ordinary["paired"] and ordinary["same_buffers"]
                    and ordinary["complete"] and ordinary["faces"] == count+6 and ordinary["min_cos"] > 0
                    and ordinary["shared"] == 384*count+4*n and ordinary["disagree"] == 0
                    and ordinary["min_area_mm2"] > 0, (key, n))
            cosines.append(ordinary["min_cos"])
            centered = not r.get("shift", r.get("shifted"))
            supported = not before or r["gap"] >= .5 or (r["gap"] == .2 and n == 48 and centered)
            accepted.append(supported)
            if supported:
                require(ordinary["seeding"]["fallback"] == ordinary["seeding"]["probes"] == 0, key)
            else:
                require(REFUSAL in ordinary["capture_error"], key)
        require(r["ok"] == all(accepted[-2:]), key)
        if not r["ok"]:
            # The Python call exits on the first rejection. Both
            # resolutions were independently exercised in the Rust probe.
            require(REFUSAL in r["error"], key)
            continue
        grad = np.array(r["expected_gradient"])
        for n in RESOLUTIONS:
            q = r[str(n)]
            g = np.array(q["gradient"])
            require(valid(q) and valid(q["rounded"]) and analytical(q["seeding"]) and q["ok"], (key, n))
            require(g.size == x.size and np.isfinite(g).all() and q["pose_abs"] == max(abs(g[-2:]))
                    and np.allclose(np.abs(g[:-2]-grad)/scale, q["scaled_grad"], rtol=1e-10, atol=1e-12), key)
        require(q["volume_rel"] < .01 and max(q["scaled_grad"]) < .01 and q["pose_abs"] < 1e-6, key)
        measures.append((max(r[k]["volume_rel"] for k in ("step", "edit")),
                         max(r[k]["center_mm"] for k in ("step", "edit")),
                         q["volume_rel"], max(q["scaled_grad"]), q["pose_abs"]))
    print(name, sum(accepted), "/", len(accepted), "minimum cosine", min(cosines),
          "STEP volume, centroid, mesh volume, scaled gradient, pose maxima", [max(q) for q in zip(*measures)])


def controls(folder, suffix, reserved, *, seed=SEED):
    count = 0
    for row in study(folder, "controls"+suffix, "controls", reserved, seed=seed):
        require(row["ok"], row["id"])
        for q, pair in zip(row["contacts"], pairs(row), strict=True):
            last = max(pair, key=row["order"].index)
            node = 3*(row["order"].index(last)+1)
            x = row["x"].copy()
            x[7+3*last] += row["gap"]+.001
            require(q["x"] == x and q["node"] == node and q["pair"] == list(pair) and q["ok"]
                    and all(f"node {node} boolean Difference" in q[k] and "uncertified" in q[k]
                            for k in ("step", "capture")), q)
            count += 1
    print("overlap controls"+suffix, count)


def switches(folder):
    data = load(folder/"switches.json")
    raw = (folder/"motion-reserved.json").read_bytes()
    require(data["source_sha256"] == hashlib.sha256(raw).hexdigest(), "motion digest")
    changes = set()
    for r in data["rows"]:
        require(r["group"] == "reserved" and r["id"] in (3, 6, 15), r)
        for c in r["changes"]:
            key = r["id"], r["segments"], c["parameter"], c["delta"]
            require(key not in changes, key)
            changes.add(key)
            if r["id"] == 15:
                require(c["slots"] == [1168] and c["before"] == [[2134, 441, 440]]
                        and c["after"] == [[441, 440, 2134]] and key[2:] == (16, 5e-6), key)
                continue
            require(len(c["slots"]) == 2 and len(c["ids"]) == 4, key)

            def heights(vertex, tri):
                points = np.array(c[vertex+"_mm"])
                a, b, z = points[np.searchsorted(c["ids"], c[tri])].transpose(1, 0, 2)
                edges = [np.linalg.norm(v-w, axis=1) for v, w in ((a, b), (b, z), (a, z))]
                return np.linalg.norm(np.cross(b-a, z-a), axis=1)/np.maximum.reduce(edges)

            margin = 4*np.finfo(np.float32).eps*np.hypot(12., 10.)
            before = heights("nominal", "before")
            retained = heights("edited", "before")
            fresh = heights("edited", "after")
            other = heights("nominal", "after")
            for values, field in zip((before, retained, fresh), ("original_mm", "retained_mm", "fresh_mm")):
                require(np.allclose(values, c[field], rtol=1e-10, atol=1e-13), key)
            require(min(before) > margin and min(fresh) > margin, key)
            require(min(retained if r["id"] == 3 else other) <= margin, key)
    require(len(changes) == 32, "archived layout failures")
    return changes


def motion(folder, reserved, failures=(), *, seed=SEED, label="reserved", rounded=False):
    runs = [("motion-"+label, (0, 1))] if reserved else [(f"motion-{j}", (j, 3)) for j in range(3)]
    errors, replay = [], []
    cosines = []
    changes = set()
    for name, shard in runs:
        for r in study(folder, name, "motion", reserved, shard, seed):
            key = name, r["group"], r["id"], r["segments"]
            require(valid(r["base"]) and analytical(r["seeding"]), key)
            require(r["ok"] == all(q["ok"] for q in r["probes"]), key)
            for q, (i, h) in zip(r["probes"], itertools.product(directions(r), STEPS), strict=True):
                require(i == q["parameter"] and h == q["h"], (key, i, h))
                for e, sign in zip(q["ends"], (1, -1), strict=True):
                    require(e["sign"] == sign and e["signature"] and e["same_layout"] == e["ok"]
                            and valid(e["mesh"]) and valid(e["replay"])
                            and max(e["position_mm"], e["normal"]) < 1e-7, (key, i, h, sign))
                    if rounded:
                        cosines.extend([e["rounded_cos"], e["rounded_replay_cos"]])
                        require(all(0 < c <= 1+1e-12 for c in cosines[-2:]), (key, i, h, sign))
                    replay.append([e["position_mm"], e["normal"]])
                    if not e["same_layout"]:
                        changes.add((r["id"], r["segments"], i, sign*h))
                if not all(e["ok"] for e in q["ends"]):
                    require(not q["ok"] and "errors" not in q, (key, i, h))
                    continue
                require(q["ok"] and len(q["errors"]) == 7
                        and all(0 <= e < 1e-6 for e in q["errors"].values()), key)
                errors.append(max(q["errors"].values()))
    require(changes == set(failures), changes ^ set(failures))
    if rounded:
        print("minimum rounded cosine", min(cosines))
    print("motion", label if reserved else "original", len(errors), "/", len(replay)//2,
          "median, maximum", median(errors), max(errors), "signed edits", len(replay),
          "layout failures", len(changes), "maximum replay", [max(q) for q in zip(*replay)])


def metadata(folder):
    suite = load(folder/"suites.json")
    for path in folder.glob("*.json"):
        if path.stem in ("prior", "web", "suites"):
            continue
        spec = suite["baseline"] if path.stem in ("before", "cost-before") else suite
        report = load(path)
        require(report["sha256"] == spec["sha256"], path)
        if "native_sha256" in report:
            require(report["native_sha256"] == spec["inspect_square_pair"], path)
        if path.stem.startswith("cost"):
            for row, n in zip(report["samples"], RESOLUTIONS, strict=True):
                require(row["segments"] == n and row["x"] == report["stock"]["x"], path)
                for ms in row["ms"].values():
                    require(ms["first"] > 0 and len(ms["warm"]) == 5 and min(ms["warm"]) > 0, path)
    for group in ("prior", "web"):
        path = folder/(group+".json")
        verify(path)
        for key, row in load(path)["rechecks"].items():
            header = row["header"]
            for field in ("sha256", "extension_sha256", "binary_hash", "native_sha256"):
                if field in header:
                    native = key.startswith("orders/native-") or field in ("binary_hash", "native_sha256")
                    hashes = (suite["inspect_square_pair"], suite["recheck_probe"]) if native else (suite["sha256"],)
                    require(header[field] in hashes, (key, header))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--static-only", action="store_true")
    args = parser.parse_args()
    d = args.folder
    geometry(d, "before")
    for reserved in (False, True):
        suffix = "-reserved" if reserved else ""
        geometry(d, "static"+suffix, reserved)
        controls(d, suffix, reserved)
        if not args.static_only:
            motion(d, reserved, switches(d) if reserved else ())
    if not args.static_only:
        metadata(d)
