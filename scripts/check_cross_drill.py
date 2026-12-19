"""Recheck the round 62 cohorts and recorded failures without rerunning the kernel."""

import argparse
from collections import Counter
import gzip
import hashlib
import json
import math
from pathlib import Path

from check_bore_study import require
from scipy.integrate import quad
from probe_cross_drill_motion import slope, valid
from validate_cross_drill import cases


def smooth_volume(y, r):
    # Change variables from lateral position to angle to eliminate
    # endpoint square roots, including the thin-wall controls.
    if abs(y) > 5+r:
        return 400*math.pi
    integrand = lambda t: math.cos(t)**2*math.sqrt(25-(y+r*math.sin(t))**2)
    area, _ = quad(integrand, -math.pi/2, math.pi/2, epsabs=1e-12, epsrel=1e-13)
    return 400*math.pi-4*r*r*area


def check(folder, *, material=False, aligned=False, wall=False):
    def load(name):
        plain = folder/f"{name}.json"
        if plain.exists():
            return json.loads(plain.read_bytes())
        return json.loads(gzip.decompress((folder/f"{name}.json.gz").read_bytes()))

    if (folder/"suites.json").exists():
        manifest = load("suites")
        for file, digest in manifest["files"].items():
            require(hashlib.sha256((folder/file).read_bytes()).hexdigest() == digest, file)
    data = load("cases")

    def cohort(name):
        other = load(name)
        require(other["revision"] == data["revision"] and
                other.get("extension", other.get("sha256")) == data["extension"], name)
        return other["rows"]

    motion = iter(cohort("slope"))
    counts = Counter()
    for conf, row in zip(cases(), data["rows"], strict=True):
        y, direction, spin, r = conf
        key = dict(offset=y, direction=direction, spin=spin, radius=r)
        thin = abs(y) == 3.4999
        clear = abs(y) == 7.
        volume = smooth_volume(y, r)
        require(key.items() <= row.items() and abs(volume-row["volume"]) <= max(row["quad_error"], 1e-10), conf)
        require(row["occt"]["valid"] and row["occt"]["volume_rel"] < 1e-8, conf)
        counts["occt_ok"] += row["occt"]["ok"]
        for label in ("direct", "24", "48"):
            rec = row[label]
            if thin and not wall:
                require("WatertightnessSwap" in rec["refusal"], conf)
                counts["refused"] += 1
                continue
            require(rec["ok"] and rec["shared"] and rec["valid"] and rec["rings"]["ok"], conf)
            require(set(rec["kinds"]) == {"PLANE", "CYLINDER"} and
                    abs(rec["volume"]/volume-1) < 1e-8 and rec["max_mm"] < 1e-6, conf)
            require(len(rec["trims"]) == rec["edges"] and all(
                e["support"] and all(dist < 1e-6 for _, dist in e["support"]) for e in rec["trims"]), conf)
            turns = rec["rings"]["turns"]
            require(set(turns) == (set() if clear else {"-1", "1"}) and
                    all(abs(v-1) < 1e-8 for v in turns.values()) and rec["rings"]["max_mm"] < 1e-6, conf)
            require(rec["sha256"] == row["direct"]["sha256"], conf)
            counts["step"] += 1
            if label != "direct":
                require(rec["analytic"] and (rec["mesh_rel"] < .01) == (not clear or label == "48"), conf)
        for n in (24, 48):
            m = next(motion)
            require(key.items() <= m.items() and m["segments"] == n, conf)
            if thin and not wall:
                require("WatertightnessSwap" in m["error"], conf)
                continue
            require(valid(m["mesh"]) and m["adjoint"] < 1e-6, conf)
            target = slope(y, r)
            require(abs(m["slope"]-target) < .01*max(1., abs(target)) and
                    all(abs(fd-target) < 1e-6 for fd in m["volume_fd"]), conf)
            counts["volume_slope"] += 1
            if not clear:
                require(max(m["trim"]["stock"], m["trim"]["drill"]) < 1e-9, conf)
                if material:
                    require(max(m["trim"]["phase"], m["trim"]["velocity"]) < 1e-6, conf)
                else:
                    require(m["trim"]["phase"] > 1e-6, conf)
            require([q["h"] for q in m["probes"]] == [5e-6, 1e-6], conf)
            for q in m["probes"]:
                require([e["sign"] for e in q["ends"]] == [1, -1], conf)
                if thin and wall:
                    counts["thin_pass" if q["ok"] else "thin_miss"] += 1
                elif clear:
                    require(q["ok"], conf)
                    counts["stationary"] += 1
                elif not aligned and abs(y) == 1.5:
                    require(not q["ok"] and not all(e.get("layout") for e in q["ends"]), conf)
                    counts["unstable"] += 1
                elif material:
                    require(q["ok"] and q["fixed_angle_error"] < 1e-6 and
                            all(max(q[k].values()) < 1e-6 for k in ("fresh", "frozen")), conf)
                    counts["phase_ok"] += 1
                else:
                    require(not q["ok"] and q["fixed_angle_error"] < 1e-6 and
                            min(q[k]["velocity"] for k in ("fresh", "frozen")) > 1e-6, conf)
                    counts["phase_miss"] += 1
    require(next(motion, None) is None, "extra probes")
    for name, n in (("blend", 32), ("blend-reserved", 24), ("guard", 52),
                    ("guard-reserved", 32), ("guard-confirm", 32)):
        rows = cohort(name)
        require(len(rows) == n and all(r["ok"] for r in rows), name)
        for row in rows:
            built = row["gap"] > 0
            require(all(row["calls"][k]["accepted"] == built for k in ("step", "capture")), name)
            require(not built or row["dcad"]["ok"], name)
            counts["controls"] += 1
    print(dict(counts))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    check(parser.parse_args().folder)
