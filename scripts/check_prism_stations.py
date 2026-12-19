"""Verify the sliding corner experiments, including the failed first candidate."""

import argparse
import itertools
from pathlib import Path

from check_bore_study import require
from check_polygon_caps import cost, directions, load, native
from check_polygon_extrusion import check as extrusion
from inspect_station_caps import inputs
from probe_prism_slide import OFFSETS
from profile_polygon_caps import ids, summarize
from validate_opening_replay import valid
import validate_polygon_extrusion as polygons
import validate_prism_stations as stations
import validate_station_frames as frames
from verify_kernel_rechecks import verify

PREVIOUS = Path(__file__).resolve().parents[1]/"docs/results/prism-motion"


def passed(r):
    if "offset_mm" in r:
        if not valid(r["base"]):
            return False
    elif not stations.passed(r):
        return False
    # Bound velocity and the projection onto the average motion of the
    # two endpoints against each set of differences via the exact vector.
    # A rotated unit vector has 1-norm at most sqrt(2) in the sketch XY plane.
    central = max(max(q["fresh"], q["frozen"]) for q in r["edits"])
    return ([q["h"] for q in r["edits"]] == [1e-5, 5e-6]
            and r["seeding"]["local_probe_steps"] == r["seeding"]["full_fallback_params"] == 0
            and r["velocity_error"]+central < 1e-6 and abs(r["gradient"]-1)+2*central < 1e-6
            and r["adjoint_error"] < 1e-9)


def motion(d):
    for name, cases, seed, baseline in (
            ("slide", [dict(offset_mm=y) for y in OFFSETS], None, 5),
            ("stations", stations.cases(), None, 24),
            ("confirmation", stations.cases(True), stations.SEED, 3),
            ("additional", stations.cases(True, stations.ADDITIONAL), stations.ADDITIONAL, 4),
            ("frames", frames.cases(), None, 0),
            ("offsets", stations.offsets(), None, None)):
        cases = list(cases)
        paths = [(d/f"{name}.json", len(cases))]
        if baseline is not None:
            previous = PREVIOUS/f"{name}.json" if name in ("slide", "stations") else d/f"{name}-before.json"
            paths.append((previous, baseline))
        if name in ("slide", "stations", "confirmation"):
            paths.append((d/"initial"/f"{name}.json", len(cases)-int(name == "confirmation")))
        for path, count in paths:
            data = load(path)
            require(data.get("seed") == seed, path)
            for row, case in zip(data["rows"], cases, strict=True):
                require(all(row[k] == v for k, v in case.items()), path)
                if "error" in row:
                    require(not row["ok"] and "changed mesh layout" in row["error"], path)
                    continue
                if name == "frames":
                    require([(q["top"], q["station"]) for q in row["loads"]] ==
                            list(itertools.product((False, True), range(2))), path)
                    require([(q["i"], q["step"]) for q in row["directions"]] ==
                            list(itertools.product(range(7), (1e-5, 5e-6))), path)
                    require(row["ok"] == frames.passed(row), path)
                else:
                    require(row["ok"] == passed(row), (path, case))
            require(sum(q["ok"] for q in data["rows"]) == count, path)
            print(path, count, "/", len(cases))


def caps(path, initial=False):
    layouts = meshes = 0
    for r, case in zip(load(path)["rows"], inputs(), strict=True):
        require(all(r[k] == v for k, v in case.items()), case)
        ok = True
        for q, h in zip(r["checks"], (0., 1e-5, -1e-5, 5e-6, -5e-6), strict=True):
            a = q["native"]
            good = (not a["open"] and not a["legacy_open"] and a["same_buffers"]
                    and a["missing"] == 0 and a["constraints"] > 0
                    and a["min_area_mm2"] > 0 and a["volume_mm3"] > 0)
            require(q["h"] == h and a["ok"] == good, case)
            require(q["layout"] or (initial and q["cyclic_only"]), case)
            meshes += good
            layouts += q["layout"]
            ok &= good and valid(q["mesh"]) and q["layout"]
        require(ok == r["ok"], case)
    require((layouts, meshes) == ((597, 591) if initial else (600, 600)), path)
    print(path, layouts, "stable layouts and", meshes, "valid ordinary meshes")


def controls(d):
    for name, seed in (("edits", None), ("independent", polygons.SEED), ("polygons", polygons.CONFIRMATION)):
        path = d/f"{name}.json"
        require(load(path)["seed"] == seed and extrusion(path, seed or polygons.SEED), path)
    directions(d)
    directions(d, "confirmation-directions.json", (polygons.CONFIRMATION,))
    for mode in ("dev", "reserved", "confirmation", "extra"):
        name = f"{mode}-native.json"
        seed = polygons.CONFIRMATION if mode == "confirmation" else polygons.SEED
        require(native(d/name, mode, seed), name)
        require(load(d/name)["rows"] == load(PREVIOUS/name)["rows"], name)
    for name in ("features.json", "feature-seeds.json"):
        require(load(d/name)["rows"] == load(PREVIOUS/name)["rows"], name)


def timings(d):
    cost(d)
    for name in ("paired", "paired-stations", "paired-stations-repeat", "paired-bent"):
        stations_run = name != "paired"
        data = load(d/f"{name}.json")
        require(data.get("stations", False) == stations_run, name)
        require(data.get("bend", 0.) == (.1 if name == "paired-bent" else 0.), name)
        require(data["old"] == load(d/"before-1.json")["sha256"] and
                data["new"] == load(d/"stations.json")["sha256"] != data["old"], name)
        fixtures = list(frames.cases() if stations_run else polygons.cases(False))
        for r, ident in zip(data["rows"], ids(stations_run)*12, strict=True):
            require(ident == r["id"] and r["old"]["x"] == r["new"]["x"] == fixtures[ident]["x"], name)
            for build in ("old", "new"):
                require(all(len(q["warm"]) == 5 and min(q["warm"]) > 0 for q in r[build]["ms"].values()), name)
        if stations_run:
            summarize(data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("directory", type=Path)
    parser.add_argument("--motion-only", action="store_true")
    args = parser.parse_args()
    d = args.directory
    motion(d)
    caps(d/"initial/caps.json", initial=True)
    caps(d/"caps.json")
    controls(d/"final")
    if not args.motion_only:
        require(len(load(d/"final/web.json")["rechecks"]) == 6, "narrow web")
        verify(d/"final/web.json")
        switches = load(d/"final/switches.json")
        require(switches["source_sha256"] ==
                load(d/"final/web.json")["rechecks"]["independent"]["after_sha256"], "switch source")
        require(switches["rows"] == load(PREVIOUS.parent/"narrow-web/switches.json")["rows"], "switches")
        timings(d)
    print("Sliding station checks passed")
