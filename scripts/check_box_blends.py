"""Audit the original blend screen, including all reported failures."""

import argparse
import itertools
import json
from pathlib import Path

import numpy as np

from check_bore_study import require
from probe_box_blends import analytic, PARAMETERS, SIZE
from validate_opening_replay import valid


def check(folder):
    data, steps = [json.loads((folder/(name+".json")).read_bytes()) for name in ("before", "steps-before")]
    for k in ("revision", "sha256", "dimensions_mm"):
        require(data[k] == steps[k], k)
    require(data["dimensions_mm"] == list(SIZE), "stock")
    scopes = ("one", "vertical", "all")
    cases = itertools.product(("fillet", "chamfer"), scopes, PARAMETERS)
    refused = {("chamfer", "vertical", 1.25), ("chamfer", "vertical", 3.9), ("chamfer", "all", 3.9)}
    for r, key in zip(data["rows"], cases, strict=True):
        kind, scope, d = key
        require((r["kind"], r["scope"], r["size_mm"]) == key, key)
        ref, step = r["occt"], r["step"]
        faces = {"one": 7, "vertical": 10, "all": 26}[scope]
        require(ref["valid"] and ref["faces"] == faces and len(ref["slopes_mm2"]) == 2, key)
        slope = ref["slopes_mm2"][-1]
        v = analytic(kind, scope, d)
        if v is not None:
            slope = analytic(kind, scope, d+1e-20j).imag/1e-20
            require(abs(v/ref["mm3"]-1) < 1e-8 and abs(r["analytic"]["derivative_mm2"]-slope) < 1e-9, key)
        require(all(abs(g/slope-1) < 1e-6 for g in ref["slopes_mm2"]), key)
        if key == ("chamfer", "all", 3.9):
            require(not step["ok"] and "invalid geometry" in step["error"], key)
        else:
            expected = {"one": 1542, "vertical": 6150}.get(scope, faces) if kind == "chamfer" else faces
            require(step["ok"] and step["valid"] and step["faces"] == expected
                    and abs(step["mm3"]/ref["mm3"]-1) < 1e-6
                    and np.linalg.norm(np.subtract(step["center_mm"], ref["center_mm"])) < 1e-5, key)
        for n in ("24", "48"):
            q = r[n]
            if key in refused:
                require(not q["ok"] and "invalid geometry" in q["error"], (key, n))
                continue
            require(valid(q["mesh"]) and valid(q["rounded"]) and q["seeding"]["local_probe_steps"] == 1
                    and q["seeding"]["full_fallback_params"] == 0, (key, n))
            err = abs(q["derivative_mm2"]/slope-1)
            expected = kind != "fillet" or scope != "all" or (n == "48" and d > .25)
            volume_ok = abs(q["mesh"]["signed_mm3"]/ref["mm3"]-1) < .01
            require(volume_ok == (key != ("fillet", "all", 3.9) or n == "48") and q["ok"] == expected
                    and (err < .01) == expected and abs(q["derivative_rel"]-err) < 1e-10, (key, n))
        require(r["ok"] == (step["ok"] and r["48"]["ok"]), key)
    failures = {("vertical", 1.25, 1e-6), ("vertical", 3.9, 1e-6), ("vertical", 3.9, -1e-6)}
    for row, (scope, d) in zip(steps["rows"], itertools.product(scopes, PARAMETERS), strict=True):
        require((row["scope"], row["size_mm"]) == (scope, d), row)
        for trial, h in zip(row["trials"], (0., 1e-6, -1e-6, 5e-6, -5e-6), strict=True):
            bad = (scope, d, h) in failures or (scope, d) == ("all", 3.9)
            require(trial["delta_mm"] == h and trial["ok"] != bad, trial)
            if bad:
                require("invalid geometry" in trial["error"], trial)
    print("Verified 18 references, 17 STEP imports, 30 gradient calls and 45 unseeded trials.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    check(parser.parse_args().folder)
