"""Audit the all-edge baseline, including the rotated edge-collapse cases."""

import argparse
import json
from pathlib import Path

import numpy as np

from check_bore_study import require
from check_selective_chamfers import reference_ok
from probe_all_chamfers import cases, predicted, RESOLUTIONS
from validate_opening_replay import valid


def baseline(data):
    imports = gradients = refusals = 0
    for i, (r, (x, refuse)) in enumerate(zip(data["rows"], cases(), strict=True)):
        require(r["id"] == i and r["x"] == x and r["refuse"] == refuse and "error" not in r, i)
        if refuse:
            accepted = i in (28, 29)
            for name in ("step", "capture"):
                q = r[name]
                require(q["ok"] != accepted and (q.get("accepted") if accepted else q["error"]), i)
            require(r["ok"] != accepted, i)
            if accepted:
                require(r["step"]["valid"] == (i == 29) and r["capture"]["mesh"]["closed"] == (i == 28), i)
            else:
                refusals += 1
            continue
        rejected = i in (2, 7, 12, 17)
        for label, shift in (("nominal", 0.), ("edited", -.01)):
            y = x.copy()
            y[3] += shift
            target = predicted(y)
            q = r[label]
            require(all(np.allclose(q["expected"][k], v, atol=1e-10, rtol=1e-11)
                        for k, v in target.items()), i)
            require(q["occt"]["ok"] and reference_ok(q["occt"], target), i)
            step = q["dcad"]
            if rejected:
                require(not step["ok"] and "invalid geometry" in step["error"], i)
            else:
                require(step["ok"] and reference_ok(step, target), i)
                imports += 1
        for n in RESOLUTIONS:
            q = r[str(n)]
            require(not q["ok"], (i, n))
            if rejected:
                require("invalid geometry" in q["error"], i)
                continue
            target = predicted(x)
            g = np.array(target["gradient"])
            require(valid(q["mesh"]) and valid(q["rounded"]) and q["seeding"]["local_probe_steps"] == 9
                    and max(abs(q["gradient"]-g)/np.maximum(1., abs(g))) < 1e-6
                    and abs(q["mesh"]["signed_mm3"]/target["mm3"]-1) < 1e-8, (i, n))
            gradients += 1
        require(not r["ok"], i)
    print(imports, "STEP imports,", gradients, "numerical gradients,", refusals, "safe refusals")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("report", type=Path)
    baseline(json.loads(parser.parse_args().report.read_bytes()))
