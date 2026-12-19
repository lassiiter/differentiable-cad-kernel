"""Verify the placement matrix, active gradients, fitted exchange and controls."""

import argparse
from collections import Counter
from pathlib import Path

import numpy as np

from check_bore_study import require
from check_joined_bores import check_shape
from check_joined_torch import controls
from probe_joined_api import cases
from validate_joined_replay import load
from validate_joined_solver import STEPS, TOL
from validate_joined_stock import reference


def review(folder):
    before, after = (load(folder, name) for name in ("before", "after"))
    require(before["revision"] != after["revision"] and before["extension"] != after["extension"]
            and before["probe"] == after["probe"], "build")
    counts = Counter()
    fields, errors, metrics = [], [], []
    for case, old, new in zip(cases(), before["rows"], after["rows"], strict=True):
        require(case == old["case"] == new["case"], case)
        a, b = old["result"], new["result"]
        require("failure" not in b, b.get("failure"))
        mask = case["mask"]
        full = a["full"]["mesh"]
        require(a["compact"].get("mesh") == full if mask == 7 else
                "unsupported joined-bore operation" in a["compact"]["error"], case)
        expected = [i for i in range(12) if i not in (7, 8) and (i != 3 or case["scope"] != "plain")]
        if mask & 1:
            expected.append(7)
        if mask & 2:
            expected.append(8)
        if mask & 4:
            expected.extend([12, 13, 14])
        require(b["columns"] == a["columns"] == sorted(expected), "parameter order")
        require(b["base"]["mesh"] == full and b["base"]["signature"] == b["best"]["signature"], case)
        for state in ("base", "best"):
            r = b[state]
            require(r["mesh"] == r["explicit"] and max(r["fields"]) < 1e-7, case)
            require(np.shape(r["errors"]) == (len(expected), 4) and np.max(r["errors"]) < 1e-6, case)
            require(min(r["forward_s"], r["reverse_s"]) > 0, case)
            fields.append(r["fields"])
            errors.extend(r["errors"])
        fit = b["recovery"]
        history = fit["history"]
        err = abs(fit["x"][2]-(case["x"][2]+.137))
        require(fit["x"][:2]+fit["x"][3:] == case["x"][:2]+case["x"][3:], "priors")
        require(fit["error"] == err < .001 and fit["field"] < 1e-7
                and abs(fit["loss"]-err**2/2) < 1e-12, "height")
        require(0 < len(history) <= STEPS and abs(history[0]-.137**2/2) < 1e-12
                and min(history) == fit["loss"] < TOL, "convergence")
        volume = reference(case["scope"], fit["x"], case["shift"])["mm3"]
        check_shape(b["step"], volume, False, True)
        metrics.append([err, b["step"]["volume_rel"], b["step"]["max_mm"], b["step"]["center_mm"],
                        a["full"]["seconds"], b["capture_s"], fit["seconds"], b["peak_kib"]])
        counts.update(programs=1, old=int(mask == 7), iterations=len(history),
                      backtracks=fit["backtracks"], fitted=1, states=2)
    require(counts["programs"] == 128 and len(errors) == 3136, counts)
    print(counts)
    print("fields", np.max(fields, axis=0).tolist(), "columns", len(errors), np.max(errors, axis=0).tolist())
    for label, series in zip(("height", "volume", "trim", "center", "explicit_before_s", "capture_s",
                              "solver_s", "peak_kib"), zip(*metrics), strict=True):
        print(label, np.percentile(series, [0, 50, 95, 100]).tolist())
    return after


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--guards", type=Path, help="write summaries of rerun public web controls")
    args = parser.parse_args()
    data = review(args.folder)
    controls(args.folder, {"rows": [data]}, args.guards, bool(args.guards))
