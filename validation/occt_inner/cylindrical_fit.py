"""Paired native fits at identical resolution with and without arc integration."""
import json
from pathlib import Path
import sys

import numpy as np

from cylindrical_moments import observe
from models import SCRATCH, environment, serialize
from operations import attempt
from port_fit import compare
from window_fit import program, solve_model, BOUNDS, STARTS, EDIT, PARAM, SCALE, ref


def run(start, target, method, path):
    model = program(start)
    # No calls to a reference evaluator are possible on the native optimization path.
    callback = observe if method == "arc" else None
    row = solve_model(model, start, target, None, BOUNDS, 192, measurement=callback)
    for key, x in [("fit", row["prediction"]), ("edit", row["prediction"]+EDIT)]:
        row[key] = compare(model, x, path, ref)
        row["ok"] &= row[key]["ok"]
    return row


if __name__ == "__main__":
    out = Path(sys.argv[1])
    source = json.loads((out.parent/"window_fit98.json").read_text())
    assert source["environment"]["sha256"] == environment()["sha256"]
    assert source["parameters"] == PARAM and source["bounds"] == list(BOUNDS)
    assert source["scale"] == SCALE.tolist()
    target = np.array(source["target"])
    cases = []
    for method in ("arc", "chord"):
        for start in STARTS:
            r = attempt(lambda: run(start, target, method, SCRATCH/f"{out.stem}.step"))
            r.update(start=start, method=method)
            if "prediction" in r:
                r["error"] = abs(r["prediction"]-source["withheld"])
                r["ok"] &= bool((r["error"] < (1e-5 if method == "arc" else .05)).all())
            cases.append(r)
            print(method, r["ok"], r.get("nfev"), r.get("error", r.get("exception")), flush=True)
            data = dict(environment=environment(), source="window_fit98.json", segments=192,
                        parameters=PARAM, bounds=BOUNDS, scale=SCALE, target=target, cases=cases)
            out.write_text(json.dumps(data, indent=2, default=serialize, allow_nan=False)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in cases)))
