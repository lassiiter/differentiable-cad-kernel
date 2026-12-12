"""Rebuild recovered dimensions as native STEP, then measure via OCCT."""
import hashlib
import json
from pathlib import Path
import sys

import cadquery as cq

from far_profiles import OUT, environment, finite, program, reference


def rebuild(trial, t, path):
    dims = trial["steps"][-1]["x"]
    kind = trial["kind"]
    ctrl = reference(kind, dims)
    model = program(kind, t, trial["start"])
    model.export_step(dims, path)
    loaded = cq.importers.importStep(str(path)).vals()
    shape = cq.Compound.makeCompound(loaded)
    result = dict(t=t, sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                  valid=shape.isValid(), solids=len(shape.Solids()), faces=len(shape.Faces()),
                  volume=shape.Volume(), expected=ctrl.Volume(), goal=trial["target"][2])
    if result["valid"] and result["solids"] == 1:
        local = shape.translate((-t, 2*t, -3*t))
        # Check each vertex against the entire opposite face set, both ways.
        def gap(a, b):
            shell = cq.Compound.makeCompound(b.Faces())
            return max(v.distance(shell) for v in a.Vertices())
        result.update(local_volume=local.Volume(), distance=[gap(local, ctrl), gap(ctrl, local)])
    return result


def main(version):
    fit = (OUT/f"far_fit{version}.json").read_bytes()
    root = Path(f"target/occt_inner/far_step{version}")
    root.mkdir(parents=True, exist_ok=True)
    trials = []
    for i, trial in enumerate(json.loads(fit)["trials"]):
        for t in sorted({0., trial["t"]}):
            try:
                row = rebuild(trial, t, root/f"fit{i}_{int(t)}.step")
            except Exception as e:
                row = dict(t=t, exception=repr(e))
            trials.append(dict(index=i, kind=trial["kind"], **row))
    print(len(trials), sum(q.get("valid", False) and q["solids"] == 1 for q in trials))
    (OUT/f"far_step{version}.json").write_text(json.dumps(
        dict(environment=environment(), fit=hashlib.sha256(fit).hexdigest(), trials=finite(trials)),
        indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main(int(sys.argv[1]))
