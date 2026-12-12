"""Validate OCCT to native to OCCT exchange on independent cavity fixtures."""
from hashlib import sha256
from pathlib import Path
import json
import re
import sys

import cadquery as cq

from models import SCRATCH, environment, exact, serialize
from operations import attempt, physical
from fixtures import boundary


def check(source, dest):
    before = cq.importers.importStep(str(source)).val()
    assert before.isValid() and len(before.Solids()) == 1
    raw = dest.read_text()
    zeros = sum(float(value) == 0 for value in re.findall(
        r"= VECTOR\([^;]+?,\s*([-+.0-9Ee]+)\);", raw))
    row = dict(zero_vectors=zeros, digest=sha256(dest.read_bytes()).hexdigest(), ok=False,
               expected=exact(before), expected_area=before.Area(), expected_shells=len(before.Shells()))
    parts = cq.importers.importStep(str(dest)).vals()
    after = cq.Compound.makeCompound(parts)
    row.update(valid=after.isValid(), solids=len(after.Solids()), shells=len(after.Shells()))
    if row["valid"] and row["solids"] == 1 and row["shells"] == row["expected_shells"]:
        row.update(physical(exact(after), after.Area(), row["expected"], row["expected_area"], "step"))
        row.update(forward=boundary(before, after), reverse=boundary(after, before))
        row["ok"] &= zeros == 0 and max(row[k]["max_mm"] for k in ("forward", "reverse")) < 1e-6
    return row


if __name__ == "__main__":
    folder, out = map(Path, sys.argv[1:])
    data = dict(environment=environment(), cases={})
    for name in ("block", "sphere", "torus", "cylinder", "bore", "multiple", "mixed"):
        file = name+".step"
        row = attempt(lambda: check(SCRATCH/"void_reference"/file, folder/file))
        data["cases"][name] = row
        print(name, row["ok"], row.get("zero_vectors"), row.get("valid"), row.get("error"),
              row.get("exception", "")[:80], flush=True)
        out.write_text(json.dumps(data, indent=2, allow_nan=False, default=serialize)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"].values())))
