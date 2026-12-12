"""Check native re-export in OCCT and track circle fragmentation and mass drift."""
import hashlib
import json
from pathlib import Path
import re
import sys

import cadquery as cq

from far_profiles import OUT, environment, finite


def inspect(f):
    data = f.read_bytes()
    q = dict(sha=hashlib.sha256(data).hexdigest(),
             circles=len(re.findall(rb"=\s*CIRCLE\(",data)),
             edges=len(re.findall(rb"=\s*EDGE_CURVE\(",data)))
    try:
        a = cq.Compound.makeCompound(cq.importers.importStep(str(f)).vals())
        q.update(valid=a.isValid(), solids=len(a.Solids()), volume=a.Volume())
    except Exception as exc:
        q["error"] = repr(exc)
    return q


def main(version):
    report = json.loads((OUT/f"assembly_audit{version}.json").read_bytes())["far"]
    cases = []
    for k, q in report.items():
        if k.startswith("placed"):
            continue
        before = inspect(Path("target/occt_inner/far_step167")/k)
        after = inspect(Path(f"target/occt_inner/far_export{version}")/k)
        drift = [b["volume"]-a["volume"] for a,b in zip(q["trials"],q["again"]["trials"],strict=True)]
        cases.append(dict(file=k,before=before,after=after,delta=drift))
    assert len(cases)==100
    (OUT/f"assembly_cycle{version}.json").write_text(json.dumps(
        dict(environment=environment(),cases=finite(cases)),indent=2,allow_nan=False)+"\n")
    for group in ("fit", "cq", "move", "shift"):
        rows = [r for r in cases if r["file"].startswith(group)]
        for stage in ("before", "after"):
            print(group,stage,len(rows),sum(bool(r[stage].get("valid")) for r in rows),
                  sum(r[stage].get("volume",0)>0 for r in rows),
                  max(r[stage]["circles"] for r in rows))
        print("drift",max(abs(v) for r in rows for v in r["delta"]))


if __name__ == "__main__":
    main(int(sys.argv[1]))
