"""Fresh vs frozen velocities and projected VJPs on curved mug handles."""
import json
from pathlib import Path
import sys

from mug import TRIALS, PARAM, build, attempt, environment, serialize
from trim_fields import check_model, LIMIT, SEED


if __name__ == "__main__":
    out = Path(sys.argv[1])
    mode = "roundoff" if "--roundoff" in sys.argv else "duplicates"
    data = dict(mode=mode, environment=environment(), parameters=PARAM, seed=SEED, limit=LIMIT,
                segments=192, cases={})
    for kind in [k for k in sys.argv[2:] if k != "--roundoff"] or TRIALS:
        z = TRIALS[kind]
        case = dict(kind=kind, x=z)
        row = attempt(lambda: check_model(case, 192, mode, build(kind, z, True), PARAM))
        row.update(case)
        key = kind
        data["cases"][key] = row
        print(key, row["ok"], row.get("counts"), row.get("exception", ""),
              [p.get("exception", p.get("projection_error")) for p in row.get("probes", [])
               if not p["ok"]][:2], flush=True)
        out.write_text(json.dumps(data, indent=2, allow_nan=False, default=serialize)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"].values())))
