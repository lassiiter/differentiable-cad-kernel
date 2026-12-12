"""Fresh vs frozen velocities and projected VJPs on solid and hollow notches."""
import json
from pathlib import Path
import sys

from notch_sweep import TRIALS
from port_notch import PARAM, build, attempt, environment, serialize
from trim_fields import check_model, LIMIT, SEED


if __name__ == "__main__":
    out = Path(sys.argv[1])
    data = dict(environment=environment(), parameters=PARAM, seed=SEED, limit=LIMIT,
                segments=192, cases={})
    for i, z in enumerate([[18., 2.25, 2.5, 10.], *TRIALS]):
        for kind in ("solid", "hollow"):
            case = dict(kind=kind, x=z)
            row = attempt(lambda: check_model(case, 192, "duplicates", build(kind, z, True), PARAM))
            row.update(case)
            key = f"{kind}{i}"
            data["cases"][key] = row
            print(key, row["ok"], row.get("counts"), row.get("exception", ""),
                  [p.get("exception", p.get("projection_error")) for p in row.get("probes", [])
                   if not p["ok"]][:2], flush=True)
            out.write_text(json.dumps(data, indent=2, allow_nan=False, default=serialize)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"].values())))
