"""Hold the cutter in world coordinates as the end plane rotates through it."""
import json
from pathlib import Path
import sys

import numpy as np

from models import environment, SCRATCH, serialize
from operations import attempt
from sector_bores import NAMES
from sector_crossing import check, LIMIT, SCALE
from trim_fields import check as fields


if __name__ == "__main__":
    out = Path(sys.argv[1])
    rows = []
    for angle in (90., 180., 227.5):
        c, s = np.cos(np.radians(angle)), np.sin(np.radians(angle))
        x = np.array([12., 7., 14., angle, .9, 9.5*c+.3*s, 9.5*s-.3*c])
        reverse = angle > 180
        for kind in ("tube", "blind"):
            row = attempt(lambda: check(kind, "end", x, reverse, SCRATCH/f"{out.stem}.step"))
            row.update(kind=kind, x=x, reverse=reverse, rim="end")
            row["fields"] = attempt(lambda: fields(row, 192, "incident"))
            row["ok"] = row["ok"] and row["fields"]["ok"]
            rows.append(row)
            print(kind, angle, [row.get(k, {}).get("ok")
                  for k in ("step", "mesh", "gradient", "boundary", "fields")], flush=True)
            data = dict(environment=environment(), parameters=NAMES, segments=192,
                        limits=LIMIT, scale=SCALE, cases=rows)
            out.write_text(json.dumps(data, indent=2, allow_nan=False, default=serialize)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in rows)))
