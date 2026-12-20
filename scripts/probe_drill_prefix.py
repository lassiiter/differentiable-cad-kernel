"""Trace the seam normal of each tool after every successive cut."""

import argparse
import json
from pathlib import Path

from probe_drill_spin_normals import header, run


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(**header(), rows=[])
    for j in (80, 81, 82, 104, 105, 106, 32, 56):
        for length in range(1, 5):
            row = dict(id=j, length=length)
            try:
                row["probes"] = list(run(j, 48, length, True))
            except Exception as exc:
                row["error"] = repr(exc)[:300]
            data["rows"].append(row)
            print(j, length, [round(q["analytical"], 6) for q in row.get("probes", [])[::2]],
                  row.get("error", "")[:60], flush=True)
            args.output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")
