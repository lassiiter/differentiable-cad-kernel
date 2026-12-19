"""Check the solids on both sides of the aligned cap generator."""

import argparse
import json
from pathlib import Path
import tempfile

from validate_cross_drill import header, run


def cases():
    for y in (1.5, -1.5):
        for direction in (1, -1):
            for delta in (-5e-6, -1e-6, 1e-6, 5e-6):
                yield y, direction, 0., 1.5+delta


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(**header(), rows=[])
    with tempfile.TemporaryDirectory() as folder:
        for config in cases():
            row = run(Path(folder)/"part.step", *config)
            data["rows"].append(row)
            print(config, *[row[k].get("ok") for k in ("occt", "direct", "24", "48")], flush=True)
            args.output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")
