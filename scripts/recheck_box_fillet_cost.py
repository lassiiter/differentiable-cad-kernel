"""Repeat the largest capture and replay regressions from the 36-case run."""

import argparse
import hashlib
import json
from pathlib import Path

import solidgrad._solidgrad
from validate_box_fillets import cost, inputs, model


def repeat():
    for rep in range(4):
        for row in inputs("cost", False):
            if row["id"] in (5, 12) and row["method"] == "fillet":
                row["block"] = rep
                row["ok"] = cost(row, model(row["x"], row["method"]))
                yield row


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    path = parser.parse_args().output
    data = dict(sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                rows=list(repeat()))
    path.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["rows"])))
