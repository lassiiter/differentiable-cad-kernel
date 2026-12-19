"""Fresh stock layout and quarter-circle sampling boundary ahead of stock replay."""

import argparse
import hashlib
import json
import math
from pathlib import Path
import subprocess

from probe_joined_outer_arcs import inspect
from probe_joined_phase import cases


def inputs():
    for row in cases():
        if row["angle"] != 1.875 or row["reverse"]:
            continue
        edits = [(i, row["x"][i]+1e-4) for i in range(3+(row["scope"] != "plain"))]
        if row["scope"] in ("one", "vertical"):
            critical = .001/(1-math.cos(math.pi/80))
            edits.extend((3, critical+h) for h in (-1e-5, 1e-5))
        yield row, edits


def run(path, output):
    def read(row):
        print(json.dumps(dict(**row, path="", read_back=True)), file=proc.stdin, flush=True)
        return json.loads(proc.stdout.readline())

    rows = []
    with subprocess.Popen([path.resolve()], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True) as proc:
        for row, edits in inputs():
            base = read(row)
            probes = []
            for i, value in edits:
                x = row["x"].copy()
                x[i] = value
                edited = read(dict(row, x=x))
                probe = dict(parameter=i, value=value)
                for n in ("24", "48"):
                    m, b = edited[n], base[n]
                    q = probe[n] = dict(vertices=len(m["xyz"])//3, base=len(b["xyz"])//3,
                                        same=m["indices"] == b["indices"] and m["faces"] == b["faces"],
                                        open=m["open"], overused=m["overused"])
                    if i == 3 and row["scope"] in ("one", "vertical"):
                        q["caps"] = inspect(dict(row, x=x), m, n, b)["caps"]
                probes.append(probe)
            rows.append(dict(**row, probes=probes))
        proc.stdin.close()
        if proc.wait():
            raise RuntimeError("stock worker failed")
    data = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                sha256=hashlib.sha256(path.read_bytes()).hexdigest(), rows=rows)
    output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("binary", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    run(args.binary, args.output)
