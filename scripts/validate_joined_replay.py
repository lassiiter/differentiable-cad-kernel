"""Replay the exact signed edits and center-line rotations published in round 48."""

import argparse
from functools import partial
import json
import math
from pathlib import Path

from probe_joined_phase import cases
from validate_joined_caps import confirmation, programs, run
from validate_bore_web import reference

SOURCES = {"phase": cases, "fresh": programs, "fresh-confirm": confirmation}


def load(folder, name):
    return json.loads((folder / (name+".json")).read_bytes())


def archived(folder, name):
    source = load(folder, name)["rows"]
    rotation = {(r["id"], r["reverse"]): r for r in load(folder, "reuse")["rows"]}
    for row, old in zip((r for r in SOURCES[name]() if r["gap"] < 0), source, strict=True):
        if any(row[k] != old[k] for k in row):
            raise ValueError("archive inputs changed")
        edits = []
        for q in old["probes"]:
            for end in q["ends"]:
                x = row["x"].copy()
                x[q["parameter"]] += end["sign"]*q["h"]
                edits.append((x, not end["24"]["layout"], True))
        if name == "phase":
            match = rotation.get((row["id"], row["reverse"]), {})
            for q in match.get("probes", []):
                if "degrees" not in q:
                    continue
                angle = math.radians(row["angle"]+q["degrees"])
                d = -.95 if row["reverse"] else .95
                u, v = d*math.cos(angle), d*math.sin(angle)
                x = row["x"].copy()
                x[5:7], x[10:12] = [6.-u, 5.-v], [6.+u, 5.+v]
                edits.append((x, not q["24"]["same"], q["24"]["safe"]))
        # Unmodified base evaluated last after all valid and invalid edits.
        edits.append((row["x"], False, True))
        yield row, edits


def passed(q, safe, changed, volume):
    if not (q["us"] > 0 and q["fresh_us"] > 0 and q["fresh_changed"] == changed):
        return False
    if not safe:
        return q.get("error", "").startswith("Inverted(")
    if "error" in q:
        return False
    m = q["stats"]
    return (q["layout"] and q["vertices"] and q["cos"] > 0
            and m["open"] == m["overused"] == m["unmatched"] == 0
            and m["triangles"] == 2*m["unique"] and abs(m["volume"]/volume-1) < .01)


def evaluate(row, proc, inputs):
    edits = inputs[row["seed"], row["id"], row["reverse"]]
    trials = [[x[4:7], x[9:12]] for x, _, _ in edits[:-1]]
    print(json.dumps(dict(**row, path="", trials=trials)), file=proc.stdin, flush=True)
    result = row["result"] = json.loads(proc.stdout.readline())
    for n in ("24", "48"):
        if "capture_error" in result[n]:
            return False
        for q, (x, changed, safe) in zip(result[n]["edits"], edits, strict=True):
            volume = reference(row["scope"], x, row["shift"])["mm3"]
            if not passed(q, safe, changed, volume):
                return False
    return True


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("binary", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("source", choices=SOURCES)
    parser.add_argument("--archive", default=Path("docs/results/joined-caps"), type=Path)
    args = parser.parse_args()
    inputs = {(r["seed"], r["id"], r["reverse"]): edits for r, edits in archived(args.archive, args.source)}
    ok = run(args.binary, args.output, partial(evaluate, inputs=inputs), SOURCES[args.source])
    raise SystemExit(0 if ok else 1)
