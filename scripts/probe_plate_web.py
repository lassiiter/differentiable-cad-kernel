"""Check limiting plate web and ties after an independent finish."""
import argparse
import json
from pathlib import Path
import tempfile

import solidgrad as dc
from validate_plate_finishes import GAPS, edit, good, header, plan, specs


def limits():
    for s in specs():
        r, outside, inside = s["q"][:3]
        for gap in GAPS:
            yield dict(s, xy=[10., r+outside+inside+gap]), gap, None
        # The front rail and the closest point of the opening are at
        # y=d and y=7-r-c, using only the finish that already exists.
        lo = 0. if s["rim_first"] else outside
        hi = 7.-r-(inside if s["rim_first"] else 0.)
        yield s, None, [8., .5*(lo+hi)]


def run(row, path):
    p = plan(row["spec"], row["pick"])
    if row["gap"] and row["gap"] > 0.:
        edit(row, p, (1., 1., 1.), path)
        row["ok"] = good(row["edits"][0])
        return
    t = p.initial_theta()
    for name, action in (("direct", lambda: p.export_step(t, path)),
                         ("capture", lambda: p.capture(t, circle_segments=48))):
        try:
            action()
        except dc.CadBuildError as exc:
            row[name] = str(exc)
        else:
            row[name] = "accepted"
    row["ok"] = all(row[k] != "accepted" for k in ("direct", "capture"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(**header(), rows=[])
    with tempfile.TemporaryDirectory() as tmp:
        for i, (s, gap, pick) in enumerate(limits()):
            row = dict(spec=s, gap=gap, pick=pick, edits=[], ok=False)
            data["rows"].append(row)
            try:
                run(row, Path(tmp)/"part.step")
            except Exception as exc:
                row["error"] = repr(exc)[:400]
            print(i, row["ok"], row.get("error", ""), flush=True)
            if i % 6 == 5:
                args.output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")
