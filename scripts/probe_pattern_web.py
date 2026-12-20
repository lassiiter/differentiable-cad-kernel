"""Clearance and equidistant selection on sharp and rounded three-hole stock."""
import argparse
import json
import math
from pathlib import Path
import tempfile

import solidgrad as dc
from validate_pattern_rims import edit, header, plan, plate, specs


def limits():
    for s in specs():
        j = s["pick"]
        k = (j+1)%3
        r, radius, c = (s["q"][i] for i in (j, k, 3))
        a, b = s["centers"][j], s["centers"][k]
        d = math.dist(a, b)
        def along(length):
            return [x+(y-x)*length/d for x, y in zip(a, b, strict=True)]
        for gap in plate.GAPS:
            stock = [list(xy) for xy in s["centers"]]
            stock[j][1] = 15.-(r+c+gap) if j == 2 else r+c+gap
            yield dict(s, centers=stock), "stock", gap
            holes = [list(xy) for xy in s["centers"]]
            holes[k] = along(r+radius+c+gap)
            yield dict(s, centers=holes), "bore", gap
        yield dict(s, near=along((d+r-radius)/2.)), "tie", None


def test(row, path):
    s = row["spec"]
    p = plan(s)
    if row["gap"] and row["gap"] > 0.:
        edit(row, p, (1.,)*4, path)
        row["ok"] = plate.good(row["edits"][0])
        return
    t = p.initial_theta()
    for key, action in (("direct", lambda: p.export_step(t, path)),
                        ("capture", lambda: p.capture(t, circle_segments=48))):
        try:
            action()
        except dc.CadBuildError as exc:
            row[key] = str(exc)
        else:
            row[key] = "accepted"
    term = "ambiguous" if row["kind"] == "tie" else "reaches"
    row["ok"] = row["direct"] == row["capture"] and term in row["direct"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(**header(), rows=[])
    with tempfile.TemporaryDirectory() as tmp:
        for i, (s, kind, gap) in enumerate(limits()):
            row = dict(spec=s, kind=kind, gap=gap, edits=[], ok=False)
            data["rows"].append(row)
            try:
                test(row, Path(tmp)/"plate.step")
            except Exception as exc:
                row["error"] = repr(exc)[:320]
            print(i, row["ok"], kind, gap, row.get("error", row.get("direct", "")), flush=True)
            if i%11 == 10:
                args.output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")
