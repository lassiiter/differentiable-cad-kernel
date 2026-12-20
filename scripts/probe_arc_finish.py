"""Expand one rim near a physical quarter arc on a drilled rounded plate."""
import argparse
from itertools import product
import json
from pathlib import Path
import tempfile
import solidgrad as dc
import validate_corner_trims as trim


def cases():
    for angle, style, gap in product((30., 45., 60.), ("fillet", "chamfer"), (.1, .001, .00001, 0., -.001)):
        yield dict(q=[1., 3., -1.6, .4-gap, 0., 0.], z=10., style=style, ray=[3., angle, 0],
                   four=False, pick=0, reverse=False), gap


def positive(reserved=False):
    return (s for s, gap in cases() if gap > 0.)


def steps(s):
    h = min(1e-5, (.4-s["q"][3])/10.)
    return h, h/2.


# Post-development sensitivity check. Keep the original probes and failures.
SWEEP = tuple(2e-6/2**i for i in range(7))


def run(row, path, motion, sweep=False):
    s = row["spec"]
    p = trim.plan(s)
    if motion or sweep:
        try:
            trim.plate.motion(row, p, target=trim.target, reference=trim.reference,
                              names=trim.NAMES, mix=trim.MIX, steps=SWEEP if sweep else steps(s))
        except Exception as exc:
            row.update(ok=False, error=repr(exc)[:300])
    elif row["gap"] > 0.:
        try:
            trim.edit(row, p, trim.EDITS[0], path)
            row["ok"] = trim.plate.good(row["edits"][0])
        except Exception as exc:
            row["error"] = repr(exc)[:300]
    else:
        for k, method in (("capture", lambda: p.capture(s["q"], circle_segments=48)),
                          ("direct", lambda: p.export_step(s["q"], path))):
            try:
                method()
                row[k] = "accepted"
            except dc.SolidGradError as exc:
                row[k] = str(exc)
        row["ok"] = "reaches the stock perimeter" in row["direct"] == row["capture"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--motion", action="store_true")
    mode.add_argument("--sweep", action="store_true")
    args = parser.parse_args()
    data = dict(**trim.header(), rows=[])
    with tempfile.TemporaryDirectory() as tmp:
        for s, gap in cases():
            if (args.motion and gap <= 0.) or (args.sweep and gap != 1e-5):
                continue
            row = dict(spec=s, gap=gap, ok=False, edits=[])
            run(row, Path(tmp)/"cut.step", args.motion, args.sweep)
            data["rows"].append(row)
            print(s["ray"][1], s["style"], gap, row["ok"], row.get("error", ""), flush=True)
            args.output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")
