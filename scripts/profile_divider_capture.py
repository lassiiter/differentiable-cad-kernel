"""Compare capture, replay or STEP generation on two warm builds, alternating which process runs first."""

import argparse
from contextlib import ExitStack
import hashlib
import json
import os
from pathlib import Path
from statistics import median
import subprocess
import sys


def worker(stage, segments, staggered):
    import solidgrad._solidgrad
    from profile_loft_motion import measure
    from validate_divider import cases
    from validate_three_bores import model

    programs = []
    inputs = []
    stocks = list(cases(False))[:2]
    if staggered:
        from validate_staggered_motion import cases as roofs
        stocks = list(roofs())[7::8]  # Station 22 for both axes.
    for case in stocks:
        x = case["x"]
        p = model(x, case["order"])

        def capture(p=p, x=x):
            return p.capture(x, circle_segments=segments, height_segments=2)

        h = capture()
        inputs.append(dict(x=x, vertices=h.num_vertices, corners=h.num_corners))
        edited = x.copy()
        edited[3] += 1e-5
        programs.append({
            "capture": capture,
            "build_step": lambda p=p, x=x: p._rust.export_step_bytes(x),
            "replay": lambda h=h, u=edited: h.evaluate_frozen_f64_bytes(u),
            "normals": lambda h=h, u=edited: h.evaluate_frozen_normals_f64_bytes(u),
        }[stage])
    print(json.dumps(dict(sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                          inputs=inputs)), flush=True)
    for line in sys.stdin:
        fn = programs[int(line)]
        print(json.dumps(measure(lambda: None, lambda _: fn()), allow_nan=False), flush=True)


def compare(output, baseline, *, allow_remesh=False, stage="capture", segments=48, staggered=False):
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  stage=stage, segments=segments, height_segments=2, rows=[])
    if staggered:
        report["staggered"] = True
    with ExitStack() as stack:
        processes = {}
        for k, env in (("baseline", dict(os.environ, PYTHONPATH=str(baseline.resolve()))),
                       ("current", os.environ)):
            child = stack.enter_context(subprocess.Popen([sys.executable, __file__, "--worker", stage,
                                                          str(segments), str(int(staggered))],
                                                         stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                                         text=True, env=env))
            processes[k] = child
            report[k] = json.loads(child.stdout.readline())

        def inputs(name):
            rows = report[name]["inputs"]
            return [r["x"] for r in rows] if allow_remesh else rows

        if (report["baseline"]["sha256"] == report["current"]["sha256"] or
                inputs("baseline") != inputs("current")):
            raise ValueError("expected different builds with matched inputs")
        for batch in range(12):
            for axis in (0, 1):
                sequence = list(processes)
                if (batch+axis) % 2:
                    sequence.reverse()
                timings = {}
                for name in sequence:
                    child = processes[name]
                    print(axis, file=child.stdin, flush=True)
                    timings[name] = json.loads(child.stdout.readline())
                report["rows"].append(dict(batch=batch, axis=axis, ms=timings))
                output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    for axis in (0, 1):
        rows = [r["ms"] for r in report["rows"] if r["axis"] == axis]
        old, new = [[median(r[k]["warm"]) for r in rows] for k in processes]
        ratios = [b/a for a, b in zip(old, new, strict=True)]
        print(axis, median(old), median(new), median(ratios), min(ratios), max(ratios))


if __name__ == "__main__":
    if sys.argv[1:2] == ["--worker"]:
        worker(sys.argv[2], int(sys.argv[3]), sys.argv[4:5] == ["1"])
    else:
        parser = argparse.ArgumentParser()
        parser.add_argument("output", type=Path)
        parser.add_argument("baseline", type=Path)
        parser.add_argument("--stage", choices=["capture", "build_step", "replay", "normals"], default="capture")
        parser.add_argument("--segments", type=int, choices=[24, 48], default=48)
        parser.add_argument("--staggered", action="store_true", help="Use both staggered station 22 placements")
        parser.add_argument("--allow-remesh", action="store_true",
                            help="Match stock inputs only and report both resulting mesh sizes")
        args = parser.parse_args()
        compare(args.output, args.baseline, allow_remesh=args.allow_remesh,
                stage=args.stage, segments=args.segments, staggered=args.staggered)
