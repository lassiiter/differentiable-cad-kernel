"""Validate ordinary mesh topology and inspect derivative sources on paired cuts."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess

from validate_paired_squares import model


def valid(result):
    return (result.get("loops") == 2 and result.get("stations") == 376
            and [r["segments"] for r in result["rows"]] == [24, 48]
            and all(r["paired"] and r["same_buffers"] and r["disagree"] == 0
                    and r["min_area_mm2"] > 0 and r["shared"] == 384 + 4*r["segments"]
                    and "seeding" in r and r["seeding"]["probes"] == r["seeding"]["fallback"] == 0
                    for r in result["rows"]))


def run(output, binary):
    folder = output.parent
    rows = []
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(binary.read_bytes()).hexdigest(), rows=rows)
    for group in ("dev", "reserved", "spacing"):
        cases = json.loads((folder/(group+".json")).read_text())["rows"]
        for i, case in enumerate(cases):
            if group == "spacing" and "step_error" in case:
                continue
            x = case["x"]
            p = model(x, case.get("reverse", False))
            try:
                data = subprocess.run([binary], input=json.dumps(dict(x=x, spec=p.spec_json))+"\n",
                                      text=True, capture_output=True, check=True)
                result = json.loads(data.stdout)
            except Exception as exc:
                result = dict(error=repr(exc)[:400])
            rows.append(dict(group=group, index=i, result=result, ok=valid(result)))
            output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
        tested = [r for r in rows if r["group"] == group]
        print(group, sum(r["ok"] for r in tested), "/", len(tested), flush=True)
    # Spacing probes include cases outside the supported motion protocol.
    main = [r for r in rows if r["group"] != "spacing"]
    return int(len(main) != 38 or not all(r["ok"] for r in main))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--binary", type=Path, default=Path("target/release/examples/inspect_square_pair"))
    args = parser.parse_args()
    raise SystemExit(run(args.output, args.binary))
