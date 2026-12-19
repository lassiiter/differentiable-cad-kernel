"""Validate ordinary mesh topology and inspect derivative sources on paired cuts."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess

from validate_paired_squares import model


def valid(result, mixed, bores):
    stations, rim = (188, 576) if mixed else (376, 384)
    if bores:
        stations, rim = 0, 768
    return (result.get("loops") == 2 and result.get("stations") == stations
            and [r["segments"] for r in result["rows"]] == [24, 48]
            and all(r["paired"] and r["same_buffers"] and r["disagree"] == 0
                    and r["min_area_mm2"] > 0 and r["shared"] == rim + 4*r["segments"]
                    and "seeding" in r and r["seeding"]["probes"] == r["seeding"]["fallback"] == 0
                    for r in result["rows"]))


def run(output, binary, mixed, bores, *, spacing=True, confirmation=False, audit=False):
    folder = output.parent
    rows = []
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(binary.read_bytes()).hexdigest(), rows=rows)
    groups = ["dev", "reserved"]
    if spacing:
        groups.append("spacing")
    if confirmation:
        groups.append("confirmation")
    if audit:
        groups.append("audit")
    for group in groups:
        cases = json.loads((folder/(group+".json")).read_text())["rows"]
        for i, case in enumerate(cases):
            if group == "spacing" and "step_error" in case:
                continue
            x = case["x"]
            disk = case.get("disk")
            if (disk in (0, 1)) != mixed or (disk == "both") != bores:
                raise ValueError("input does not match the selected tool pair")
            p = model(x, case.get("reverse", False), disk=disk)
            try:
                data = subprocess.run([binary], input=json.dumps(dict(x=x, spec=p.spec_json))+"\n",
                                      text=True, capture_output=True, check=True)
                result = json.loads(data.stdout)
            except Exception as exc:
                result = dict(error=repr(exc)[:400])
            rows.append(dict(group=group, index=i, result=result, ok=valid(result, mixed, bores)))
            output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
        tested = [r for r in rows if r["group"] == group]
        print(group, sum(r["ok"] for r in tested), "/", len(tested), flush=True)
    # Spacing probes include cases outside the supported motion protocol.
    main = [r for r in rows if r["group"] != "spacing"]
    expected = (76 if mixed else 38) + 32*(confirmation+audit)
    return int(len(main) != expected or not all(r["ok"] for r in main))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--binary", type=Path, default=Path("target/release/examples/inspect_square_pair"))
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--mixed", action="store_true")
    mode.add_argument("--bores", action="store_true")
    args = parser.parse_args()
    raise SystemExit(run(args.output, args.binary, args.mixed, args.bores))
