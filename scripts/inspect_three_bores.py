"""Check ordinary f32 meshes, rim sharing and seed provenance for every order."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess

from validate_three_bores import cases, model


def check(row, binary):
    x = row["x"]
    p = model(x, row["order"])
    data = subprocess.run([binary], input=json.dumps(dict(x=x, spec=p.spec_json))+"\n",
                          text=True, capture_output=True, check=True)
    result = json.loads(data.stdout)
    row["result"] = result
    return (result.get("loops") == 2 and result.get("stations") == 0
            and [r["segments"] for r in result["rows"]] == [24, 48]
            and all(r["paired"] and r["same_buffers"] and r["disagree"] == 0
                    and r["min_area_mm2"] > 0 and r["shared"] == 3*384 + 4*r["segments"]
                    and "seeding" in r and r["seeding"]["probes"] == r["seeding"]["fallback"] == 0
                    for r in result["rows"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--binary", type=Path, default=Path("target/release/examples/inspect_square_pair"))
    parser.add_argument("--reserved", action="store_true")
    args = parser.parse_args()
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(args.binary.read_bytes()).hexdigest(), rows=[])
    for row in cases("reserved" if args.reserved else "dev"):
        try:
            row["ok"] = check(row, args.binary)
        except Exception as exc:
            row.update(ok=False, error=repr(exc)[:400])
        report["rows"].append(row)
        args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
        print(row["id"], row["order"], row["ok"], flush=True)
    raise SystemExit(int(not all(row["ok"] for row in report["rows"])))
