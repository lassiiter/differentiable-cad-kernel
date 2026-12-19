"""Run shell sweeps in one Python process per binary, including the full-probe control."""

import argparse
import json
from pathlib import Path
import runpy
import sys


def run(script, path, *args):
    saved = sys.argv
    sys.argv = [str(Path(__file__).with_name(script+".py")), str(path), *args]
    try:
        runpy.run_path(sys.argv[0], run_name="__main__")
    except SystemExit as exc:
        if exc.code not in (0, 1):
            raise
        data = json.loads(path.read_text())
        print(path, sum(row["ok"] for row in data["rows"]), "/", len(data["rows"]), flush=True)
        return exc.code == 0
    finally:
        sys.argv = saved


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    passed = True
    for step in ("1e-4", "1e-6", "1e-8"):
        folder = args.directory/step
        folder.mkdir(parents=True, exist_ok=True)
        for name, option in (("dev", []), ("reserved", ["--reserved"])):
            flags = ["--probe-h", step, *option]
            for script, suffix, extra in (
                ("validate_shell_faces", "", []),
                ("probe_shell_replay", "-replay", ["--retain-for-grad"]),
                ("probe_shell_replay", "-control", []),
                ("validate_shell_pose", "-pose", []),
            ):
                passed &= run(script, folder/(name+suffix+".json"), *flags, *extra)
    raise SystemExit(int(not passed))
