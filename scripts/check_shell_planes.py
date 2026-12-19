"""Verify both retained shell paths and report failures of the separate FD control."""

import argparse
import json
from pathlib import Path

from check_bore_study import require
from check_shell_faces import check as check_fixed
from validate_opening_replay import valid
from validate_shell_faces import FACES
from validate_shell_pose import cases, SEED


def check(directory):
    builds = {}
    for step in ("1e-6", "1e-4", "1e-8"):
        folder = directory/"after"/step
        for name in ("dev", "reserved"):
            reserved = name == "reserved"
            check_fixed(folder, reserved, analytical=True)

            def load(phase, suffix):
                path = directory/phase/step/(name+suffix+".json")
                data = json.loads(path.read_text())
                require(data["probe_h"] == float(step), path)
                require(data["sha256"] == builds.setdefault(phase, data["sha256"]), path)
                if suffix == "-pose":
                    require(data["seed"] == (SEED if reserved else None), path)
                if suffix in ("-control", "-replay"):
                    require(data["retain_for_grad"] == (suffix == "-replay"), path)
                return data["rows"]

            for suffix in ("", "-replay", "-pose"):
                after = load("after", suffix)
                before = load("before", suffix)
                reference = directory/"after"/"1e-6"/(name+suffix+".json")
                require(after == json.loads(reference.read_text())["rows"], (step, name, suffix))
                for row, old in zip(after, before, strict=True):
                    require(row["id"] == old["id"] and row["x"] == old["x"], (suffix, row["id"]))
                    require(row["ok"] and row["seeding"]["local_probe_steps"] == 0
                            and row["seeding"]["full_fallback_params"] == 0, (name, suffix, row["id"]))
                    require(old["seeding"]["local_probe_steps"] == (9 if suffix == "-pose" else 4),
                            ("baseline", name, suffix, row["id"]))
            after = load("after", "-pose")
            for i, (row, x) in enumerate(zip(after, cases(reserved), strict=True)):
                require(row["id"] == i and row["x"] == x and row["face"] == FACES[i % 6], i)
                require(row["accuracy"] and valid(row["mesh"]) and row["signed_edits"] == 36, i)
                require(row["volume_rel"] < 1e-6 and max(row["motion"].values()) < 1e-6, i)
                for key in ("step", "edit"):
                    test = row[key]
                    require(test["valid"] and test["volume_rel"] < 1e-6 and test["center_mm"] < 1e-5, i)
                for key in ("position_reverse", "normal_reverse", "volume_gradient"):
                    require(len(row[key]) == 9, i)
            control = load("after", "-control")
            require(control == load("before", "-control") and len(control) == 12, name)
            for row, retained in zip(control, load("after", "-replay"), strict=True):
                require(all(row[k] == retained[k] for k in ("id", "x", "pose", "edits", "corner_mm")), name)
            print(step, name, "pose passed", len(after), "unretained control", sum(r["ok"] for r in control), "/ 12")
    require(builds["before"] != builds["after"], "identical binary")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("directory", type=Path)
    check(parser.parse_args().directory)
