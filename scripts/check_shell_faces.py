"""Check completeness and numerical gates in one pair of shell reports."""

import argparse
import json
from pathlib import Path

from check_bore_study import require
from validate_opening_replay import valid
from validate_shell_faces import FACES, SEED, stocks


def check(folder, reserved, analytical):
    name = "reserved" if reserved else "dev"
    data, replay = [json.loads((folder/(name+suffix+".json")).read_text())
                    for suffix in ("", "-replay")]
    require(data["sha256"] == replay["sha256"], "different builds")
    require(replay["reserved"] == reserved and data["seed"] == (SEED if reserved else None),
            "wrong cohort")
    cases = list(stocks(reserved))
    require(len(data["rows"]) == 36 and len(replay["rows"]) == len(cases) == 12, "incomplete")
    probes = fallbacks = 0
    for i, (x, pose) in enumerate(cases):
        def matches(row):
            return row["id"] == i and row["pose"] == pose and row["x"] == x and row["ok"]

        for j, mode in enumerate(("name", "point", "normal")):
            row = data["rows"][3*i+j]
            require(matches(row) and row["mode"] == mode and row["face"] == FACES[i % 6], (i, mode))
            require(valid(row["mesh"]) and len(row["gradient"]) == 4
                    and max(row["volume_rel"], row["gradient_rel"]) < 1e-6, i)
            for step in (row["step"], row["edit"]):
                require(step["ok"] and step["valid"] and step["volume_rel"] < 1e-6
                        and step["center_mm"] < 1e-5, (i, "STEP"))
            for d, h in zip(row["differences"], (1e-5, 5e-6), strict=True):
                fields = ("velocity", "frozen_position", "frozen_normal", "reverse_position",
                          "reverse_normal", "reverse_frozen_position", "reverse_frozen_normal")
                require(d["delta"] == h and all(0 <= d[k] < 1e-6 for k in fields), (i, h))
            probes += row["seeding"]["local_probe_steps"]
            fallbacks += row["seeding"]["full_fallback_params"]
        result = replay["rows"][i]
        require(matches(result) and len(result["velocity"]) == 4
                and max(result["corner_mm"], *result["velocity"]) < 1e-7, i)
        edits = [(k, h) for k in range(4) for h in (1e-5, -1e-5, 5e-6, -5e-6)]
        for e, case in zip(result["edits"], edits, strict=True):
            require((e["parameter"], e["delta"]) == case, (i, case))
            require(all(e[k] for k in ("ok", "fresh", "frozen", "same_mesh_layout",
                                        "signature", "faces", "corners")), (i, case))
            require(max(e[k] for k in ("fresh_mm", "frozen_mm", "position_mm", "normal")) < 1e-7, i)
    print(name, "36 cases, 192 signed edits,", probes, "probes,", fallbacks, "fallbacks")
    if analytical:
        require(probes == fallbacks == 0, "numerical seeding remains")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--analytical", action="store_true")
    args = parser.parse_args()
    for flag in (False, True):
        check(args.folder, flag, args.analytical)
