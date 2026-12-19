"""Check the frozen three-bore matrix without counting failed rows as absences."""

import argparse
import json
from pathlib import Path

from check_bore_study import require
from validate_three_bores import cases


def check(directory):
    hashes = {}
    for name, count in (("dev", 18), ("reserved", 48), ("controls", 7), ("flat", 36),
                        ("native-dev", 18), ("native-reserved", 48)):
        report = json.loads((directory/(name+".json")).read_text())
        native = name.startswith("native-")
        require(report["sha256"] == hashes.setdefault(native, report["sha256"]), "binary mismatch")
        require(len(report["rows"]) == count, name)
        for i, (case, r) in enumerate(zip(cases(name.removeprefix("native-")), report["rows"], strict=True)):
            require(all(r[k] == (list(v) if k == "order" else v) for k, v in case.items()), (name, i))
            require(r["ok"], (name, i, r.get("error")))
            if native:
                data = r["result"]
                require(data["loops"] == 2 and data["stations"] == 0, i)
                for n, row in zip((24, 48), data["rows"], strict=True):
                    require(row["segments"] == n and row["paired"] and row["same_buffers"]
                            and row["shared"] == 3*384+4*n and row["min_area_mm2"] > 0
                            and row["disagree"] == row["seeding"]["probes"] == row["seeding"]["fallback"] == 0, i)
            elif name == "flat":
                require(all(r[k]["ok"] and r[k]["same_signature"] for k in ("forward", "reverse")), i)
            elif name == "controls" and case["id"] not in ("thin", "vertical"):
                require(all("uncertified" in r[k] for k in ("capture", "step")), i)
            else:
                for key in ("step", "edit"):
                    s = r[key]
                    require(s["valid"] and s["volume_rel"] < 1e-6 and s["center_mm"] < 1e-5
                            and s["inner_loops"] == [3, 3], (name, i, key))
                for key in ("24", "48"):
                    s = r[key]
                    stats = r["seeding"][key]
                    require(s["closed"] and s["min_corner_dot"] > 0 and len(s["gradient"]) == 16
                            and stats["local_probe_steps"] == stats["full_fallback_params"] == 0, i)
                require(s["mesh_rel"] < .01 and len(s["scaled_grad"]) == 14
                        and max(s["scaled_grad"]) < .01 and s["pose_abs"] < 1e-6, i)
                for e, h in zip(r["differences"], (1e-5, 5e-6), strict=True):
                    require(e["delta"] == h and len(e) == 8
                            and all(v < 1e-6 for k, v in e.items() if k != "delta"), i)
        print(name, count, "passed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("directory", type=Path)
    check(parser.parse_args().directory)
