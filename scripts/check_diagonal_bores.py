"""Coverage checks for diagonal bore development, reserved and boundary cases."""

import argparse
import itertools
from pathlib import Path

from check_bore_study import read, require


def check(folder):
    native = read(folder/"native.json")
    for name, n in (("dev", 3), ("reserved", 16)):
        rows = read(folder/(name+".json"))
        require([(r["id"], r["reverse"]) for r in rows]
                == list(itertools.product(range(n), (False, True))), name)
        require(all(r["disk"] == "both" and r["ok"] for r in rows), name)
        mesh = [r for r in native if r["group"] == name]
        require([r["index"] for r in mesh] == list(range(2*n))
                and all(r["ok"] for r in mesh), name+" native")
        print(name, len(rows), "ordered cases, worst scaled gradient",
              max(max(r["48"]["scaled_grad"]) for r in rows))

    angles = read(folder/"angles.json")
    require([(r["gap_mm"], r["angle_deg"], r["reverse"]) for r in angles]
            == list(itertools.product((.1, .5, 1.25), range(0, 91, 15), (False, True))), "angles")
    require(all(r["mesh"] and r["solid"] for r in angles), "angle outcomes")
    print(len(angles), "angle cases passed")

    def direction(r):
        return r["x"][9] > r["x"][6], r["reverse"]

    crossing = read(folder/"crossing.json")
    require([(*direction(r), r["segments"]) for r in crossing]
            == list(itertools.product((True, False), (False, True), (24, 48))), "boundary")
    require(all(r["ok"] and all(r[d]["same_indices"] and r[d].get("position_mm", 1) < 1e-7
                               and r[d].get("normal", 1) < 1e-7 for d in ("forward", "reverse_edit"))
                for r in crossing), "replay")
    print(len(crossing), "bidirectional boundary edits passed")

    spacing = read(folder/"spacing.json")
    require([(*direction(r), r["name"]) for r in spacing]
            == list(itertools.product((True, False), (False, True),
                                      ("overlap", "touch", "submargin", "near", "thin"))), "spacing")
    for i, r in enumerate(spacing):
        if r["name"] in ("overlap", "touch", "submargin"):
            require(all("uncertified" in r.get(k, "") for k in ("build_error", "step_error")), i)
        else:
            require(r["step"]["ok"] and r["valid"], i)
    print(len(spacing), "spacing outcomes checked")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    check(parser.parse_args().folder)
