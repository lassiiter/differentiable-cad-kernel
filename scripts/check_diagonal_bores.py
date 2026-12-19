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
    controls = [r for r in native if r["group"] == "spacing"]
    require([r["index"] for r in controls] == [i for i, r in enumerate(spacing) if "step" in r]
            and all(r["ok"] for r in controls), "native spacing outcomes")
    print(len(spacing), "spacing outcomes checked")


def stress(folder):
    angles = read(folder/"angles.json")
    native = read(folder/"ordinary.json")
    require(len(native) == 82 and all(r["ok"] for r in native), "ordinary mesh checks")
    require([(r["x"], r["reverse"]) for r in native[:42]]
            == [(r["x"], r["reverse"]) for r in angles], "native angles")
    rows = read(folder/"stress.json")
    require([(r["x"][7], r["x"][10], r["gap_mm"], r["angle_deg"]) for r in rows]
            == [(a, b, gap, angle) for (a, b), gap, angle in
                itertools.product(((1.5, 1.25), (2., .6)), (2e-5, .001, .01, .1), range(15, 90, 15))],
            "stress coverage")
    require(all(r["x"] == t["x"] and r["native"] == t["result"] and r["ok"]
                for r, t in zip(rows, native[42:], strict=True)), "stress coverage and outcomes")
    independent = read(folder/"stress-independent.json")
    require(len(independent) == 32 and all(r["ok"] for r in independent), "independent outcomes")
    require(all(a["x"] == b["x"] and not a["reverse"] and b["reverse"]
                for a, b in zip(independent[::2], independent[1::2], strict=True)), "independent orders")
    print("42 ordinary angle, 40 stress and 32 independent mesh and solid checks passed")

    # Extra motion diagnostics extend beyond the predeclared gate.
    motion = read(folder/"unequal-motion.json")
    replay = read(folder/"unequal-replay.json")
    require([(r["angle_deg"], r["reverse"]) for r in motion]
            == list(itertools.product((30, 45, 60), (False, True))), "narrow gap motion")
    edits = []
    for m, r in zip(motion, replay, strict=True):
        require((m["x"], m["reverse"]) == (r["x"], r["reverse"]), "motion and replay inputs")
        require([(e["parameter"], e["delta"]) for e in r["edits"]]
                == [(i, h*sign) for h, i, sign in itertools.product((1e-5, 5e-6), range(13), (1, -1))],
                "perturbation coverage")
        edits.extend(r["edits"])
    print(sum(r["ok"] for r in motion), "of 6 narrow gap motion checks passed")
    print(sum(e.get("frozen", False) for e in edits), "of 312 frozen edits valid")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--stress", action="store_true")
    args = parser.parse_args()
    check(args.folder)
    if args.stress:
        stress(args.folder)
