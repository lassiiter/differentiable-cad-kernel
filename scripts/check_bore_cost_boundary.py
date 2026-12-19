"""Require all signed edits, solid references and neighboring offsets in the radius sweep."""

import argparse
from collections import defaultdict
from itertools import product
from pathlib import Path

from check_bore_study import read, require
from probe_bore_cost_boundary import stocks
from validate_opening_replay import valid


def check(path):
    layouts = defaultdict(set)
    cases = product(stocks(), (.5, 1., 2.), (False, True), (False, True), (-2e-5, -2e-6, 0., 2e-6, 2e-5))
    for case, row in zip(cases, read(path), strict=True):
        (name, index, initial), scale, posed, reverse, offset = case
        x = initial.copy()
        if not posed:
            x[-2:] = [0., 0.]
        x[index] += offset
        label = name, scale, posed, reverse, offset*scale
        require(tuple(row[k] for k in ("case", "scale", "posed", "reverse", "offset_mm")) == label, label)
        require(row["x"] == [v*scale for v in x[:-2]]+x[-2:] and row["param"] == index, label)
        require(row["ok"] and valid(row["base"]), label)
        layouts[name, reverse].add(row["layout"])
        native, exact = row["native_mm2"], row["exact_mm2"]
        require(abs(native/exact-1) < .01, label)
        for delta, probe in zip((1e-5, 5e-6), row["probes"], strict=True):
            require(probe["delta_mm"] == delta*scale, label)
            for key in ("fresh_mm2", "frozen_mm2"):
                require(abs(probe[key]/exact-1) < .01 and abs((probe[key]-native)/exact) < 1e-6, label)
            for side in ("plus", "minus"):
                result = probe[side]
                require(valid(result["fresh"]) and valid(result["mesh"]), label)
                require(result["same_indices"] and result["same_signature"]
                        and max(result["normal"], result["position_mm"]) < 1e-7, label)
    require(all(len(group) == 1 for group in layouts.values()), "offset, scale or pose changed layout")
    print("180 complete radius cases, 720 signed edits, one layout per stock and order")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("path", type=Path)
    check(parser.parse_args().path)
