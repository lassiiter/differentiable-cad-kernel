"""Verify the short cap crossing study and identify remaining endpoint failures."""
import argparse
import math
from pathlib import Path

import numpy as np

from validate_stock_trim import error, motion, read, require, slots, solids
from validate_wall_crossings import geometry


def transition(folder):
    rows = read(folder, "chord")["rows"]
    good, opened, moments = [], [], []
    for i, row in enumerate(rows):
        ref = row["occt"]
        require(ref["valid"] and ref["solids"] == 1 and ref["error"] < 1e-6, i)
        if row.get("valid"):
            require(slots.valid(row["mesh"]), i)
            good.append(i)
            for key in ("direct", "retained"):
                z = row[key]
                require(z["valid"] and z["solids"] == 1 and z["error"] < 1e-6, (i, z))
                require(math.dist(z["centroid"], ref["centroid"]) < 1e-5, (i, key))
        elif "mesh" in row:
            opened.append(i)
            require(not row["mesh"]["closed"], i)
        if "gradient" in row:
            require(i in good and error(row["gradient"], np.array(row["expected"])) < 1e-6, i)
            require(abs(row["moments"][0]/row["volume"]-1.) < 1e-6, i)
            moments.append(i)
    print(folder.name, "transition", len(rows), "valid", len(good), "open", opened,
          "moments", len(moments))
    return set(good), set(opened), set(moments)


def check(folder):
    before, after = folder/"before", folder/"after"
    for key in ("disk", "motion", "pose", "scale", "ops", "strips", "nearby", "repairs", "finer", "moments"):
        a, b = (read(d, key)["rows"] for d in (before, after))
        require(a and a == b, key)
        print(key, len(a), "unchanged")
    for key, count in (("contact", 12), ("nearby", 48)):
        valid, _ = geometry(after, key)
        require(len(valid) == count, key)
    contact = read(after, "contact")["rows"]
    require(contact[1:] == read(before, "contact")["rows"][1:], "contact")
    require(all("mesh" not in contact[i] for i in (0, 7)), "tangencies")
    a, trial, b = (read(d, "edges")["rows"] for d in (before, folder/"short", after))
    restored = [x["spec"] for x in read(after, "new")["rows"]]
    for old, test, new in zip(a, trial, b, strict=True):
        s = new["spec"]
        require(old["spec"] == test["spec"] == s, s)
        require("mesh" not in new or slots.valid(new["mesh"]), s)
        if s in restored:
            require(not old["mesh"]["closed"] and new == test and new["valid"], s)
        elif s["gap"] == 0. and not s["reverse"]:
            require(old == test and "nonmanifold" in new["error"], s)
        else:
            require(old == test == new, s)
    motion(after)
    motion(after, recovered=True)
    solids(folder, partial_gaps=True)
    good, opened, measured = transition(before)
    new, failures, rates = transition(after)
    require(len(good) == 32 and good < new and len(new) == 39, "transition geometry")
    require(len(opened) == 10 and failures == {8, 26, 44} and failures < opened, "transition openings")
    require(len(measured) == 30 and measured < rates and len(rates) == 34, "transition derivatives")
    rows = read(after, "chord")["rows"]
    for i in failures:
        require(rows[i]["offset"] == 0. and rows[i]["direct"]["volume"] < 0., i)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    check(parser.parse_args().folder)
