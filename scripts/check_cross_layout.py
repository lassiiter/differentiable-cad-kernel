"""Recheck cap crossings and all previous cross-drill regression groups."""

import argparse
from collections import Counter
import gzip
import json
from pathlib import Path

from check_bore_study import require
from check_cross_drill import smooth_volume
from check_cross_motion import check as regression
from probe_cross_drill_motion import analytical, slope, valid
from validate_cross_layout import cases


def check(folder):
    regression(folder, aligned=True)

    def load(name):
        path = folder/f"{name}.json"
        if path.exists():
            return json.loads(path.read_bytes())
        return json.loads(gzip.decompress((folder/f"{name}.json.gz").read_bytes()))

    data = load("aligned")
    other = load("slope")
    for key in ("revision", "extension"):
        require(data[key] == other[key], key)
    counts = Counter()
    for conf, row in zip(cases(), data["rows"], strict=True):
        y, r = conf["offset"], conf["radius"]
        require(conf.items() <= row.items(), conf)
        for delta, edit in zip((0., -5e-6, -1e-6, 1e-6, 5e-6), row["edits"], strict=True):
            key = conf, delta
            require(edit["radius"] == r+delta and edit["offset"] == y and
                    edit["direction"] == conf["direction"] and edit["spin"] == conf["spin"], key)
            volume = smooth_volume(y, r+delta)
            require(abs(volume-edit["volume"]) <= max(edit["quad_error"], 1e-10), key)
            ref = edit["occt"]
            require(ref["valid"] and abs(ref["volume"]/volume-1) < 1e-8, key)
            counts["occt_ok"] += ref["ok"]
            counts["solids"] += 1
            for name in ("direct", "24", "48"):
                rec = edit[name]
                require(rec["ok"] and rec["shared"] and rec["valid"] and
                        rec["sha256"] == edit["direct"]["sha256"], key)
                require(set(rec["kinds"]) == {"PLANE", "CYLINDER"} and
                        abs(rec["volume"]/volume-1) < 1e-8 and rec["max_mm"] < 1e-6, key)
                require(len(rec["trims"]) == rec["edges"] and all(
                    e["support"] and all(dist < 1e-6 for _, dist in e["support"]) for e in rec["trims"]), key)
                rings = rec["rings"]
                require(rings["ok"] and set(rings["turns"]) == {"-1", "1"} and rings["max_mm"] < 1e-6
                        and all(abs(x-1) < 1e-8 for x in rings["turns"].values()), key)
                if name != "direct":
                    require(rec["analytic"] and rec["mesh_rel"] < .01, key)
                counts["imports"] += 1
        for n, m in zip((24, 48), row["motions"], strict=True):
            key = conf, n
            require(conf.items() <= m.items() and m["segments"] == n and m["ok"], key)
            require(valid(m["mesh"]) and analytical(m["seeding"]) and m["adjoint"] < 1e-6, key)
            target = slope(y, r)
            require(abs(m["slope"]/target-1) < .01 and
                    all(abs(fd-target) < 1e-6 for fd in m["volume_fd"]), key)
            trim = m["trim"]
            require(max(trim["stock"], trim["drill"]) < 1e-9 and
                    max(trim["phase"], trim["velocity"]) < 1e-6, key)
            for h, q in zip((5e-6, 1e-6), m["probes"], strict=True):
                require(q["ok"] and q["h"] == h and q["fixed_angle_error"] < 1e-6, key)
                require([e["sign"] for e in q["ends"]] == [1, -1], key)
                for e in q["ends"]:
                    require(e["signature"] and e["layout"] and valid(e["mesh"]) and valid(e["replay"])
                            and max(e["position"], e["normal"]) < 1e-7, key)
                require(all(max(q[k].values()) < 1e-6 for k in ("fresh", "frozen")), key)
                counts["stencils"] += 1
    print("cap crossings", dict(counts))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    check(parser.parse_args().folder)
