"""Compare each prefix length and construction order, including rejected cuts."""

import argparse
from collections import Counter
from pathlib import Path

from check_bore_study import require
from check_separated_motion import read
from probe_separated_drills import analytical, histories, reference, valid


def analyse(data):
    groups = Counter()
    results = []
    for j, (spec, row) in enumerate(zip(histories(), data["rows"], strict=True)):
        expected = reference(spec)
        require(spec.items() <= row.items() and expected == row["target"] and row["occt"]["ok"], j)
        a, b = row["direct"], row["capture"]
        if "refusal" in a:
            require("refusal" in b and "mesh" not in b, j)
            verdict = "refused"
        else:
            require(b["closed_oriented"] and valid(b["mesh"]) and analytical(b["seeding"]), j)
            require(abs(b["mesh"]["signed_mm3"]/expected["volume"]-1.) < .01, j)
            require(set(b["rates"]) == set(expected["rates"]), j)
            require(all(abs(v/expected["rates"][k]-1.) < .01 for k, v in b["rates"].items()), j)
            require(a["step"]["ok"] == b["step"]["ok"], j)
            for status in (a["step"], b["step"]):
                require(status["valid"] and abs(status["volume"]/expected["volume"]-1.) == status["volume_rel"], j)
                require(status["kinds"]["PLANE"] == 2+sum(row["blind"]), j)
                require(status["max_mm"] == max(v for e in status["trims"] for _, v in e["support"]), j)
                require(status["ok"] == (status["max_mm"] < 1e-6 and status["volume_rel"] < 1e-8), j)
            verdict = "pass" if b["step"]["ok"] else "support"
            if b["step"]["volume_rel"] >= 1e-8:
                verdict = "volume and support" if b["step"]["max_mm"] >= 1e-6 else "volume"
        groups[row["levels"], row["angle"], verdict] += 1
        results.append(verdict)
    print(data["extension"][:12], dict(groups))
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    root = parser.parse_args().folder
    before, mid, final = [analyse(read(root, name)) for name in ("long-prior", "long", "triples")]
    for progress in (mid, final):
        print("old / candidate", dict(Counter(zip(before, progress, strict=True))))
    require(all(a != "pass" or b == "pass" for a, b in zip(before, final, strict=True)), "lost case")
    require(read(root, "export")["rows"] == read(root, "supports")["rows"], "changed paired STEP")
    print("Support checks and STEP digests preserved")
