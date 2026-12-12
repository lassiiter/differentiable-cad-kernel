"""Fresh 4,000-step runs from every failed 600-step Adam start."""

import json

import numpy as np

from models import OUT, environment, native, serialize
from recovery import score, solve

BUDGET = 4000


def main():
    original = json.loads((OUT / "recovery.json").read_text(encoding="utf8"))
    runs = []
    for row in original["runs"]:
        if row["ok"] or row["method"] != "adam96":
            continue
        case = row["name"].split("_")[0]
        initial = np.array(row["initial"])
        obs = np.array(row["observation"])
        estimate, info = solve(case, native(case), initial, obs, "adam96", BUDGET)
        result = score(case, estimate, row["truth"], obs)
        runs.append(dict(name=row["name"], start=row["start"], initial=initial, **info, **result))
        print(row["name"], row["start"], result["ok"], info["steps"], result["error"], flush=True)
    data = dict(environment=environment(), budget=BUDGET, runs=runs)
    (OUT / "longer.json").write_text(
        json.dumps(data, default=serialize, allow_nan=False, indent=2) + "\n", encoding="utf8")


if __name__ == "__main__":
    main()
