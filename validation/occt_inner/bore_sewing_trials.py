"""Collect native trial logs without huge panic dumps of the whole B-rep."""
import hashlib
import json
from pathlib import Path
import re
import sys

from fixture_summary import ROOT, text
from summarize import rust


def trials(folder):
    data = {}
    for n in range(42, 47):
        digest = hashlib.sha256((ROOT/f"pkg{n}/dcad/_dcad.pyd").read_bytes()).hexdigest()
        trial = data[n] = dict(pyd=digest, topology=text(f"topo{n}.log"), files={})
        for path in sorted(folder.glob(f"bore_*{n}.json")):
            experiment = json.loads(path.read_text(encoding="utf8"))
            assert experiment["environment"]["sha256"]["_dcad.pyd"] == digest
            trial["files"][path.name] = [r["ok"] for r in experiment.get("cases", experiment.get("results"))]
        if n in (42, 43):
            trial["legacy_excerpt"] = [line[:160] for line in text(f"legacy{n}.log").splitlines()
                if re.search(r"FAILED|panicked|should refuse|unwrap_err|test result:", line)]
        if n in (44, 45, 46):
            trial["pytest"] = text(f"pytest{n}.log")
    data[44]["rust"] = rust("rust44.log")
    data[44]["survey"] = json.loads(text("matrix44.json"))
    data[46]["booleans"] = text("fusor46.log")
    data[47] = dict(circle=text("circle47.log"), pytest=text("pytest47.log"))
    return data


if __name__ == "__main__":
    dest = Path(sys.argv[1])
    dest.write_text(json.dumps(trials(dest.parent), indent=2, allow_nan=False)+"\n", encoding="utf8")
