"""Measure mesh volume bias from the archived initial and fitted handles."""

from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path


def datasets():
    root = Path(__file__).resolve().parents[1]/"docs/results"
    for name in ("joined-integrated", "joined-reserved"):
        raw = (root/name/"runs.json.gz").read_bytes()
        yield name, hashlib.sha256(raw).hexdigest(), json.loads(gzip.decompress(raw))["rows"]


def baseline():
    report = {}
    for name, digest, rows in datasets():
        stats = dict(sha256=digest)
        for n in ("24", "48"):
            errors, volume = [], []
            misses = Counter()
            for item in rows:
                case = item["case"]
                if case["segments"] != n:
                    continue
                for key in ("base", "best"):
                    state = item["result"][key]
                    v = state["ref"]["mm3"]
                    volume.append(abs(state["mesh"]["reported"]/v-1.))
                    for d, slope in zip(state["motion"]["directions"], state["ref"]["gradient"]+[0.]*3,
                                        strict=True):
                        diff = abs(d["slope"]-slope)
                        errors.append(diff)
                        if diff >= .01*max(1., abs(slope)):
                            misses[f"{case['row']['scope']}/{d['i']}"] += 1
            stats[n] = dict(states=len(volume), max_rel=max(volume), slopes=len(errors),
                            max_abs=max(errors), misses_abs=sum(e >= 1e-6 for e in errors),
                            misses_one_percent=dict(misses))
        report[name] = stats
    return report


if __name__ == "__main__":
    print(json.dumps(baseline(), indent=2))
