"""Verify and summarize the paired run. Input may be compressed with gzip."""

import gzip
import json
import sys
from pathlib import Path

import numpy as np

from bench import cases, score
from cones import cases as cone_cases
from fresh import selected


def read(path):
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt") as file:
        return [json.loads(line) for line in file]


def stats(rows, key):
    results = [a[key] for a in rows]
    valid = sum(a.get("valid", False) and a["solids"] == 1 for a in results)
    print(
        key,
        "returned",
        sum("errors" in a for a in results),
        "valid",
        valid if any("valid" in a for a in results) else "n/a",
        "numeric pass",
        sum(a["passed"] for a in results),
        end=" ",
    )
    for metric in ("values", "jac", "vjp"):
        errors = [a.get("errors", {}).get(metric) for a in results]
        finite = [e for e in errors if e is not None]
        if finite:
            print(
                metric,
                sum(e < 1e-8 for e in finite),
                "median %.3g max %.3g" % (np.median(finite), max(finite)),
                end=" ",
            )
    print()


def timing(rows):
    both = [
        r
        for r in rows
        if all(
            "times" in r[k] and r[k]["passed"] and r[k]["valid"] and r[k]["solids"] == 1
            for k in ("dcad", "adocct")
        )
    ]
    print("valid, passing timed pairs", len(both))
    for k in ("dcad", "adocct"):
        if not both:
            continue
        times = np.asarray([r[k]["times"] for r in both], dtype=float)
        assert np.isfinite(times).all() and (times > 0).all()
        total = np.median(times.sum(axis=2), axis=1)
        print(
            k,
            "us p50/p95",
            np.round(np.percentile(total, [50, 95]), 2),
            "phase medians",
            np.round(np.median(np.median(times, axis=1), axis=0), 2),
        )


def report(raw, fresh, cones, after=None):
    rows = read(raw)
    refs = list(cases())
    assert len(rows) == len(refs) == 672
    if after:
        for r, other, c in zip(rows, read(after), refs, strict=True):
            assert all(other[k] == v for k, v in c.items())
            r["after"] = other["adocct"]
    for r, c in zip(rows, refs, strict=True):
        assert all(r[k] == v for k, v in c.items()), r["id"]
        for name in (
            ("dcad", "adocct", "dcad128")
            if c["family"] == "inertia"
            else ("dcad", "adocct")
        ) + (("after",) if after else ()):
            a = r[name]
            if "error" in a:
                assert not a["passed"]
                continue
            b = score(c, dict(a))
            # Matrix products round differently on different processors.
            assert b["passed"] == a["passed"], (r["id"], name)
            assert b["errors"].keys() == a["errors"].keys(), (r["id"], name)
            for k, e in b["errors"].items():
                old = a["errors"][k]
                same = e == old or None not in (e, old) and abs(e - old) < 1e-13
                assert same, (r["id"], name, k, e, old)
            if "stats" in a:
                assert (
                    a["stats"]["local_probe_steps"]
                    == a["stats"]["full_fallback_params"]
                    == 0
                )
    core = [r for r in rows if r["family"] not in ("inertia", "wall")]
    assert len(core) == 400
    for title, group in [
        ("Core", core),
        ("Prism", [r for r in core if r["spec"].get("cut") is False]),
        ("Slot cut", [r for r in core if r["spec"].get("cut") is True]),
        ("Clipped", [r for r in core if r["family"] == "posed135"]),
        ("Inertia", [r for r in rows if r["family"] == "inertia"]),
        ("Wall controls", [r for r in rows if r.get("gap", 0) >= 1e-4]),
        ("Wall crossings", [r for r in rows if r.get("gap", 0) <= -1e-4]),
        (
            "Near contact",
            [r for r in rows if r["family"] == "wall" and abs(r["gap"]) < 1e-4],
        ),
    ]:
        print("\n", title, len(group))
        stats(group, "dcad")
        if title == "Inertia":
            stats(group, "dcad128")
        stats(group, "adocct")
        if after:
            stats(group, "after")
        if group[0]["family"] not in ("inertia", "wall"):
            timing(group)
    neighbors = read(fresh)
    assert [r["id"] for r in neighbors] == [c["id"] for c in refs if selected(c)]
    by_id = {r["id"]: r for r in rows}
    for k in ("adocct", "dcad", "dcad128"):
        common = [r for r in neighbors if "jac" in r.get(k, {})]
        if not common:
            continue
        print(
            "Fresh differences",
            k,
            len(common),
            "max scaled vs analytical",
            max(r[k]["scaled_vs_exact"] for r in common),
        )
        diff = []
        for r in common:
            a = by_id[r["id"]][k].get("jac")
            if a is not None:
                j = np.array(r[k]["jac"])
                diff.append(np.max(np.abs(j - a) / np.maximum(1.0, abs(j))))
        if diff:
            print("max scaled vs computed", max(diff))
    samples = read(cones)
    assert [s["args"] for s in samples] == json.loads(json.dumps(list(cone_cases())))
    for k in ("dcad", "adocct"):
        print("Cones", k, {m: max(s[k][m] for s in samples) for m in samples[0][k]})


if __name__ == "__main__":
    report(*map(Path, sys.argv[1:]))
