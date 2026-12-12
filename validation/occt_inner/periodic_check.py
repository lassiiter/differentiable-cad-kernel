"""Audit periodic STEP imports and the two motion probes. Run from the repo root."""
import argparse
import hashlib
import json
import re
from pathlib import Path

from fixture_summary import text

REPORT = Path("docs/results/occt_inner/fixtures")
ROOT = Path("target/occt_inner/trim")
SOURCES = json.loads((REPORT / "periodic_sources146.json").read_text())["cases"]


def records(prefix, tag):
    for line in text(f"trim/{prefix}_{tag}.log").splitlines():
        fields = re.findall(r'(\w+)=("[^"]*"|\S+)', line)
        assert fields, line
        yield {k: json.loads(v) for k, v in fields}


def quality(prefix, case, *, final=False):
    faces, runs = [], []
    for row in records(prefix, case["tag"]):
        if "face" in row:
            faces.append(row)
        elif "n" in row:
            runs.append(dict(row, faces=[], volume_error=abs(row["v"] - case["volume"])))
        else:
            runs[-1]["faces"].append(row)
    assert len(faces) == case["faces"]
    assert [r["n"] for r in runs] == [24, 64, 128, 256]
    for row in runs:
        assert [f["slot"] for f in row["faces"]] == list(range(len(faces)))
        assert sum(f["role"] == "wall" for f in row["faces"]) == 1
        assert sum(f["role"] == "roof" for f in row["faces"]) == int(case["rx"] < 0)
        if final:
            assert row["open"] == row["bad"] == row["excess"] == 0
            assert all(f["degenerate"] == f["inverted"] == 0 and f["tris"] > 0 for f in row["faces"])
    if final:
        assert all(a["volume_error"] > b["volume_error"] for a, b in zip(runs, runs[1:]))
    return dict(faces=faces, runs=runs)


def motion(prefix, case):
    rows = []
    for q in records(prefix, case["tag"]):
        if "n" in q:
            rows.append(dict(q, fd=[]))
        else:
            rows[-1]["fd"].append(q)
    for row in rows:
        assert [q["h"] for q in row["fd"]] == [.00025, .000125]
        if prefix.startswith("mx"):
            assert row["missed"] == 0
            for q in row["fd"]:
                assert min(q["drift_l"], q["drift_r"]) >= 0
    ns = [24, 128] if prefix.startswith("mx") else [24]
    scales = [False, True] if case["rx"] > 0 else [False]
    assert [(q["n"], q["scaling"]) for q in rows] == [(n, s) for n in ns for s in scales]
    return rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--final-only", action="store_true", help="Skip diagnostic builds 145-148")
    parser.add_argument("--round", type=int, help="Audit a new set of logs without historical builds")
    args = parser.parse_args()
    history = not args.final_only and args.round is None
    number = 149 if args.round is None else args.round
    quality_key, motion_key = f"mt{number}", f"mx{number}"
    assert len({c["tag"] for c in SOURCES}) == 8
    results = {}
    for case in SOURCES:
        tag = case["tag"]
        assert hashlib.sha256((ROOT / case["file"]).read_bytes()).hexdigest() == case["sha256"]
        data = results[tag] = {}
        if history and tag in ("nurbcyl", "round"):
            for prefix in ("quality145", "quality146"):
                data[prefix] = quality(prefix, case)
        if history:
            for prefix in ("mt147", "mt148"):
                data[prefix] = quality(prefix, case)
        data[quality_key] = quality(quality_key, case, final=True)
        if history and tag not in ("short", "long"):
            data["motion148"] = motion("motion148", case)
        data[motion_key] = motion(motion_key, case)
        print(tag, [r["volume_error"] for r in data[quality_key]["runs"]])
    rows = [r for data in results.values() for r in data[motion_key]]
    pairs = [(row, q) for row in rows for q in row["fd"]]
    assert len(rows) == 28 and len(pairs) == 56
    errors = dict(
        velocity=max(r["error"] for r in rows),
        acceleration=max(r["acceleration"] for r in rows),
        forward=max(abs(r["forward"] - r["expected"]) for r in rows),
        reverse=max(abs(r["reverse"] - r["expected"]) for r in rows),
        dv=max(abs(r["dv"] - r["exact_dv"]) for r in rows),
        d2=max(abs(r["d2"] - r["exact_d2"]) for r in rows),
        velocity_fd=max(q["err_fd"] for _, q in pairs),
        projected_fd=max(abs(r["reverse"] - q["dot_fd"]) for r, q in pairs),
        volume_fd=max(abs(r["dv"] - q["fresh_dv"]) for r, q in pairs),
        drift=max(max(q["drift_l"], q["drift_r"]) for _, q in pairs),
    )
    summary = dict(motion=len(rows), pairs=len(pairs), errors=errors, quality={})
    for n in (24, 64, 128, 256):
        runs = [q for d in results.values() for q in d[quality_key]["runs"] if q["n"] == n]
        summary["quality"][n] = dict(
            mesh=max(r["volume_error"] for r in runs),
            display_drift=max(abs(r["displayed"] - r["v"]) for r in runs),
            samples={role: {key: max(f[key] for r in runs for f in r["faces"] if f["role"] == role)
                            for key in ("point", "interior")} for role in ("wall", "roof")})
    print(summary)
    assert max(errors.values()) < 1e-6
    assert errors["velocity_fd"] < 1e-8 and errors["drift"] < 1e-10
    assert max(errors[k] for k in ("velocity", "acceleration", "forward", "reverse", "dv", "d2")) < 1e-9
    finest = summary["quality"][256]
    assert finest["mesh"] < .004
    assert finest["samples"]["wall"]["interior"] < .002
    assert finest["samples"]["roof"]["interior"] < .0002
    assert max(r["display_drift"] for r in summary["quality"].values()) < 3e-5
    assert max(abs(c["volume"] - c["occt"][0]) for c in SOURCES) < 5e-6
    if history:
        assert [r["bad"] for r in results["round"]["quality146"]["runs"]] == [0, 0, 192, 320]
        assert results["nurbcyl"]["motion148"][0]["missed"] == 288
        assert results["round"]["motion148"][0]["fd"][0]["err_fd"] > .46
    output = (ROOT / f"periodic_final{number}.json" if args.final_only
              else REPORT / f"periodic{number}.json")
    output.write_text(
        json.dumps(dict(summary=summary, results=results), indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
