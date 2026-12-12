"""Pin export variants to native binaries and reconcile geometry and gradients."""
from collections import Counter
import hashlib
import json
from math import ceil, radians, sin
from pathlib import Path
import sys

from fixture_summary import collect, ROOT, text


def check(folder):
    digest = {n:hashlib.sha256((ROOT/f"pkg{n}/dcad/_dcad.pyd").read_bytes()).hexdigest()
              for n in (5,57,58)}
    assert digest[5] == "51a2a057ee1934145657af1fa9751dbbd33bd39f19c7210c4b14e91e9c6d9fc9"
    data = dict(packages=digest, hashes={}, profiles={})

    def read(name, n=58, suffix=""):
        file = folder/f"{name}{n}{suffix}.json"
        raw = json.loads(file.read_text(encoding="utf8"))
        assert raw["environment"]["sha256"]["_dcad.pyd"] == digest[n],file
        return raw

    fixed = set()
    for n, suffix in [(5,""),(57,""),(58,""),(58,"a"),(58,"b")]:
        trial = read("step_repeat",n,suffix)
        counts = Counter(trial["exports"])
        assert len(trial["exports"]) == 32 and counts == trial["counts"]
        assert set(counts) == set(trial["variants"]) and trial["shape_ok"]
        assert all(r["ok"] and r["valid"] for r in trial["variants"].values())
        if n == 58:
            assert trial["bytes_ok"] and len(counts) == 1
            fixed.update(counts)
        else:
            assert not trial["bytes_ok"] and len(counts) > 1
        variants = trial["variants"].values()
        data["hashes"][str(n)+suffix] = dict(counts=counts,
            max_mm=max(q[k]["max_mm"] for q in variants for k in ("to_ref","from_ref")),
            volume_rel=max(q["volume_rel"] for q in variants),
            symmetric_rel=max(abs(q["symmetric_difference_rel"]) for q in variants))
    assert len(fixed) == 1
    data["fixed"] = next(iter(fixed))

    for n in (57,58):
        rows = read("step_profiles",n)["cases"]
        assert len(rows) == 12
        assert len({(r["name"],r["angle"]) for r in rows}) == 12
        report = []
        for r in rows:
            s = r["step"]
            assert s["valid"] and not s["zero_vectors"] and s["solids"] == s["shells"] == 1
            assert len(r["exports"]) == 8 and Counter(r["exports"]) == r["counts"]
            assert r["bytes_ok"] == (n == 58)
            assert s["ok"] == (r["angle"] == 360.)
            steps = ceil(32*r["angle"]/360)
            a = radians(r["angle"])/steps
            predicted = 0. if s["ok"] else 1-sin(a)/a
            assert abs(s["error"]["volume_rel"]-predicted) < 1e-12
            report.append(dict(name=r["name"],angle=r["angle"],hashes=len(r["counts"]),
                               volume_rel=s["error"]["volume_rel"],predicted=predicted))
        data["profiles"][n] = report
    cups = read("taper_motion")["cases"]
    assert len(cups) == 3 and all(r["ok"] and len(r["probes"]) == 10 for r in cups)
    data["taper"] = {k:max(max(q["relative"][k]) for r in cups for q in r["probes"])
                     for k in ["formula","fresh","frozen","occt","occt_fd"]}
    rulings = read("rulings")["cases"] + read("revolved")["cases"]
    assert len(rulings) == 21 and all(r["ok"] and len(r["samples"]) == 4 for r in rulings)
    data["max_abs"] = {k:max(s[k] for r in rulings for s in r["samples"])
                       for k in ("point_max","max_abs")}
    dense = [q for rows in read("dense_fd")["cases"].values() for q in rows]
    assert len(dense) == 9 and all(r["ok"] and len(r["checks"]) == 2 for r in dense)
    data["dense_fd"] = {k:max(max(q["relative"][k]) for r in dense for q in r["checks"])
                        for k in ("polygon","fresh","frozen","occt")}
    return data


if __name__ == "__main__":
    dest = Path(sys.argv[1])
    result = check(dest.parent)
    result.update(collect(58))
    result["focused"] = text("revolve58.log")
    assert "15 passed; 0 failed" in result["focused"]
    assert "revolved_seams_follow_half_edge_order ... ok" in text("rust58.log")
    assert len(result["survey"]["operations"]) == 27
    dest.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n",encoding="utf8")
    print(result["fixed"],result["cargo"],result["pytest"])
