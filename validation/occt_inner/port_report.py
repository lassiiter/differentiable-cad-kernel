"""Verify boolean ports, without masking the side-notch controls."""
from hashlib import sha256
import json
from pathlib import Path
import re
import sys

from fixture_summary import ROOT, collect, text
from offset_report import verified
from ports import CASES


def read(tag, n):
    data = json.loads((out.parent/f"{tag}{n}.json").read_text())
    digest = data["environment"]["sha256"]["_dcad.pyd"]
    if n == 89:
        original = json.loads((out.parent/"offset_shells88.json").read_text())
        assert original["environment"]["sha256"]["_dcad.pyd"] == digest
    else:
        assert sha256((ROOT/f"pkg{n}/dcad/_dcad.pyd").read_bytes()).hexdigest() == digest
    return data["cases"]


def stats(rows, parameters=4):
    probes = [q for r in rows.values() for q in r["gradient"]["probes"]]
    for r in rows.values():
        stencils = {(q["i"], q["h"]) for q in r["gradient"]["probes"]}
        assert stencils == {(i, h) for i in range(parameters) for h in (1e-4, 5e-5)}
        assert r["step"]["ok"] and r["boundary"]["ok"]
    return dict(cases=len(rows), ok=sum(r["ok"] for r in rows.values()),
                failures=[k for k in rows if not rows[k]["ok"]], probes=len(probes),
                failed_probes=sum(not q["ok"] for q in probes),
                maxima={s:max(max(q["relative"][s]) for q in probes) for s in probes[0]["relative"]},
                step=max(r["step"]["error"]["volume_rel"] for r in rows.values()),
                mesh=max(r["mesh"]["error"]["volume_rel"] for r in rows.values()),
                boundary=max(r["boundary"][d]["max_mm"] for r in rows.values()
                             for d in ("forward", "reverse")))


def topology(n):
    data = {}
    for line in text(f"ports{n}.log").splitlines():
        if not line.startswith("  "):
            key = line
            data[key] = dict(free=0, walls=0)
        else:
            data[key]["free"] += sum(int(v) for v in re.findall(r"\(\d+, (\d+), \(", line))
            data[key]["walls"] += int("Cylinder" in line)
    assert len(data) == 12
    return data


if __name__ == "__main__":
    out = Path(sys.argv[1])
    a, b = [read("ports", n) for n in (89, 90)]
    assert list(a) == list(b) == CASES
    assert all(a[k]["x"] == b[k]["x"] and a[k]["analytic"] == b[k]["analytic"] for k in CASES)
    old, new = stats(a), stats(b)
    assert old["ok"] == 10 and new["ok"] == 20 and not new["failed_probes"]
    before, after = topology(89), topology(90)
    assert before["box_round_plug"]["free"] == 254
    assert before["drum_slot_open"]["walls"] == 18 and after["drum_slot_open"]["walls"] == 2
    assert all(r["free"] == 0 for r in after.values())
    notch = {}
    for n in (89, 90):
        controls = read("port_notch", n)
        notch[n] = stats(controls)
        assert len(controls) == 2 and not notch[n]["ok"]
        assert controls["hollow"]["mesh"]["min_area"] == 0
    fits = read("port_fit", 90)
    assert len({(q["method"], tuple(q["start"])) for q in fits}) == len(fits) == 4
    assert all(q["ok"] and q["spectrum"][-1] > 0 for q in fits)
    assert all(q["fit"]["ok"] and q["edit"]["ok"] for q in fits if q["method"] == "dcad")
    errors = {m:max(max(q["error"]) for q in fits if q["method"] == m) for m in ("dcad", "occt")}
    offsets = verified(read("offset_shells", 90))
    assert offsets["stencils"] == 54
    trial = dict(old=old, new=new, notch=notch, recovery=errors, offsets=offsets,
                 topology_before=before, topology_after=after,
                 logs=[text(p) for p in ("ports89.log", "ports90.log", "port_test90.log")])
    print(old, new, errors, flush=True)
    regression = collect(90)
    assert len(regression["survey"]["operations"]) == 27
    assert "ports_have_twins_and_leave_unreachable_walls_whole ... ok" in text("rust90.log")
    trial["regression"] = regression
    print(regression["cargo"], regression["pytest"])
    out.write_text(json.dumps(trial, allow_nan=False, indent=2)+"\n", encoding="utf8")
