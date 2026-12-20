"""Check rigid rotation around a drilled plate normal after finishing a cap."""
import argparse
import json
from pathlib import Path

import solidgrad as dc
from probe_bore_finish import probe
from probe_drilled_edges import chain_cases, cases, closed, header


def yaw(s):
    m = dc.Model()
    angle = m.param("yaw", 18.)
    r, *corner, c, _, _ = s["values"]
    plate = m.cube(20., 15., 10.)
    if corner:
        plate = plate.fillet_edges(corner[0], direction=(0., 0., 1.))
    plate = plate - m.cylinder(r, 12.).translate(*s["xy"], -1.)
    apply = plate.fillet_edges if s["style"] == "fillet" else plate.chamfer_edges
    part = apply(c, near=s["near"])
    p = m.compile(part.rotate(5., -10., angle))
    row = dict(spec=s)
    target, _ = closed(s, s["values"])
    probe(row, p, p.initial_theta(), target, [0.], ["yaw"], [.7])
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(**header(), rows=[])
    for group in (cases, chain_cases):
        for spec in group():
            if spec["side"] or spec["values"][-3] != .25:
                continue
            row = yaw(spec)
            data["rows"].append(row)
            print(group.__name__, spec["style"], spec["near"][2], row["ok"],
                  row["probes"][0].get("errors"), flush=True)
    args.output.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")
