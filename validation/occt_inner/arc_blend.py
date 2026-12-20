"""Check six arc extrusions against OCCT, including the malformed diagnostic input."""
import json
from pathlib import Path
import sys

import cadquery as cq
import solidgrad
import numpy as np
import torch

from fixture_summary import text
from models import SCRATCH, environment, exact, moments, serialize
from operations import attempt, mesh_check, step_check
import operations

POINTS = np.array([(45, 0), (20, 40), (-30, 35), (-50, 5), (-35, -25), (10, -30)], float)
ORIGINAL = np.array([(10, 15), (-5, 25), (-25, 15), (-30, -5), (-10, -10), (20, -10)], float)
ENDS = np.roll(POINTS, -1, axis=0)
CHORD = ENDS-POINTS
CENTERS = ORIGINAL+CHORD*(np.sum(((POINTS+ENDS)/2-ORIGINAL)*CHORD, axis=1)
                          / np.sum(CHORD*CHORD, axis=1))[:, None]


def program(centers, blend):
    m = solidgrad.Model()
    h = m.param("height", 18.)
    sk = m.sketch().move_to(*POINTS[0])
    for b, c in zip(ENDS, centers):
        sk = sk.arc_to(*b, center=tuple(c))
    body = sk.extrude(h)
    return m.compile(body.fillet(m.param("radius", 4.)) if blend else body)


def reference(x):
    w = cq.Workplane("XY").moveTo(*POINTS[0])
    for a, b, c in zip(POINTS, ENDS, CENTERS):
        # Each corrected arc subtends less than pi counterclockwise.
        d = a+b-2*c
        assert (a[0]-c[0])*(b[1]-c[1]) > (a[1]-c[1])*(b[0]-c[0])
        mid = c+np.linalg.norm(a-c)*d/np.linalg.norm(d)
        w = w.threePointArc(tuple(mid), tuple(b))
    solid = w.close().extrude(float(x[0]))
    if len(x) == 2:
        solid = solid.edges().fillet(float(x[1]))
    ref = solid.val()
    assert ref.isValid() and len(ref.Solids()) == len(ref.Shells()) == 1
    return ref


def gradients(p, x, segments):
    def native(z):
        v, f, _ = p(z, circle_segments=segments, mesh_dtype=torch.float64)
        return moments(v, f)[0], f

    t = torch.tensor(x, dtype=torch.float64, requires_grad=True)
    vol, faces = native(t)
    jac = torch.autograd.grad(vol, t)[0].numpy()
    cap = p.capture(x, circle_segments=segments)
    probes = []

    def sample(z):
        y, f = native(torch.tensor(z, dtype=torch.float64))
        raw = cap.evaluate_frozen_f64_bytes(z.tolist())
        v = torch.from_numpy(np.frombuffer(raw, np.float64).copy().reshape(-1, 3))
        return dict(x=z, frozen=float(moments(v, faces)[0]), fresh=float(y),
                    same_indices=torch.equal(faces, f), occt=reference(z).Volume())

    for h in [1e-4, 5e-5]:
        for k in range(len(x)):
            d = h*np.eye(len(x))[k]
            left, right = sample(x-d), sample(x+d)
            fd = {k: (right[k]-left[k])/(2*h) for k in ["frozen", "fresh", "occt"]}
            rel = {key: abs(jac[k]/v-1) for key, v in fd.items()}
            ok = rel["frozen"] < 1e-5 and rel["fresh"] < 1e-5 and rel["occt"] < .002
            probes.append(dict(h=h, k=k, left=left, right=right, fd=fd, relative=rel, ok=ok))
    return dict(volume=float(vol.detach()), jacobian=jac, probes=probes,
                ok=all(s["ok"] for s in probes))


def case(centers, blend, malformed):
    p = program(centers, blend)
    x = np.array([18., 4.] if blend else [18.])
    ref = reference(x)
    report = dict(x=x, reference_moments=exact(ref), reference_area=ref.Area(),
                  reference_faces=len(ref.Faces()))
    report["step"] = attempt(lambda: step_check(p, x, SCRATCH/"six_arc.step", ref))
    report["meshes"] = {}
    for n in [128, 384]:
        operations.SEGMENTS = n
        report["meshes"][n] = attempt(lambda: mesh_check(p, x, ref))
    if malformed:
        report["rejected"] = all("exception" in s for s in
                                 [report["step"], *report["meshes"].values()])
        report["ok"] = report["rejected"]
    elif report["step"]["ok"] and report["meshes"][384]["ok"]:
        report["gradient"] = attempt(lambda: gradients(p, x, 384))
        report["ok"] = report["gradient"]["ok"]
    else:
        report.update(ok=False, skipped="No valid high-resolution mesh and STEP pair")
    return report


def main(output, rust):
    data = dict(environment=environment(), points=POINTS, original=ORIGINAL,
                radial_mismatch_mm=np.linalg.norm(POINTS-ORIGINAL, axis=1)
                - np.linalg.norm(ENDS-ORIGINAL, axis=1),
                projected=CENTERS, limits=operations.LIMITS, cases={})
    if rust:
        data["diagnostics"] = text(rust)
    for label, c in [("projected", CENTERS), ("original", ORIGINAL)]:
        for blend in [False, True]:
            key = label+("_fillet" if blend else "_raw")
            row = attempt(lambda: case(c, blend, label == "original"))
            data["cases"][key] = row
            print(key, row["ok"], row.get("exception", ""), flush=True)
            output.write_text(json.dumps(data, indent=2, allow_nan=False, default=serialize)+"\n",
                              encoding="utf8")


if __name__ == "__main__":
    main(Path(sys.argv[1]), sys.argv[2] if len(sys.argv) > 2 else None)
