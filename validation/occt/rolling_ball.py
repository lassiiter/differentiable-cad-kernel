"""Integrate some curved fillets without either kernel.

    cargo build --release -p solidgrad-kernel --example calc
    python validation/occt/rolling_ball.py

A plate has a slanted round hole whose upper rim is rounded. The centre of the
rolling ball runs along an ellipse, so the fillet has a formula. Its area and the
volume of the part are integrated here to rounding, and compared with the core.
Open CASCADE differs from both by a few parts in a million.

A shaft has a round hole across it, and one rim of the hole is rounded. Only the
change from the sharp part is integrated, since the sharp part is checked with
Open CASCADE. Its fillet differs by one part in ten thousand here.

A shaft is split lengthwise and all edges are rounded. Where a rounded inner edge
runs out at the wall, a ball rolls between that rounding and the wall. The area of
this face alone is integrated. It is read from the core's STEP file. Open CASCADE's
own fillet is off by up to one part in 500 on this face.

A post stands beside one or two straight edges of a plate, or a wall beside a strip that
gets narrower. The ball in the inner corner runs off the plate and rests on its edge for a
part of the way. What it fills in is integrated. Open CASCADE is off by up to one part in
400 on the strip.
"""
import json
import math
import os
from pathlib import Path
import random
import subprocess
import tempfile

import numpy as np

CALC = Path(os.environ.get("SOLIDGRAD_CALC", Path(__file__).resolve().parents[2] / "target/release/examples/calc"))
WIDE, DEEP, HIGH = 40.0, 30.0, 8.0
HOLE, BALL, TILT = 3.0, 1.0, math.radians(25)
CENTER = np.array([20.0, 15.0, 4.0])
POINTS = 4096


def rate(f):
    """The derivative of a periodic function by its angle."""
    k = np.fft.fftfreq(POINTS, 1 / POINTS)
    return np.real(np.fft.ifft(1j * k[:, None] * np.fft.fft(f, axis=0), axis=0))


def fillet(middle, first, side, turn, ball):
    """Area and flux of the position through the ball's arcs. Each starts along
    the unit vector `first` and turns towards `side`."""
    step = 2 * np.pi / POINTS
    area = moment = 0.0
    for x, w in zip(*np.polynomial.legendre.leggauss(24)):
        a = (turn * (1 + x) / 2)[:, None]
        normal = np.cos(a) * first + np.sin(a) * side
        point = middle + ball * normal
        patch = np.cross(rate(point), ball * turn[:, None] * (np.cos(a) * side - np.sin(a) * first))
        patch *= np.sign((patch * normal).sum(1))[:, None]
        area += w / 2 * step * np.linalg.norm(patch, axis=1).sum()
        moment += w / 2 * step * (patch * point).sum()
    return area, moment


def between(first, second):
    """The direction that turns `first` towards `second`, and the angle."""
    cosine = (first * second).sum(1)
    side = second - cosine[:, None] * first
    return side / np.linalg.norm(side, axis=1)[:, None], np.arccos(cosine)


def crossing_change(ball, shaft):
    """How rounding one rim changes the area and volume of a drilled shaft."""
    hole = 5.0
    angle = np.arange(POINTS) * 2 * np.pi / POINTS
    step = 2 * np.pi / POINTS
    away = np.stack([0 * angle, np.cos(angle), np.sin(angle)], 1)

    def on(radius, reach):
        """Where a line along the hole at this radius is this far from the shaft's axis."""
        p = radius * away
        p[:, 0] = np.sqrt(reach**2 - p[:, 1] ** 2)
        return p

    middle = on(hole + ball, shaft - ball)
    out = middle * [1, 1, 0] / (shaft - ball)
    area, moment = fillet(middle, out, *between(out, -away), ball)
    edge, high, low = on(hole, shaft), middle + ball * out, middle - ball * away

    def enclosed(p):
        """Area inside a closed curve on the shaft."""
        flat = shaft * np.arctan2(p[:, 1], p[:, 0])
        return abs((flat * rate(p[:, 2:])[:, 0]).sum()) * step

    outer = enclosed(high) - enclosed(edge)
    inner = hole * step * (edge - low)[:, 0].sum()
    # Both axes pass through the origin, so each strip is one height away.
    return area - outer - inner, (moment - shaft * outer + hole * inner) / 3


def expected():
    angle = np.arange(POINTS) * 2 * np.pi / POINTS
    step = 2 * np.pi / POINTS
    axis = np.array([math.sin(TILT), 0, math.cos(TILT)])
    across = np.array([math.cos(TILT), 0, -math.sin(TILT)])
    away = np.cos(angle)[:, None] * across + np.sin(angle)[:, None] * [0, 1, 0]

    def height(radius, z):
        """How far along the axis a line at this radius reaches z."""
        return (z - (CENTER + radius * away)[:, 2]) / axis[2]

    middle = CENTER + (HOLE + BALL) * away + height(HOLE + BALL, HIGH - BALL)[:, None] * axis
    top = np.tile([0, 0, 1.0], (POINTS, 1))
    side, turn = between(top, -away)
    area, moment = fillet(middle, top, side, turn, BALL)
    rim = middle + BALL * top
    slope = rate(rim)
    opening = abs((rim[:, 0] * slope[:, 1] - rim[:, 1] * slope[:, 0]).sum()) * step / 2
    wall = HOLE * step * ((middle - BALL * away - CENTER) @ axis - height(HOLE, 0.0))
    area += 2 * WIDE * DEEP - opening - math.pi * HOLE**2 / math.cos(TILT)
    area += 2 * (WIDE + DEEP) * HIGH + wall.sum()
    # A third of the flux of the position, which is zero through z = 0.
    moment += (WIDE * DEEP - opening) * HIGH + 2 * WIDE * DEEP * HIGH
    moment -= (wall * (away @ CENTER + HOLE)).sum()
    return area, moment / 3


def run_out(ball, shaft):
    """Area of the blend between a rounding along y and the wall of a shaft."""
    def arm(a):
        middle = np.stack([ball - 2 * ball * np.sin(a), 0 * a, ball - 2 * ball * np.cos(a)], -1)
        middle[..., 1] = np.sqrt((shaft - ball) ** 2 - middle[..., 0] ** 2)
        first = np.stack([np.sin(a), 0 * a, np.cos(a)], -1)
        return middle, first, middle * [1, 1, 0] / (shaft - ball)

    def point(a, t):
        middle, first, second = arm(a)
        turn = np.arccos((first * second).sum(-1))[..., None]
        t = t[..., None]
        return middle + ball * (np.sin((1 - t) * turn) * first + np.sin(t * turn) * second) / np.sin(turn)

    x, w = np.polynomial.legendre.leggauss(60)
    a, t = np.meshgrid((x + 1) * np.pi / 4, (x + 1) / 2, indexing="ij")
    h = 1e-4
    slope = lambda f: (8 * (f(h) - f(-h)) - (f(2 * h) - f(-2 * h))) / (12 * h)
    patch = np.cross(slope(lambda e: point(a + e, t)), slope(lambda e: point(a, t + e)))
    return (np.linalg.norm(patch, axis=-1) * np.outer(w, w)).sum() * np.pi / 8


def below(point, ranges):
    """Volume between z = 0 and the surface `point(t, f)`, for f from 0 to 1 and t over
    the range that `ranges` gives for each f. Slopes come from complex steps."""
    x, w = np.polynomial.legendre.leggauss(40)
    total, h = 0.0, 1e-30
    for k in range(4):
        for f, wf in zip((k + (1 + x) / 2) / 4, w / 8):
            for lo, hi in ranges(f):
                t = (lo + hi) / 2 + (hi - lo) / 2 * x
                by_t, by_f = point(t + 1j * h, f + 0j).imag / h, point(t + 0j, f + 1j * h).imag / h
                flat = abs(by_t[0] * by_f[1] - by_t[1] * by_f[0])
                total += wf * (hi - lo) / 2 * (w * point(t + 0j, f + 0j).real[2] * flat).sum()
    return total


def arc(middle, first, second, f, ball):
    """A point of the ball's surface between two contacts."""
    way = (1 - f) * (first - middle) + f * (second - middle)
    return middle + ball * way / np.sqrt((way * way).sum(0))


def foot_beside_edges(reaches, slant, post, ball):
    """What a ball fills in around the foot of a post that stands on a plate. The plate
    ends at straight lines at these distances from the post's axis: the first towards x,
    turned by `slant`, and the second on the other side."""
    far = post + ball
    marks = [0.0, 2 * math.pi]
    for reach, turn in zip(reaches, (0.0, math.pi)):
        half = math.acos(min(reach / far, 1.0))
        marks += [turn + half, turn - half, turn]
    marks = sorted({m % (2 * math.pi) for m in marks} | {2 * math.pi})

    def point(reach):
        def at(t, f):
            c, s = np.cos(t), np.sin(t)
            over = 0 * t if reach is None else far * c - reach
            middle = np.array([far * c, far * s, np.sqrt(ball**2 - over**2)])
            return arc(middle, np.array([post * c, post * s, middle[2]]),
                       np.array([middle[0] - over, middle[1], 0 * t]), f, ball)
        return at

    total = 0.0
    for lo, hi in zip(marks, marks[1:]):
        way, rest = math.cos((lo + hi) / 2), None
        for reach, sign in zip(reaches, (1, -1)):
            if far * way * sign > reach:
                rest = sign * reach
        cuts = np.linspace(lo, hi, 9)
        total += below(point(rest), lambda f: list(zip(cuts, cuts[1:])))
    return total


def beside_narrowing_strip(slant, wide, ball, long=20.0):
    """What a ball fills in between a wall and a strip whose width falls from `wide`."""
    fall = math.tan(math.radians(slant))
    off = (wide - ball) / fall
    flat = ball**2 * (1 - math.pi / 4)
    if off >= long:
        return flat * long

    def point(y, f):
        edge = wide - y * fall
        along = y + fall * (ball - edge)
        middle = np.array([ball + 0 * y, along, np.sqrt(ball**2 - (ball - edge) ** 2 - (along - y) ** 2)])
        return arc(middle, middle * [[0], [1], [1]], np.array([edge, y, 0 * y]), f, ball)

    def ranges(f):
        lo, hi = off, long
        for _ in range(60):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if point(np.array([mid + 0j]), f)[1, 0].real < long else (lo, mid)
        return [(off, lo)]
    return flat * off + below(point, ranges)


def face_areas(path):
    from OCP.BRepGProp import BRepGProp
    from OCP.GProp import GProp_GProps
    from OCP.STEPControl import STEPControl_Reader
    from OCP.TopAbs import TopAbs_FACE
    from OCP.TopExp import TopExp_Explorer
    from OCP.TopoDS import TopoDS

    reader = STEPControl_Reader()
    reader.ReadFile(path)
    reader.TransferRoots()
    faces, out = TopExp_Explorer(reader.OneShape(), TopAbs_FACE), []
    while faces.More():
        area = GProp_GProps()
        BRepGProp.SurfaceProperties_s(TopoDS.Face_s(faces.Current()), area, 1e-8)
        out.append(area.Mass())
        faces.Next()
    return out


def core(program, *values):
    run = [str(CALC), program, *map(str, values)]
    got = json.loads(subprocess.run(run, capture_output=True, text=True, check=True).stdout)
    return got["area"]["value"], got["volume"]["value"]


def main():
    x = CENTER[0] + CENTER[2] * math.tan(TILT)
    plate = f"40 30 8 block {HOLE} 20 cylinder 0 0 -10 shift 25 roty 20 15 4 shift cut {x} 18 8 p0 roundat"
    shaft = "p1 40 cylinder 5 40 cylinder 90 roty -20 0 20 shift cut"
    cases = [("slanted hole, lip", plate, [BALL], expected())]
    # On a thinner shaft the ball no longer fits around the hole.
    draw = random.Random(0)
    for k in range(50):
        size = [1.0, 8.0] if k == 0 else [draw.uniform(0.8, 1.2), draw.uniform(7.5, 9.6)]
        right = [a + b for a, b in zip(core(shaft, *size), crossing_change(*size))]
        cases.append((f"cross-drilled {k}", f"{shaft} p1 0 25 p0 roundat", size, right))
    worst = {}
    for name, program, size, right in cases:
        error = max(abs(a / b - 1) for a, b in zip(core(program, *size), right))
        name = name.split(" ")[0]
        worst[name] = max(worst.get(name, 0), error)
    for name, error in worst.items():
        print(f"{name}: area and volume agree to {error:.1e}")
    assert max(worst.values()) < 1e-10

    error = 0.0
    for k in range(4):
        size = [draw.uniform(5.6, 7.4), draw.uniform(4.5, 5.4), draw.uniform(2.6, 3.4)]
        reach, post, ball = size
        right = 4 * 30 * (reach + 20) + 12 * math.pi * post**2 + foot_beside_edges([reach], 0, post, ball)
        one = "20 p0 + 30 4 block -20 -15 -4 shift p1 12 cylinder union 0 p1 - 0 0 p2 roundat"
        error = max(error, abs(core(one, *size)[1] / right - 1))
        right = 4 * 30 * (reach + 5.5) + 12 * math.pi * post**2 + foot_beside_edges([reach, 5.5], 0, post, ball)
        two = "p0 5.5 + 30 4 block -5.5 -15 -4 shift p1 12 cylinder union 0 p1 0 p2 roundat"
        error = max(error, abs(core(two, *size)[1] / right - 1))
        size = [draw.uniform(12, 18), draw.uniform(7.8, 10), draw.uniform(3.2, 4.8)]
        slant, wide, ball = size
        right = 2400 + 5 * (20 * wide - 200 * math.tan(math.radians(slant))) + beside_narrowing_strip(*size)
        strip = ("40 20 5 block -6 0 -5 shift 60 120 20 block 0 -40 -10 shift p0 rotz p1 0 0 shift cut "
                 "6 20 15 block -6 0 0 shift union 0 10 0 p2 roundat")
        error = max(error, abs(core(strip, *size)[1] / right - 1))
    print(f"past an edge: volumes agree to {error:.1e}")
    assert error < 1e-10

    split, error = "p1 30 cylinder 20 20 20 block 0 -10 5 shift cut p0 round", 0.0
    with tempfile.TemporaryDirectory() as folder:
        path = str(Path(folder, "split.step"))
        for _ in range(10):
            size = [draw.uniform(0.8, 1.2), draw.uniform(6.4, 9.6)]
            subprocess.run([str(CALC), split, *map(str, size), "--step", path], capture_output=True, check=True)
            right = run_out(*size)
            four = sorted(abs(a / right - 1) for a in face_areas(path))[:4]
            error = max(error, four[3])
    print(f"split: the four run-outs agree to {error:.1e}")
    assert error < 1e-7


if __name__ == "__main__":
    main()
