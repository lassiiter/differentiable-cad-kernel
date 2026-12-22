"""Integrate two curved fillets without either kernel.

    cargo build --release -p solidgrad-kernel --example calc
    python validation/occt/rolling_ball.py

A plate has a slanted round hole whose upper rim is rounded. The centre of the
rolling ball runs along an ellipse, so the fillet has a formula. Its area and the
volume of the part are integrated here to rounding, and compared with the core.
Open CASCADE differs from both by a few parts in a million.

A shaft has a round hole across it, and one rim of the hole is rounded. Only the
change from the sharp part is integrated, since the sharp part is checked with
Open CASCADE. Its fillet differs by one part in ten thousand here.
"""
import json
import math
import os
from pathlib import Path
import random
import subprocess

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


if __name__ == "__main__":
    main()
