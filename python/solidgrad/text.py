"""Lettering: the outlines of a line of text, set in a font file, as sketches.

HarfBuzz sets the text, so kerning, ligatures and scripts that join their letters come
out as they do on a page. The curves are the font's own. Nothing is flattened: a letter's
round side is one smooth wall of the solid.
"""

from __future__ import annotations

import os
from dataclasses import dataclass
from typing import TYPE_CHECKING, Any, Mapping, Optional, Sequence, Union

import numpy as np

from .expr import Expr, ScalarLike, as_expr

if TYPE_CHECKING:
    from .cad import Frame, Sketch2D, SolidRef

FontLike = Union[str, "os.PathLike[str]", bytes]

# Points per curve when deciding which outline lies inside which. They decide nothing
# about the shape itself.
_SAMPLES = 16

_ACROSS = ("start", "left", "center", "right")
_UPRIGHT = ("baseline", "bottom", "center", "top")


@dataclass
class _Outline:
    """One closed outline in font units: `(controls, end)` for each of its segments."""

    start: tuple[float, float]
    segments: list[tuple[list[tuple[float, float]], tuple[float, float]]]

    def moved(self, dx: float, dy: float) -> "_Outline":
        def by(p: tuple[float, float]) -> tuple[float, float]:
            return (p[0] + dx, p[1] + dy)

        return _Outline(by(self.start), [([by(c) for c in cs], by(e)) for cs, e in self.segments])

    def points(self) -> np.ndarray:
        """Points along the outline, in order."""
        found, at = [], self.start
        for controls, end in self.segments:
            net = np.array([at, *controls, end], dtype=float)
            t = np.linspace(0.0, 1.0, _SAMPLES if controls else 2)[:-1, None]
            layer = [np.broadcast_to(p, (len(t), 2)) for p in net]
            while len(layer) > 1:
                layer = [(1.0 - t) * a + t * b for a, b in zip(layer, layer[1:])]
            found.append(layer[0])
            at = end
        return np.concatenate(found)


def _area(points: np.ndarray) -> float:
    after = np.roll(points, -1, axis=0)
    return 0.5 * float(np.sum(points[:, 0] * after[:, 1] - after[:, 0] * points[:, 1]))


def _inside(points: np.ndarray, loop: np.ndarray) -> np.ndarray:
    """Which of `points` lie inside the polygon `loop`."""
    a, b = loop, np.roll(loop, -1, axis=0)
    x, y = points[:, 0, None], points[:, 1, None]
    spans = (a[:, 1] > y) != (b[:, 1] > y)
    rise = np.where(b[:, 1] == a[:, 1], 1.0, b[:, 1] - a[:, 1])
    crossing = a[:, 0] + (y - a[:, 1]) / rise * (b[:, 0] - a[:, 0])
    return (np.sum(spans & (x < crossing), axis=1) % 2).astype(bool)


class _Pen:
    """Collects the outlines of one glyph."""

    def __init__(self, unit: float) -> None:
        # The grid that the font's points were rounded to.
        self.unit = unit
        self.outlines: list[_Outline] = []

    def move_to(self, x: float, y: float) -> None:
        self.at = (x, y)
        self.open = _Outline(self.at, [])

    def curve_to(self, *net: float) -> None:
        points = list(zip(net[::2], net[1::2]))
        controls, end = self._regular(points[:-1], points[-1])
        if controls or end != self.at:
            self.open.segments.append((controls, end))
        self.at = end

    def close(self) -> None:
        if self.at != self.open.start:
            self.open.segments.append(([], self.open.start))
        if self.open.segments:
            self.outlines.append(self.open)

    def _regular(self, controls: list, end: tuple[float, float]) -> tuple[list, tuple[float, float]]:
        """The same curve, with a direction at both of its ends.

        Fonts hold straight sides written as curves, and curves whose handle has no
        length. A straight one becomes a line. A handle without length has no direction
        there, so it gets half a font unit towards the next point, which is within the
        rounding of the font's own points.
        """
        start = np.array(self.at)
        net = np.array([self.at, *controls, end], dtype=float)
        along = net[-1] - net[0]
        length = float(np.hypot(*along))
        if length > 0.0:
            away = net - net[0]
            off = np.abs(along[0] * away[:, 1] - along[1] * away[:, 0]) / length
            share = away @ along / length**2
            if off.max() < 1e-9 * length and share.min() > -1e-9 and share.max() < 1.0 + 1e-9:
                return [], end
        for i, tip, inner in ((1, start, net[2:]), (-2, net[-1], net[-3::-1])):
            if len(controls) and np.array_equal(net[i], tip):
                goal = next((p for p in inner if not np.array_equal(p, tip)), None)
                if goal is None:
                    return [], end
                way = goal - tip
                net[i] = tip + way * min(0.5 * self.unit / float(np.hypot(*way)), 0.5)
        return [tuple(map(float, p)) for p in net[1:-1]], end


def _islands(outlines: Sequence[_Outline]) -> list[tuple[_Outline, list[_Outline]]]:
    """The filled regions of a glyph, each with its holes.

    An outline bounds the letter where the outlines around it add up to zero on one side
    and not on the other. This is the rule that fonts are drawn by.
    """
    # Fonts hold a few strokes that go out and back on one line, and enclose nothing.
    outlines = [o for o in outlines if abs(_area(o.points())) > 1e-9 * np.ptp(o.points()) ** 2]
    loops = [o.points() for o in outlines]
    turn = [1 if _area(p) > 0.0 else -1 for p in loops]
    held = [[_inside(p, q) if p is not q else None for q in loops] for p in loops]
    around = [
        [j for j, hit in enumerate(row) if hit is not None and hit.all()] for row in held
    ]
    crossed = [
        [j for j, hit in enumerate(row) if hit is not None and hit.any() and not hit.all()]
        for row in held
    ]
    outside = [sum(turn[j] for j in row) for row in around]
    filled = [i for i, w in enumerate(outside) if w == 0]
    empty = [i for i, w in enumerate(outside) if w != 0 and w + turn[i] == 0]
    found = {i: (outlines[i], []) for i in filled}
    for i in empty:
        holders = [j for j in around[i] if j in found]
        if not holders or any(j in empty for j in crossed[i]):
            raise ValueError("two outlines of a glyph cross where one of them is a hole")
        found[min(holders, key=lambda j: abs(_area(loops[j])))][1].append(outlines[i])
    return list(found.values())


def _harfbuzz() -> Any:
    try:
        import uharfbuzz
    except ImportError as error:
        raise ImportError(
            "Text needs uharfbuzz. Install it with: pip install 'solidgrad[text]'"
        ) from error
    return uharfbuzz


def _set(
    text: str,
    font: FontLike,
    index: int,
    variations: Optional[Mapping[str, float]],
    features: Optional[Mapping[str, Any]],
    spacing: float,
    leading: Optional[float],
    halign: str,
    valign: str,
) -> list[tuple[_Outline, list[_Outline]]]:
    """The filled regions of `text`, placed around its origin, for a font of size one."""
    hb = _harfbuzz()
    blob = hb.Blob(font) if isinstance(font, bytes) else hb.Blob.from_file_path(os.fspath(font))
    face = hb.Face(blob, index)
    if face.glyph_count == 0:
        raise ValueError("The font file holds no glyphs that can be read")
    em = float(face.upem)
    # A finer grid than the font's, so that kerning and variations are not rounded twice.
    fine = 64
    ready = hb.Font(face)
    ready.scale = (face.upem * fine, face.upem * fine)
    if variations:
        known = {axis.tag for axis in face.axis_infos}
        if missing := sorted(set(variations) - known):
            raise ValueError(f"The font has no axis {missing}. It has {sorted(known)}")
        ready.set_variations(dict(variations))

    draw = hb.DrawFuncs()
    draw.set_move_to_func(lambda x, y, pen: pen.move_to(x, y))
    draw.set_line_to_func(lambda x, y, pen: pen.curve_to(x, y))
    draw.set_quadratic_to_func(lambda *a: a[-1].curve_to(*a[:-1]))
    draw.set_cubic_to_func(lambda *a: a[-1].curve_to(*a[:-1]))
    draw.set_close_path_func(lambda pen: pen.close())

    extents = ready.get_font_extents("ltr")
    drop = (
        leading * em * fine
        if leading is not None
        else extents.ascender - extents.descender + extents.line_gap
    )
    shapes: dict[int, list] = {}
    placed: list[tuple[_Outline, list[_Outline]]] = []
    for row, line in enumerate(text.split("\n")):
        buffer = hb.Buffer()
        buffer.add_str(line)
        buffer.guess_segment_properties()
        hb.shape(ready, buffer, dict(features or {}))
        pen_x, pen_y, regions = 0.0, -row * drop, []
        for info, step in zip(buffer.glyph_infos, buffer.glyph_positions):
            if info.codepoint == 0:
                raise ValueError(f"The font has no glyph for {line[info.cluster]!r}")
            if info.codepoint not in shapes:
                pen = _Pen(float(fine))
                ready.draw_glyph(info.codepoint, draw, pen)
                shapes[info.codepoint] = _islands(pen.outlines)
            at = (pen_x + step.x_offset, pen_y + step.y_offset)
            for outer, holes in shapes[info.codepoint]:
                regions.append((outer.moved(*at), [h.moved(*at) for h in holes]))
            pen_x += step.x_advance + spacing * em * fine
            pen_y += step.y_advance
        placed += _shifted(regions, _offset(regions, 0, _ACROSS.index(halign)), 0.0)
    if not placed:
        raise ValueError("The text has nothing to draw")
    placed = _shifted(placed, 0.0, _offset(placed, 1, _UPRIGHT.index(valign)))
    return [(_scaled(o, em * fine), [_scaled(h, em * fine) for h in hs]) for o, hs in placed]


def _offset(regions: Sequence, axis: int, place: int) -> float:
    """How far to move `regions` so that their low end, middle or high end is at zero."""
    if place == 0 or not regions:
        return 0.0
    along = np.concatenate([outer.points()[:, axis] for outer, _ in regions])
    low, high = float(along.min()), float(along.max())
    return -(low, 0.5 * (low + high), high)[place - 1]


def _shifted(regions: Sequence, dx: float, dy: float) -> list:
    return [(o.moved(dx, dy), [h.moved(dx, dy) for h in hs]) for o, hs in regions]


def _scaled(outline: _Outline, by: float) -> _Outline:
    def to(p: tuple[float, float]) -> tuple[float, float]:
        return (p[0] / by, p[1] / by)

    return _Outline(
        to(outline.start), [([to(c) for c in cs], to(e)) for cs, e in outline.segments]
    )


class Text:
    """Lettering on a workplane. `sketches` holds one sketch for each separate region."""

    def __init__(self, sketches: list["Sketch2D"]) -> None:
        self.sketches = sketches

    def extrude(self, depth_or_dir: ScalarLike | Sequence[ScalarLike]) -> "SolidRef":
        """Extrude all the letters into one solid, as `Sketch2D.extrude` does."""
        solids = [sketch.extrude(depth_or_dir) for sketch in self.sketches]
        # Joined in pairs, so that no letter goes through more joins than it must.
        while len(solids) > 1:
            pairs = [a | b for a, b in zip(solids[::2], solids[1::2])]
            solids = pairs + solids[2 * len(pairs) :]
        return solids[0]


def lettering(
    frame: "Frame",
    text: str,
    size: ScalarLike,
    font: FontLike,
    x: ScalarLike,
    y: ScalarLike,
    halign: str,
    valign: str,
    spacing: float,
    leading: Optional[float],
    font_index: int,
    variations: Optional[Mapping[str, float]],
    features: Optional[Mapping[str, Any]],
) -> Text:
    """The sketches of `text` on `frame`. `Frame.text` describes the arguments."""
    if halign not in _ACROSS:
        raise ValueError(f"halign must be one of {_ACROSS}, not {halign!r}")
    if valign not in _UPRIGHT:
        raise ValueError(f"valign must be one of {_UPRIGHT}, not {valign!r}")
    regions = _set(
        text, font, font_index, variations, features, spacing, leading, halign, valign
    )
    owner = frame._model
    symbolic = any(isinstance(v, Expr) for v in (size, x, y))
    if symbolic:
        size, x, y = (as_expr(v, owner=owner) for v in (size, x, y))

    def place(p: tuple[float, float]) -> tuple[ScalarLike, ScalarLike]:
        return (x + size * p[0], y + size * p[1])

    def sketch(outline: _Outline) -> "Sketch2D":
        drawn = frame.sketch().move_to(*place(outline.start))
        for controls, end in outline.segments:
            if controls:
                drawn.bezier_to(*place(end), controls=[place(c) for c in controls])
            else:
                drawn.line_to(*place(end))
        return drawn

    sketches = []
    for outer, holes in regions:
        drawn = sketch(outer)
        for hole in holes:
            drawn.hole(sketch(hole))
        sketches.append(drawn)
    return Text(sketches)
