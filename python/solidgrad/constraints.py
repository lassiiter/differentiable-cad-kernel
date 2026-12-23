"""Sketches whose points are found from constraints between them.

Points are drawn roughly where they belong. Constraints such as `parallel`,
`tangent` or `distance` then say what must hold, and the solved coordinates
are expressions like any other, with exact derivatives in every parameter.

The solution is the closest one to the sketch as drawn, near it. So whatever
the constraints leave open stays about where it was drawn, and drawing decides
between solutions such as a triangle and its mirror image. Drawn positions may
depend on parameters, which helps where a parameter can change a lot.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Any, Callable, NamedTuple, Optional, Sequence, Union

from .expr import Expr, ScalarLike, as_expr, atan2, cos, radians, sin, sqrt

if TYPE_CHECKING:
    from .cad import Model


class Point(NamedTuple):
    """A point of a sketch. It can stand wherever a pair of coordinates can."""

    x: Expr
    y: Expr


def _between(p: Point, q: Point) -> Point:
    return Point(q.x - p.x, q.y - p.y)


def _dot(a: Point, b: Point) -> Expr:
    return a.x * b.x + a.y * b.y


def _cross(a: Point, b: Point) -> Expr:
    return a.x * b.y - a.y * b.x


def _norm(a: Point) -> Expr:
    return sqrt(_dot(a, a))


@dataclass(frozen=True)
class Line:
    """A straight side. Constraints treat it as endless unless they measure its length."""

    start: Point
    end: Point

    @property
    def way(self) -> Point:
        return _between(self.start, self.end)

    @property
    def length(self) -> Expr:
        return _norm(self.way)

    def to_dict(self) -> dict[str, Any]:
        """This side as part of a sketch."""
        ends = {"start": self.start, "end": self.end}
        return {"kind": "line", **{k: [c.to_dict() for c in p] for k, p in ends.items()}}


@dataclass(frozen=True)
class Circle:
    """A whole circle."""

    center: Point
    radius: Expr


@dataclass(frozen=True)
class Arc:
    """Part of a circle, from `start` to `end`."""

    start: Point
    end: Point
    center: Point
    ccw: bool = True

    @property
    def radius(self) -> Expr:
        return _norm(_between(self.center, self.start))

    def to_dict(self) -> dict[str, Any]:
        """This side as part of a sketch."""
        ends = {"start": self.start, "end": self.end, "center": self.center}
        points = {k: [c.to_dict() for c in p] for k, p in ends.items()}
        return {"kind": "arc", **points, "ccw": self.ccw}


Curve = Union[Line, Arc, Circle]
PointLike = Sequence[ScalarLike]


@dataclass(frozen=True)
class Freedom:
    """What the constraints of one sketch leave open."""

    # Which sketch, counting the calls of `Model.constraints`.
    sketch: int
    # How many ways the sketch can still move with every constraint kept.
    free: int
    # Constraints that follow from the ones before them.
    redundant: list[str] = field(default_factory=list)


def _off(p: Point, line: Line) -> Expr:
    """How far a point is to the left of a line."""
    return _cross(line.way, _between(line.start, p)) / line.length


class Constraints:
    """Points and values to be found, and the equations they must satisfy.

    Made by `Model.constraints`. A pair of plain numbers or expressions can be
    used in place of a point and stays where it is. Later sketches can refer to
    points of earlier ones, and do not move them.

    Every constraint takes a `name` for messages. By default that is its kind
    and its place in the order of constraints, such as `parallel 3`.
    """

    def __init__(self, model: "Model") -> None:
        self._model = model
        self._unknowns: list[dict[str, Any]] = []
        # Written out last, when it is known which points are the same.
        self._rules: list[tuple[str, Callable[[], list[Expr]]]] = []
        self._count = 0
        self._same: dict[str, str] = {}

    # Things to be found

    def value(self, drawn: ScalarLike) -> Expr:
        """A free number, drawn with this value."""
        guess = as_expr(drawn, owner=self._model)
        out = self._model._solved()
        index = out.to_dict()["index"]
        self._unknowns.append({"index": index, "guess": guess.to_dict()})
        return out

    def point(self, x: ScalarLike, y: ScalarLike) -> Point:
        """A free point, drawn here."""
        return Point(self.value(x), self.value(y))

    def line(self, start: PointLike, end: PointLike) -> Line:
        """A line between two points."""
        return Line(self._point(start), self._point(end))

    def arc(
        self, start: PointLike, end: PointLike, *, center: PointLike, ccw: bool = True
    ) -> Arc:
        """An arc between two points. They are kept at one distance from the center."""
        out = Arc(self._point(start), self._point(end), self._point(center), bool(ccw))
        self._rule("arc", None, lambda: [out.radius - _norm(_between(out.center, out.end))])
        return out

    def circle(self, center: PointLike, radius: ScalarLike) -> Circle:
        """A circle with a free radius, drawn with this one."""
        return Circle(self._point(center), self.value(radius))

    # Constraints

    def zero(self, expr: ScalarLike, *, name: Optional[str] = None) -> None:
        """Any expression of points, values and parameters that must be zero."""
        e = as_expr(expr, owner=self._model)
        self._rule("zero", name, lambda: [e])

    def equal(
        self, a: Curve | ScalarLike, b: Curve | ScalarLike, *, name: Optional[str] = None
    ) -> None:
        """Lines of equal length, circles or arcs of equal radius, or two equal expressions."""
        if isinstance(a, Line) != isinstance(b, Line):
            raise TypeError("equal compares two lines, two circles or arcs, or two expressions")
        a, b = self._measure(a), self._measure(b)
        self._rule("equal", name, lambda: [a - b])

    def length(self, line: Line, length: ScalarLike, *, name: Optional[str] = None) -> None:
        """The length of a line."""
        d = as_expr(length, owner=self._model)
        self._rule("length", name, lambda: [line.length - d])

    def radius(
        self, circle: Circle | Arc, radius: ScalarLike, *, name: Optional[str] = None
    ) -> None:
        """The radius of a circle or arc."""
        r = as_expr(radius, owner=self._model)
        self._rule("radius", name, lambda: [circle.radius - r])

    def distance(
        self,
        a: PointLike,
        b: PointLike | Line,
        distance: ScalarLike,
        *,
        name: Optional[str] = None,
    ) -> None:
        """The distance of a point from another point, or from a line. It stays on the side where it is drawn."""
        p, d = self._point(a), as_expr(distance, owner=self._model)
        if isinstance(b, Line):
            self._rule("distance", name, lambda: [abs(_off(p, b)) - d])
        else:
            q = self._point(b)
            self._rule("distance", name, lambda: [_norm(_between(p, q)) - d])

    def coincident(self, a: PointLike, b: PointLike, *, name: Optional[str] = None) -> None:
        """Two points in one place."""
        p, q = self._point(a), self._point(b)
        self._same[self._place(p)] = self._place(q)
        self._rule("coincident", name, lambda: list(_between(p, q)))

    def on(self, point: PointLike, curve: Curve, *, name: Optional[str] = None) -> None:
        """A point on a line or circle, or on the continuation of a side."""
        p = self._point(point)
        if isinstance(curve, Line):
            self._rule("on", name, lambda: [_off(p, curve)])
        else:
            self._rule(
                "on", name, lambda: [_norm(_between(curve.center, p)) - curve.radius]
            )

    def horizontal(self, line: Line, *, name: Optional[str] = None) -> None:
        """A line along the sketch's x axis."""
        self._rule("horizontal", name, lambda: [line.way.y])

    def vertical(self, line: Line, *, name: Optional[str] = None) -> None:
        """A line along the sketch's y axis."""
        self._rule("vertical", name, lambda: [line.way.x])

    def parallel(self, a: Line, b: Line, *, name: Optional[str] = None) -> None:
        """Two parallel lines. They may point opposite ways."""
        self._rule(
            "parallel", name, lambda: [_cross(a.way, b.way) / (a.length * b.length)]
        )

    def perpendicular(self, a: Line, b: Line, *, name: Optional[str] = None) -> None:
        """Two lines at a right angle."""
        self._rule(
            "perpendicular", name, lambda: [_dot(a.way, b.way) / (a.length * b.length)]
        )

    def angle(
        self, a: Line, b: Line, degrees: ScalarLike, *, name: Optional[str] = None
    ) -> None:
        """How far to turn counterclockwise from the direction of `a` to that of `b`."""
        t = radians(as_expr(degrees, owner=self._model))

        def rule() -> list[Expr]:
            across, along = _cross(a.way, b.way), _dot(a.way, b.way)
            # The angle that is left, so that it is zero and not half a turn.
            left = atan2(across * cos(t) - along * sin(t), along * cos(t) + across * sin(t))
            return [left]

        self._rule("angle", name, rule)

    def collinear(self, a: Line, b: Line, *, name: Optional[str] = None) -> None:
        """Two lines on one line."""
        self._rule("collinear", name, lambda: [_off(b.start, a), _off(b.end, a)])

    def concentric(
        self, a: Circle | Arc, b: Circle | Arc, *, name: Optional[str] = None
    ) -> None:
        """Two circles or arcs with one center."""
        self.coincident(a.center, b.center, name=name or f"concentric {self._count + 1}")

    def midpoint(self, point: PointLike, line: Line, *, name: Optional[str] = None) -> None:
        """A point halfway along a line."""
        p = self._point(point)

        def rule() -> list[Expr]:
            a, b = _between(p, line.start), _between(p, line.end)
            return [a.x + b.x, a.y + b.y]

        self._rule("midpoint", name, rule)

    def symmetric(
        self, a: PointLike, b: PointLike, line: Line, *, name: Optional[str] = None
    ) -> None:
        """Two points that mirror each other in a line."""
        p, q = self._point(a), self._point(b)
        self._rule(
            "symmetric",
            name,
            lambda: [_off(p, line) + _off(q, line), _dot(_between(p, q), line.way) / line.length],
        )

    def tangent(
        self, a: Curve, b: Curve, *, inside: bool = False, name: Optional[str] = None
    ) -> None:
        """Curves that touch without crossing.

        Where the two share an end, or ends that are `coincident`, they are
        tangent there. Otherwise they touch somewhere. `inside` puts one of two
        circles inside the other.
        """
        if isinstance(a, Line) and isinstance(b, Line):
            raise TypeError("two lines cannot be tangent; use collinear")
        if isinstance(b, Line):
            a, b = b, a

        def rule() -> list[Expr]:
            shared = self._shared(a, b)
            if shared is not None:
                spoke = _between(b.center, shared)
                if isinstance(a, Line):
                    return [_dot(spoke, a.way) / (_norm(spoke) * a.length)]
                other = _between(a.center, shared)
                return [_cross(spoke, other) / (_norm(spoke) * _norm(other))]
            if isinstance(a, Line):
                return [abs(_off(b.center, a)) - b.radius]
            apart = _norm(_between(a.center, b.center))
            if inside:
                return [apart - abs(a.radius - b.radius)]
            return [apart - (a.radius + b.radius)]

        self._rule("tangent", name, rule)

    def to_dict(self) -> dict[str, Any]:
        """The system of equations as part of a program."""
        equations = [
            {"name": name, "zero": as_expr(e, owner=self._model).to_dict()}
            for name, rule in self._rules
            for e in rule()
        ]
        return {"unknowns": list(self._unknowns), "equations": equations}

    # Helpers

    def _rule(self, kind: str, name: Optional[str], rule: Callable[[], list[Expr]]) -> None:
        self._count += 1
        self._rules.append((name or f"{kind} {self._count}", rule))

    def _point(self, p: PointLike) -> Point:
        if len(p) != 2:
            raise ValueError(f"Expected 2D point, got length {len(p)}")
        return Point(*(as_expr(c, owner=self._model) for c in p))

    def _measure(self, a: Curve | ScalarLike) -> Expr:
        if isinstance(a, Line):
            return a.length
        if isinstance(a, (Arc, Circle)):
            return a.radius
        return as_expr(a, owner=self._model)

    def _place(self, p: Point) -> str:
        """A key that points known to be in one place have in common."""
        key = repr([c.to_dict() for c in p])
        while key in self._same and self._same[key] != key:
            key = self._same[key]
        return key

    def _shared(self, a: Curve, b: Curve) -> Optional[Point]:
        if isinstance(a, Circle) or isinstance(b, Circle):
            return None
        places = {self._place(p) for p in (b.start, b.end)}
        return next((p for p in (a.start, a.end) if self._place(p) in places), None)
