"""Choosing faces and edges of a part by what they are and where they lie."""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING, Any, Optional, Sequence, TypeVar, Union

from .expr import ScalarLike, as_expr

if TYPE_CHECKING:
    from .cad import SolidRef

Vec3 = tuple[float, float, float]
_P = TypeVar("_P", bound="_Pick")


@dataclass(frozen=True)
class Face:
    """A face of a built part."""

    index: int
    # Stays the same when dimensions change. Pieces of one face share it.
    name: str
    # plane, cylinder, cone, sphere, torus, helix or spline.
    kind: str
    area: float
    # The centroid, which need not lie on the face.
    center: Vec3
    # The outward normal of a flat face.
    normal: Optional[Vec3]
    # The axis of a round face that has one, as a point and a direction.
    axis: Optional[tuple[Vec3, Vec3]]
    # Of a cylinder or a ball, or of the tube of a ring or a coil.
    radius: Optional[float]
    # Whether a round face goes around empty space, as in a hole.
    hollow: bool
    # Indices of the edges around it.
    edges: tuple[int, ...]


@dataclass(frozen=True)
class Edge:
    """An edge of a built part."""

    index: int
    # Indices and names of the faces on both sides.
    faces: tuple[int, int]
    between: tuple[str, str]
    # line, circle (also a part of one) or other.
    kind: str
    # convex where material sticks out, concave in a groove, or smooth.
    fold: str
    length: float
    center: Vec3
    # The direction of a line, or the axis of a circle.
    direction: Optional[Vec3]
    radius: Optional[float]
    # None for an edge that closes on itself.
    ends: Optional[tuple[Vec3, Vec3]]


def _tuples(x: Any) -> Any:
    return tuple(_tuples(v) for v in x) if isinstance(x, list) else x


def _record(kind: Any, fields: dict[str, Any]) -> Any:
    return kind(**{k: _tuples(v) for k, v in fields.items()})


class _Pick:
    """Steps that narrow a choice down. Each method returns a new pick."""

    _other: str

    def __init__(self, part: "SolidRef", steps: tuple[dict[str, Any], ...] = ()) -> None:
        self._part = part
        self._steps = steps

    def _then(self: _P, by: str, **what: Any) -> _P:
        return type(self)(self._part, (*self._steps, {"by": by, **what}))

    def _value(self, x: ScalarLike) -> dict[str, Any]:
        return as_expr(x, owner=self._part._model).to_dict()

    def _vector(self, v: Sequence[ScalarLike]) -> list[dict[str, Any]]:
        if len(v) != 3:
            raise ValueError(f"Expected 3-vector, got length {len(v)}")
        return [self._value(x) for x in v]

    def _of(self, part: "SolidRef") -> list[dict[str, Any]]:
        """The steps, for use on this part."""
        if part._model is not self._part._model or part.node_id != self._part.node_id:
            raise ValueError("a pick only works on the part it was made from")
        return list(self._steps)

    def _same(self, other: Any, kind: type) -> list[dict[str, Any]]:
        if not isinstance(other, kind):
            raise TypeError(f"expected a {kind.__name__}, got {type(other).__name__}")
        return other._of(self._part)

    def kind(self: _P, kind: str) -> _P:
        """Those of one kind. See `Face.kind` and `Edge.kind`."""
        return self._then("kind", kind=str(kind))

    def radius(self: _P, radius: ScalarLike, *, tol: ScalarLike = 1e-6) -> _P:
        """Round ones with this radius."""
        return self._then("radius", radius=self._value(radius), tol=self._value(tol))

    def farthest(self: _P, direction: Sequence[ScalarLike]) -> _P:
        """Those whose centres lie farthest in a direction, all of them if level."""
        return self._then("farthest", direction=self._vector(direction))

    def near(self: _P, point: Sequence[ScalarLike]) -> _P:
        """The one that passes nearest to a point. A tie is an error."""
        return self._then("near", point=self._vector(point))

    def __or__(self: _P, other: _P) -> _P:
        return self._then("or", **{self._other: self._same(other, type(self))})

    def __sub__(self: _P, other: _P) -> _P:
        return self._then("except", **{self._other: self._same(other, type(self))})


class FacePick(_Pick):
    """Some faces of a part, chosen again whenever the part is built.

    Starts with all faces. `part.faces().kind("plane").farthest((0, 0, 1))` is
    the highest flat face. `a | b` has the faces of both, and `a - b` those of
    `a` alone. A pick selects only: it has no derivative of its own.
    """

    _other = "faces"

    def named(self, *names: str) -> "FacePick":
        """Faces with these names, such as `n0:top`. See `Face.name`."""
        return self._then("named", names=[str(n) for n in names])

    def facing(self, direction: Sequence[ScalarLike], *, tol_deg: ScalarLike = 1e-3) -> "FacePick":
        """Flat faces whose outward normal has this direction."""
        return self._then("facing", direction=self._vector(direction), tol_deg=self._value(tol_deg))

    def holes(self) -> "FacePick":
        """Round faces around empty space, such as the wall of a drilled hole."""
        return self._then("hollow", hollow=True)

    def largest(self) -> "FacePick":
        """The face with the most area, or several if equal."""
        return self._then("largest")

    def beside(self, faces: "FacePick") -> "FacePick":
        """Faces that share an edge with one of the other pick, without those."""
        return self._then("beside", faces=self._same(faces, FacePick))

    def edges(self) -> "EdgePick":
        """The edges around these faces."""
        return EdgePick(self._part).of(self)


class EdgePick(_Pick):
    """Some edges of a part, chosen again whenever the part is built.

    Starts with all edges. Fillets and chamfers leave smooth ones out.
    """

    _other = "edges"

    def convex(self) -> "EdgePick":
        """Edges where material sticks out."""
        return self._then("fold", fold="convex")

    def concave(self) -> "EdgePick":
        """Edges in a groove, as where a post stands on a plate."""
        return self._then("fold", fold="concave")

    def along(self, direction: Sequence[ScalarLike], *, tol_deg: ScalarLike = 1e-3) -> "EdgePick":
        """Straight edges with this direction, either way."""
        return self._then("along", direction=self._vector(direction), tol_deg=self._value(tol_deg))

    def longest(self) -> "EdgePick":
        """The longest edge, or several if equal."""
        return self._then("longest")

    def of(self, faces: FacePick) -> "EdgePick":
        """Edges of these faces."""
        return self._then("of", faces=self._same(faces, FacePick))

    def between(self, a: FacePick, b: FacePick) -> "EdgePick":
        """Edges where a face of one pick meets a face of the other."""
        return self._then("between", a=self._same(a, FacePick), b=self._same(b, FacePick))


Pick = Union[FacePick, EdgePick]
