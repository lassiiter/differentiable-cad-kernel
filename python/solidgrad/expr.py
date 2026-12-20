"""Symbolic scalar expressions compiled to native Rust ASTs for zero-GIL CAD evaluation."""

from __future__ import annotations

import math
import numbers
from typing import Any, Optional, Union

ScalarLike = Union["Expr", numbers.Real, float, int]


def _try_as_expr(val: Any) -> Optional["Expr"]:
    if isinstance(val, Expr):
        return val
    if isinstance(val, numbers.Real) and not isinstance(val, bool):
        return Expr({"op": "const", "value": float(val)}, owner=None)
    return None


def as_expr(val: ScalarLike, *, owner: Any = None) -> "Expr":
    """Convert a Python/NumPy real scalar or `Expr` to an `Expr`, validating model ownership."""
    e = _try_as_expr(val)
    if e is None:
        raise TypeError(f"Expected Expr or real number, got {type(val).__name__}")
    if owner is not None and e._owner is not None and e._owner is not owner:
        raise ValueError(
            "Cannot use a parameter Expr belonging to a different solidgrad.Model instance"
        )
    return e


def _merge_owner(a: "Expr", b: "Expr") -> Any:
    if a._owner is None:
        return b._owner
    if b._owner is None or a._owner is b._owner:
        return a._owner
    raise ValueError(
        "Cannot combine parameter Exprs belonging to different solidgrad.Model instances"
    )


class Expr:
    """Immutable scalar expression tree referencing compiled parameter indices of one `Model`."""

    __slots__ = ("_node", "_owner")

    def __init__(self, node: dict[str, Any], owner: Any = None) -> None:
        self._node = node
        self._owner = owner

    @property
    def owner(self) -> Any:
        return self._owner

    def to_dict(self) -> dict[str, Any]:
        return self._node

    def __neg__(self) -> "Expr":
        return Expr({"op": "neg", "a": self._node}, owner=self._owner)

    def __pos__(self) -> "Expr":
        return self

    def __abs__(self) -> "Expr":
        return Expr({"op": "abs", "a": self._node}, owner=self._owner)

    def _binop(self, op: str, other: Any, *, reverse: bool = False) -> Any:
        rhs = _try_as_expr(other)
        if rhs is None:
            return NotImplemented
        owner = _merge_owner(self, rhs)
        a_node, b_node = (rhs._node, self._node) if reverse else (self._node, rhs._node)
        return Expr({"op": op, "a": a_node, "b": b_node}, owner=owner)

    def __add__(self, other: Any) -> Any:
        return self._binop("add", other)

    def __radd__(self, other: Any) -> Any:
        return self._binop("add", other, reverse=True)

    def __sub__(self, other: Any) -> Any:
        return self._binop("sub", other)

    def __rsub__(self, other: Any) -> Any:
        return self._binop("sub", other, reverse=True)

    def __mul__(self, other: Any) -> Any:
        return self._binop("mul", other)

    def __rmul__(self, other: Any) -> Any:
        return self._binop("mul", other, reverse=True)

    def __truediv__(self, other: Any) -> Any:
        return self._binop("div", other)

    def __rtruediv__(self, other: Any) -> Any:
        return self._binop("div", other, reverse=True)

    def __pow__(self, other: Any) -> Any:
        return self._binop("pow", other)

    def __rpow__(self, other: Any) -> Any:
        return self._binop("pow", other, reverse=True)

    def __repr__(self) -> str:
        return f"Expr({self._node!r})"


def _unary(op: str, x: ScalarLike) -> Expr:
    ex = as_expr(x)
    return Expr({"op": op, "a": ex.to_dict()}, owner=ex.owner)


def sin(x: ScalarLike) -> Expr:
    """Sine of `x` (radians)."""
    return _unary("sin", x)


def cos(x: ScalarLike) -> Expr:
    """Cosine of `x` (radians)."""
    return _unary("cos", x)


def tan(x: ScalarLike) -> Expr:
    """Tangent of `x` (radians)."""
    return _unary("tan", x)


def asin(x: ScalarLike) -> Expr:
    """Arcsine of `x` in `[-1, 1]` (returns radians)."""
    return _unary("asin", x)


def acos(x: ScalarLike) -> Expr:
    """Arccosine of `x` in `[-1, 1]` (returns radians)."""
    return _unary("acos", x)


def atan(x: ScalarLike) -> Expr:
    """Arctangent of `x` (returns radians)."""
    return _unary("atan", x)


def atan2(y: ScalarLike, x: ScalarLike) -> Expr:
    """Two-argument arctangent `atan2(y, x)` (returns radians)."""
    ey, ex = as_expr(y), as_expr(x)
    return Expr({"op": "atan2", "y": ey.to_dict(), "x": ex.to_dict()}, owner=_merge_owner(ey, ex))


def exp(x: ScalarLike) -> Expr:
    """Natural exponential `e^x`."""
    return _unary("exp", x)


def log(x: ScalarLike) -> Expr:
    """Natural logarithm `ln(x)` for `x > 0`."""
    return _unary("log", x)


def sqrt(x: ScalarLike) -> Expr:
    """Square root of `x >= 0`."""
    return _unary("sqrt", x)


def radians(deg: ScalarLike) -> Expr:
    """Convert degrees to radians."""
    return as_expr(deg) * (math.pi / 180.0)


def degrees(rad: ScalarLike) -> Expr:
    """Convert radians to degrees."""
    return as_expr(rad) * (180.0 / math.pi)


def minimum(a: ScalarLike, b: ScalarLike) -> Expr:
    """Elementwise minimum `min(a, b)`."""
    ea, eb = as_expr(a), as_expr(b)
    return Expr({"op": "min", "a": ea.to_dict(), "b": eb.to_dict()}, owner=_merge_owner(ea, eb))


def maximum(a: ScalarLike, b: ScalarLike) -> Expr:
    """Elementwise maximum `max(a, b)`."""
    ea, eb = as_expr(a), as_expr(b)
    return Expr({"op": "max", "a": ea.to_dict(), "b": eb.to_dict()}, owner=_merge_owner(ea, eb))


def clamp(x: ScalarLike, lo: ScalarLike, hi: ScalarLike) -> Expr:
    """Clamp `x` to `[lo, hi]`."""
    ex, elo, ehi = as_expr(x), as_expr(lo), as_expr(hi)
    owner = _merge_owner(ex, elo)
    owner = _merge_owner(Expr({}, owner=owner), ehi)
    return Expr(
        {"op": "clamp", "a": ex.to_dict(), "lo": elo.to_dict(), "hi": ehi.to_dict()},
        owner=owner,
    )
