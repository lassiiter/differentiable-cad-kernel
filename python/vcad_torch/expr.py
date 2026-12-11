"""Symbolic scalar expressions compiled to native Rust ASTs for zero-GIL CAD probes."""

from __future__ import annotations

from typing import Any, Union

ScalarLike = Union["Expr", float, int]


def as_expr(val: ScalarLike) -> "Expr":
    if isinstance(val, Expr):
        return val
    if isinstance(val, (int, float)) and not isinstance(val, bool):
        return Expr({"op": "const", "value": float(val)})
    raise TypeError(f"Expected Expr, int, or float, got {type(val).__name__}")


class Expr:
    """Immutable scalar expression tree referencing compiled parameter indices."""

    __slots__ = ("_node",)

    def __init__(self, node: dict[str, Any]) -> None:
        self._node = node

    def to_dict(self) -> dict[str, Any]:
        return self._node

    def __neg__(self) -> "Expr":
        return Expr({"op": "neg", "a": self._node})

    def __pos__(self) -> "Expr":
        return self

    def __abs__(self) -> "Expr":
        return Expr({"op": "abs", "a": self._node})

    def __add__(self, other: ScalarLike) -> "Expr":
        return Expr({"op": "add", "a": self._node, "b": as_expr(other)._node})

    def __radd__(self, other: ScalarLike) -> "Expr":
        return Expr({"op": "add", "a": as_expr(other)._node, "b": self._node})

    def __sub__(self, other: ScalarLike) -> "Expr":
        return Expr({"op": "sub", "a": self._node, "b": as_expr(other)._node})

    def __rsub__(self, other: ScalarLike) -> "Expr":
        return Expr({"op": "sub", "a": as_expr(other)._node, "b": self._node})

    def __mul__(self, other: ScalarLike) -> "Expr":
        return Expr({"op": "mul", "a": self._node, "b": as_expr(other)._node})

    def __rmul__(self, other: ScalarLike) -> "Expr":
        return Expr({"op": "mul", "a": as_expr(other)._node, "b": self._node})

    def __truediv__(self, other: ScalarLike) -> "Expr":
        return Expr({"op": "div", "a": self._node, "b": as_expr(other)._node})

    def __rtruediv__(self, other: ScalarLike) -> "Expr":
        return Expr({"op": "div", "a": as_expr(other)._node, "b": self._node})

    def __pow__(self, other: ScalarLike) -> "Expr":
        return Expr({"op": "pow", "a": self._node, "b": as_expr(other)._node})

    def __rpow__(self, other: ScalarLike) -> "Expr":
        return Expr({"op": "pow", "a": as_expr(other)._node, "b": self._node})

    def __repr__(self) -> str:
        return f"Expr({self._node!r})"


def sin(x: ScalarLike) -> Expr:
    return Expr({"op": "sin", "a": as_expr(x).to_dict()})


def cos(x: ScalarLike) -> Expr:
    return Expr({"op": "cos", "a": as_expr(x).to_dict()})


def tan(x: ScalarLike) -> Expr:
    return Expr({"op": "tan", "a": as_expr(x).to_dict()})


def atan2(y: ScalarLike, x: ScalarLike) -> Expr:
    return Expr({"op": "atan2", "y": as_expr(y).to_dict(), "x": as_expr(x).to_dict()})


def sqrt(x: ScalarLike) -> Expr:
    return Expr({"op": "sqrt", "a": as_expr(x).to_dict()})


def minimum(a: ScalarLike, b: ScalarLike) -> Expr:
    return Expr({"op": "min", "a": as_expr(a).to_dict(), "b": as_expr(b).to_dict()})


def maximum(a: ScalarLike, b: ScalarLike) -> Expr:
    return Expr({"op": "max", "a": as_expr(a).to_dict(), "b": as_expr(b).to_dict()})
