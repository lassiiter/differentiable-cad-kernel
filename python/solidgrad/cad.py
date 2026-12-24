"""Pythonic parametric CAD builder API compiling to native Rust `solidgrad-core` DAGs."""

from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Mapping, Optional, Sequence

import torch

from . import _solidgrad
from .autograd import (
    BRepDiffFunction, BRepDiffNormalsFunction, CaptureMeta,
    _AtPoints, _Integrals, _Measured, _PlateInertia, _PlateIntegral, _capture_for_forward,
)
from .constraints import Arc, Constraints, Freedom, Line
from .expr import Expr, ScalarLike, as_expr, cos, sin
from .mesh_frame import MeshFrame
from .pick import Edge, EdgePick, Face, FacePick, _record
from .section import Section, cut
from .step import StepPart
from .text import FontLike, Text, lettering

_VALID_OPEN_FACE_KEYS = frozenset({"name", "point", "normal"})


def _vec3_dict(v: Sequence[ScalarLike], *, owner: Any) -> list[dict[str, Any]]:
    if len(v) != 3:
        raise ValueError(f"Expected 3-vector, got length {len(v)}")
    return [
        as_expr(v[0], owner=owner).to_dict(),
        as_expr(v[1], owner=owner).to_dict(),
        as_expr(v[2], owner=owner).to_dict(),
    ]


def _face_dict(face: Any, *, owner: Any, what: str) -> dict[str, Any]:
    """A face selector: a dict with a name, a point or an outward normal."""
    if not isinstance(face, dict):
        raise TypeError(f"{what} must be a dict, got {type(face).__name__}")
    unknown = set(face.keys()) - _VALID_OPEN_FACE_KEYS
    if unknown:
        raise ValueError(
            f"{what} has unknown keys {sorted(unknown)}; "
            f"valid keys are {sorted(_VALID_OPEN_FACE_KEYS)}"
        )
    entry: dict[str, Any] = {}
    if face.get("name") is not None:
        entry["name"] = str(face["name"])
    for key in ("point", "normal"):
        if face.get(key) is not None:
            entry[key] = _vec3_dict(face[key], owner=owner)
    if not entry:
        raise ValueError(f"{what} must specify at least one of 'name', 'point', or 'normal'")
    return entry


def _radii_list(radii: Sequence[Any], *, owner: Any) -> list[list[dict[str, Any]]]:
    """Radii at equal steps along an edge, or pairs of a share of its length and a radius."""
    pairs = [isinstance(r, (tuple, list)) for r in radii]
    if len(pairs) < 2 or any(pairs) != all(pairs):
        raise ValueError("a changing radius needs two or more radii, or (share, radius) pairs")
    if not pairs[0]:
        last = len(pairs) - 1
        radii = [(k / last, r) for k, r in enumerate(radii)]
    if any(len(r) != 2 for r in radii):
        raise ValueError("each pair is a share of the edge's length and the radius there")
    return [_pt2_dict(r, owner=owner) for r in radii]


def _pt2_dict(p: Sequence[ScalarLike], *, owner: Any) -> list[dict[str, Any]]:
    if len(p) != 2:
        raise ValueError(f"Expected 2D point, got length {len(p)}")
    return [as_expr(p[0], owner=owner).to_dict(), as_expr(p[1], owner=owner).to_dict()]


def _cross3(
    a: Sequence[ScalarLike], b: Sequence[ScalarLike], *, owner: Any
) -> tuple[Expr, Expr, Expr]:
    ax, ay, az = as_expr(a[0], owner=owner), as_expr(a[1], owner=owner), as_expr(a[2], owner=owner)
    bx, by, bz = as_expr(b[0], owner=owner), as_expr(b[1], owner=owner), as_expr(b[2], owner=owner)
    return (ay * bz - az * by, az * bx - ax * bz, ax * by - ay * bx)


def _hole_dict(hole: Any, *, owner: Any) -> dict[str, Any]:
    if isinstance(hole, dict):
        if "segments" in hole:
            return {"segments": hole["segments"]}
        if "points" in hole:
            return {"points": [_pt2_dict(p, owner=owner) for p in hole["points"]]}
        raise ValueError("Hole dict must contain 'points' or 'segments'")
    return {"points": [_pt2_dict(p, owner=owner) for p in hole]}


def _profile_dict(
    points: Sequence[Sequence[ScalarLike]] = (),
    *,
    owner: Any,
    origin: Sequence[ScalarLike] = (0.0, 0.0, 0.0),
    x_dir: Sequence[ScalarLike] = (1.0, 0.0, 0.0),
    y_dir: Sequence[ScalarLike] = (0.0, 1.0, 0.0),
    segments: Optional[Sequence[dict[str, Any]]] = None,
) -> dict[str, Any]:
    if segments:
        return {
            "origin": _vec3_dict(origin, owner=owner),
            "x_dir": _vec3_dict(x_dir, owner=owner),
            "y_dir": _vec3_dict(y_dir, owner=owner),
            "segments": list(segments),
        }
    if len(points) < 3:
        raise ValueError("Sketch profile requires segments or at least 3 2D points")
    return {
        "origin": _vec3_dict(origin, owner=owner),
        "x_dir": _vec3_dict(x_dir, owner=owner),
        "y_dir": _vec3_dict(y_dir, owner=owner),
        "points": [_pt2_dict(p, owner=owner) for p in points],
    }


@dataclass(frozen=True)
class ParamSpec:
    """Metadata for one scalar design parameter of a `Model`."""

    name: str
    index: int
    init: float
    bounds: Optional[tuple[float, float]] = None


class SolidRef:
    """Immutable handle to a CAD solid node inside a `Model` DAG."""

    def __init__(self, model: "Model", node_id: int) -> None:
        self._model = model
        self._node_id = node_id

    @property
    def node_id(self) -> int:
        return self._node_id

    def _check_same_model(self, other: "SolidRef") -> None:
        if not isinstance(other, SolidRef) or other._model is not self._model:
            raise ValueError("Boolean operands must belong to the same solidgrad.Model")

    def _expr(self, val: ScalarLike) -> dict[str, Any]:
        return as_expr(val, owner=self._model).to_dict()

    def faces(self) -> FacePick:
        """All faces, to narrow down for `shell_open` or `CompiledProgram.faces`."""
        return FacePick(self)

    def edges(self) -> EdgePick:
        """All edges, to narrow down for a fillet, a chamfer or `CompiledProgram.edges`."""
        return EdgePick(self)

    def union(self, other: "SolidRef") -> "SolidRef":
        """Exact B-rep Boolean union (`self | other`)."""
        self._check_same_model(other)
        return self._model._add_node({"op": "union", "a": self._node_id, "b": other._node_id})

    def difference(self, other: "SolidRef") -> "SolidRef":
        """Exact B-rep Boolean difference (`self - other`)."""
        self._check_same_model(other)
        return self._model._add_node({"op": "difference", "a": self._node_id, "b": other._node_id})

    def blind_drill(self, other: "SolidRef") -> "SolidRef":
        """Subtract a drill that ends inside this solid. The same as `self - other`."""
        return self - other

    def intersection(self, other: "SolidRef") -> "SolidRef":
        """Exact B-rep Boolean intersection (`self & other`)."""
        self._check_same_model(other)
        return self._model._add_node({"op": "intersection", "a": self._node_id, "b": other._node_id})

    def __or__(self, other: "SolidRef") -> "SolidRef":
        return self.union(other)

    def __sub__(self, other: "SolidRef") -> "SolidRef":
        return self.difference(other)

    def __and__(self, other: "SolidRef") -> "SolidRef":
        return self.intersection(other)

    def fillet(self, radius: ScalarLike) -> "SolidRef":
        """Rolling-ball fillet of radius `radius` applied to all edges of the solid."""
        return self._model._add_node(
            {"op": "fillet", "target": self._node_id, "radius": self._expr(radius)}
        )

    def chamfer(self, distance: ScalarLike) -> "SolidRef":
        """Equal-distance planar chamfer of size `distance` applied to all edges."""
        return self._model._add_node(
            {"op": "chamfer", "target": self._node_id, "distance": self._expr(distance)}
        )

    def shell(self, thickness: ScalarLike) -> "SolidRef":
        """Hollow the closed solid inward by `thickness` (fails closed if analytic offset degrades)."""
        return self._model._add_node(
            {"op": "shell", "target": self._node_id, "thickness": self._expr(thickness)}
        )

    def shell_open(
        self,
        thickness: ScalarLike,
        open_faces: FacePick | Sequence[FacePick | dict[str, Any]],
    ) -> "SolidRef":
        """Hollow the solid inward by `thickness` while removing the selected `open_faces`.

        `open_faces` is a pick such as `part.faces().farthest((0, 0, 1))`, or a
        list. Each entry in a list is a pick or a dict containing at least one of:
        - `"name"`: persistent face name (e.g. `"n0:top"` for a cube at node 0),
        - `"point"`: 3-vector on the face (may use `Expr`),
        - `"normal"`: finite nonzero outward 3-vector (may use `Expr`).

        A resolved name wins. Otherwise a point picks the nearest face,
        optionally filtered by normal. A normal alone requires exactly one
        planar face within 1e-8 in unit direction. A stale name needs a
        point for fallback.
        """
        if isinstance(open_faces, FacePick):
            open_faces = [open_faces]
        if not open_faces:
            raise ValueError("shell_open requires at least one open_faces selector")
        encoded = [
            {"pick": f._of(self)}
            if isinstance(f, FacePick)
            else _face_dict(f, owner=self._model, what=f"open_faces[{idx}]")
            for idx, f in enumerate(open_faces)
        ]
        return self._model._add_node(
            {
                "op": "shell_open",
                "target": self._node_id,
                "thickness": self._expr(thickness),
                "open_faces": encoded,
            }
        )

    def _picked(self, faces: FacePick) -> list[dict[str, Any]]:
        if not isinstance(faces, FacePick):
            raise TypeError(f"faces must be a FacePick, got {type(faces).__name__}")
        return faces._of(self)

    def offset(self, distance: ScalarLike, faces: Optional[FacePick] = None) -> "SolidRef":
        """Move all faces, or those that `faces` picks, outward by `distance`.

        A negative distance moves them inward, and a picked hole gets smaller
        when it is positive. The other faces grow or shrink to fit. Sharp edges
        stay sharp. A move that would remove a face, or push one through
        another, raises a build error.
        """
        node: dict[str, Any] = {
            "op": "offset_faces",
            "target": self._node_id,
            "distance": self._expr(distance),
        }
        if faces is not None:
            node["faces"] = self._picked(faces)
        return self._model._add_node(node)

    def move_faces(
        self,
        faces: FacePick,
        by: Sequence[ScalarLike] = (0.0, 0.0, 0.0),
        *,
        axis: Sequence[ScalarLike] = (0.0, 0.0, 1.0),
        angle_deg: ScalarLike = 0.0,
        origin: Sequence[ScalarLike] = (0.0, 0.0, 0.0),
    ) -> "SolidRef":
        """Move the faces that `faces` picks by the vector `by`, as in
        `part.move_faces(part.faces().holes(), (5, 0, 0))`.

        The faces first turn by `angle_deg` about `axis` through `origin`. All
        other faces stay on their surfaces and grow or shrink to fit. A face
        that joins a moved one smoothly must be picked too, unless it only
        slides along itself. A move that would remove a face, or push one
        through another, raises a build error.
        """
        return self._model._add_node(
            {
                "op": "move_faces",
                "target": self._node_id,
                "faces": self._picked(faces),
                "by": _vec3_dict(by, owner=self._model),
                "axis": _vec3_dict(axis, owner=self._model),
                "angle_deg": self._expr(angle_deg),
                "origin": _vec3_dict(origin, owner=self._model),
            }
        )

    def draft(
        self,
        faces: FacePick,
        angle_deg: ScalarLike,
        *,
        pull: Sequence[ScalarLike] = (0.0, 0.0, 1.0),
        neutral: Sequence[ScalarLike] = (0.0, 0.0, 0.0),
    ) -> "SolidRef":
        """Give the walls that `faces` picks a draft angle, so that the part
        slides out of a mould along `pull`.

        The outline stays as it is in the plane through the point `neutral`,
        square to `pull`. With a positive angle the part gets slimmer along
        `pull` from there, and holes get wider. The angle is between the wall
        and `pull`, whatever it was before. Walls can be flat, round or freeform.
        Walls that join smoothly need the angle together.
        """
        return self._model._add_node(
            {
                "op": "draft",
                "target": self._node_id,
                "faces": self._picked(faces),
                "angle_deg": self._expr(angle_deg),
                "pull": _vec3_dict(pull, owner=self._model),
                "neutral": _vec3_dict(neutral, owner=self._model),
            }
        )

    def translate(self, x: ScalarLike, y: ScalarLike, z: ScalarLike) -> "SolidRef":
        """Translate the solid by `(x, y, z)` in model units."""
        return self._model._add_node(
            {
                "op": "translate",
                "target": self._node_id,
                "x": self._expr(x),
                "y": self._expr(y),
                "z": self._expr(z),
            }
        )

    def rotate(self, x_deg: ScalarLike, y_deg: ScalarLike, z_deg: ScalarLike) -> "SolidRef":
        """Rotate the solid in **degrees** using `R = Rx(x_deg) @ Ry(y_deg) @ Rz(z_deg)` (Z first, then Y, then X).

        Note: `solidgrad.sim` URDF/MJCF `origin_rpy` uses opposite `Rz @ Ry @ Rx` order in radians.
        """
        return self._model._add_node(
            {
                "op": "rotate",
                "target": self._node_id,
                "x_deg": self._expr(x_deg),
                "y_deg": self._expr(y_deg),
                "z_deg": self._expr(z_deg),
            }
        )

    def scale(self, x: ScalarLike, y: ScalarLike, z: ScalarLike) -> "SolidRef":
        """Scale the solid by strictly positive `(x, y, z)`.

        Stretched unevenly, round faces become freeform faces of the exact shape. A cone with
        faces on both sides of its tip can only be scaled evenly.
        """
        return self._model._add_node(
            {
                "op": "scale",
                "target": self._node_id,
                "x": self._expr(x),
                "y": self._expr(y),
                "z": self._expr(z),
            }
        )

    def mirror(
        self,
        plane_origin: Sequence[ScalarLike],
        plane_normal: Sequence[ScalarLike],
    ) -> "SolidRef":
        """Reflect the solid across the plane `(plane_origin, plane_normal)` keeping outward normals."""
        return self._model._add_node(
            {
                "op": "mirror",
                "target": self._node_id,
                "plane_origin": _vec3_dict(plane_origin, owner=self._model),
                "plane_normal": _vec3_dict(plane_normal, owner=self._model),
            }
        )

    def edge_blend(
        self,
        size: ScalarLike,
        edges: Optional[EdgePick] = None,
        *,
        shape: ScalarLike = 1.0,
        near: Optional[Sequence[ScalarLike]] = None,
        direction: Optional[Sequence[ScalarLike]] = None,
        tol_deg: ScalarLike = 5.0,
        named: Optional[tuple[str, str]] = None,
        other: Optional[ScalarLike] = None,
        face: Optional[FacePick | dict[str, Any]] = None,
        radii: Optional[Sequence[Any]] = None,
        start: Optional[Sequence[ScalarLike]] = None,
    ) -> "SolidRef":
        """Selective edge blend (`shape=1.0` fillet, `shape=0.0` chamfer) on a queried edge subset.

        Pass at most one selector:
        - `edges`: a pick such as `part.edges().concave()`, without smooth edges,
        - `near=(x, y, z)`: single edge nearest a 3D point,
        - `direction=(dx, dy, dz)`: all edges parallel to `direction` (within `tol_deg`),
        - `named=(face_a, face_b)`: edge between two persistent named faces,
        - none: all edges.

        For `near`, point to the interior of the intended edge. A curved
        boundary as close as the nearest planar edge can cause a build
        error if that boundary is unsupported. On plates with independent
        perpendicular through bores, a constant chamfer or fillet can
        finish one circular rim per bore. For a pattern, drill the holes
        first and select each desired rim with a separate call.
        Leave space to the perimeter, the opposite cap and any other
        opening. A tie between rims or with an outside edge raises a
        build error. The near point can track a dimension. Moving it has no
        direct effect on geometry until the selected rim changes, which
        requires a fresh capture.

        On a sharp drilled box, a single straight exterior edge on either
        drilled cap also accepts a chamfer or fillet. The setback must
        clear all openings. On a plate with four equal vertical rounds,
        selecting a straight outer segment can treat the entire cap
        perimeter. Mixing exterior and rim treatments has additional
        restrictions. Use a single through hole for that combination.

        Uses exact analytic cylinder blends (`fillet_plane_chain_edges`) for pure
        selective plane-plane fillets/miter chains, and falls back to `Solid::edge_blend`
        for chamfers, drilled faces with holes, and circular revolved rims.

        `other` and `face` make a chamfer of two lengths, see `chamfer_edges`.
        `radii` and `start` make a fillet of changing radius, see `fillet_edges`.
        """
        if (other is None) != (face is None):
            raise ValueError("a chamfer of two lengths needs both 'other' and 'face'")
        if (radii is None) != (start is None):
            raise ValueError("a changing radius needs 'start', a point nearest to where it begins")
        if radii is not None and other is not None:
            raise ValueError("a blend has either a changing radius or two lengths")
        selectors = sum(x is not None for x in (edges, near, direction, named))
        if selectors > 1:
            raise ValueError("Specify at most one of 'edges', 'near', 'direction', or 'named'")
        if edges is not None:
            if not isinstance(edges, EdgePick):
                raise TypeError(f"edges must be an EdgePick, got {type(edges).__name__}")
            query: dict[str, Any] = {"kind": "picked", "pick": edges._of(self)}
        elif near is not None:
            query = {"kind": "near", "point": _vec3_dict(near, owner=self._model)}
        elif direction is not None:
            query = {
                "kind": "direction",
                "axis": _vec3_dict(direction, owner=self._model),
                "tol_deg": self._expr(tol_deg),
            }
        elif named is not None:
            if len(named) != 2:
                raise ValueError("named selector must be a (face_a, face_b) 2-tuple")
            query = {"kind": "named", "face_a": str(named[0]), "face_b": str(named[1])}
        else:
            query = {"kind": "all"}
        node = {
            "op": "edge_blend",
            "target": self._node_id,
            "query": query,
            "size": self._expr(size),
            "shape": self._expr(shape),
        }
        if other is not None:
            node["other"] = self._expr(other)
            node["face"] = (
                {"pick": face._of(self)}
                if isinstance(face, FacePick)
                else _face_dict(face, owner=self._model, what="face")
            )
        if radii is not None:
            node["radii"] = _radii_list(radii, owner=self._model)
            node["start"] = _vec3_dict(start, owner=self._model)
        return self._model._add_node(node)

    def fillet_edges(
        self,
        radius: ScalarLike | Sequence[Any],
        edges: Optional[EdgePick] = None,
        *,
        near: Optional[Sequence[ScalarLike]] = None,
        direction: Optional[Sequence[ScalarLike]] = None,
        tol_deg: ScalarLike = 5.0,
        named: Optional[tuple[str, str]] = None,
        start: Optional[Sequence[ScalarLike]] = None,
    ) -> "SolidRef":
        """Selective circular fillet of `radius` on queried edges (supports concave L-brackets and drilled plates).

        The radius can change along the edge. Give a list of radii at equal steps, or
        of `(share, radius)` pairs with shares of the edge's length from 0 to 1, and
        `start`, a point nearest to the end where the list begins:

            part.fillet_edges([2., 5.], near=(10., 0., 12.), start=(0., 0., 12.))

        Two radii change evenly and more follow a smooth curve. Edges that continue
        each other smoothly count as one, and around a closed line of them the first
        and last radius must be the same.
        """
        if isinstance(radius, (list, tuple)):
            return self.edge_blend(
                1.0, edges, near=near, direction=direction, tol_deg=tol_deg, named=named,
                radii=radius, start=start,
            )
        if start is not None:
            raise ValueError("'start' only applies to a changing radius")
        return self.edge_blend(
            radius, edges, shape=1.0, near=near, direction=direction, tol_deg=tol_deg, named=named
        )

    def chamfer_edges(
        self,
        distance: ScalarLike,
        edges: Optional[EdgePick] = None,
        *,
        near: Optional[Sequence[ScalarLike]] = None,
        direction: Optional[Sequence[ScalarLike]] = None,
        tol_deg: ScalarLike = 5.0,
        named: Optional[tuple[str, str]] = None,
        other: Optional[ScalarLike] = None,
        face: Optional[FacePick | dict[str, Any]] = None,
    ) -> "SolidRef":
        """Selective planar chamfer of `distance` on queried edges.

        For two lengths, `distance` applies on `face` and `other` on the faces beside
        it. `face` is a pick or a selector as in `shell_open`, with a name, a point or
        an outward normal, and must be next to every chosen edge:

            part.chamfer_edges(3., other=1., face={"normal": (0, 0, 1)}, near=(10., 0., 12.))
        """
        return self.edge_blend(
            distance, edges, shape=0.0, near=near, direction=direction, tol_deg=tol_deg, named=named,
            other=other, face=face,
        )

    def linear_pattern(
        self,
        direction: Sequence[ScalarLike],
        count: int,
        spacing: ScalarLike,
    ) -> "SolidRef":
        """Union `count` copies translated by `k * spacing` along unit `direction` (analytically seeded in backward)."""
        if int(count) < 1:
            raise ValueError(f"linear_pattern count must be >= 1, got {count}")
        return self._model._add_node(
            {
                "op": "linear_pattern",
                "target": self._node_id,
                "direction": _vec3_dict(direction, owner=self._model),
                "count": int(count),
                "spacing": self._expr(spacing),
            }
        )

    def circular_pattern(
        self,
        count: int,
        *,
        axis_origin: Sequence[ScalarLike] = (0.0, 0.0, 0.0),
        axis_dir: Sequence[ScalarLike] = (0.0, 0.0, 1.0),
        angle_deg: ScalarLike = 360.0,
    ) -> "SolidRef":
        """Union `count` copies arrayed around `(axis_origin, axis_dir)` across `angle_deg` (analytically seeded in backward)."""
        if int(count) < 1:
            raise ValueError(f"circular_pattern count must be >= 1, got {count}")
        return self._model._add_node(
            {
                "op": "circular_pattern",
                "target": self._node_id,
                "axis_origin": _vec3_dict(axis_origin, owner=self._model),
                "axis_dir": _vec3_dict(axis_dir, owner=self._model),
                "count": int(count),
                "angle_deg": self._expr(angle_deg),
            }
        )

    def rotate_axis(
        self,
        axis: Sequence[ScalarLike],
        angle_deg: ScalarLike,
        *,
        origin: Sequence[ScalarLike] = (0.0, 0.0, 0.0),
    ) -> "SolidRef":
        """Rotate by `angle_deg` degrees about arbitrary `axis` passing through `origin` (differentiable wrt axis, angle, and origin)."""
        return self._model._add_node(
            {
                "op": "rotate_axis",
                "target": self._node_id,
                "axis": _vec3_dict(axis, owner=self._model),
                "angle_deg": self._expr(angle_deg),
                "origin": _vec3_dict(origin, owner=self._model),
            }
        )

    def rotate_xyz(self, x_deg: ScalarLike, y_deg: ScalarLike, z_deg: ScalarLike) -> "SolidRef":
        """Explicit alias for `rotate`: `R = Rx(x_deg) @ Ry(y_deg) @ Rz(z_deg)` (Z first, then Y, then X)."""
        return self.rotate(x_deg, y_deg, z_deg)

    def rotate_zyx(self, z_deg: ScalarLike, y_deg: ScalarLike, x_deg: ScalarLike) -> "SolidRef":
        """Extrinsic XYZ / URDF RPY order in degrees: `R = Rz(z_deg) @ Ry(y_deg) @ Rx(x_deg)` (X first, then Y, then Z)."""
        return self.rotate(x_deg, 0.0, 0.0).rotate(0.0, y_deg, 0.0).rotate(0.0, 0.0, z_deg)


class Sketch2D:
    """Fluent 2D sketch profile builder of lines, arcs, splines and interior holes."""

    def __init__(
        self,
        model: "Model",
        origin: Sequence[ScalarLike] = (0.0, 0.0, 0.0),
        x_dir: Sequence[ScalarLike] = (1.0, 0.0, 0.0),
        y_dir: Sequence[ScalarLike] = (0.0, 1.0, 0.0),
    ) -> None:
        self._model = model
        self._origin = tuple(as_expr(c, owner=model) for c in origin)
        self._x_dir = tuple(as_expr(c, owner=model) for c in x_dir)
        self._y_dir = tuple(as_expr(c, owner=model) for c in y_dir)
        self._start: Optional[tuple[Expr, Expr]] = None
        self._cursor: Optional[tuple[Expr, Expr]] = None
        self._segments: list[dict[str, Any]] = []
        self._holes: list[dict[str, Any]] = []

    def move_to(self, x: ScalarLike, y: ScalarLike) -> "Sketch2D":
        """Start the outer loop at 2D point `(x, y)`."""
        pt = (as_expr(x, owner=self._model), as_expr(y, owner=self._model))
        self._start = pt
        self._cursor = pt
        return self

    def line_to(self, x: ScalarLike, y: ScalarLike) -> "Sketch2D":
        """Append a straight 2D line segment from the current cursor to `(x, y)`."""
        if self._cursor is None:
            return self.move_to(x, y)
        end = (as_expr(x, owner=self._model), as_expr(y, owner=self._model))
        self._segments.append(
            {
                "kind": "line",
                "start": [self._cursor[0].to_dict(), self._cursor[1].to_dict()],
                "end": [end[0].to_dict(), end[1].to_dict()],
            }
        )
        self._cursor = end
        return self

    def arc_to(
        self,
        x: ScalarLike,
        y: ScalarLike,
        *,
        center: Sequence[ScalarLike],
        ccw: bool = True,
    ) -> "Sketch2D":
        """Append a circular 2D arc from the current cursor to `(x, y)` around `center`."""
        if self._cursor is None:
            raise ValueError("Call move_to(x0, y0) before arc_to(...)")
        end = (as_expr(x, owner=self._model), as_expr(y, owner=self._model))
        self._segments.append(
            {
                "kind": "arc",
                "start": [self._cursor[0].to_dict(), self._cursor[1].to_dict()],
                "end": [end[0].to_dict(), end[1].to_dict()],
                "center": _pt2_dict(center, owner=self._model),
                "ccw": bool(ccw),
            }
        )
        self._cursor = end
        return self

    def ellipse_arc_to(
        self,
        x: ScalarLike,
        y: ScalarLike,
        *,
        center: Sequence[ScalarLike],
        radii: Sequence[ScalarLike],
        rotation_deg: ScalarLike = 0.0,
        ccw: bool = True,
    ) -> "Sketch2D":
        """Append an arc of an ellipse from the current cursor to `(x, y)`.

        `radii` are the two half axes. The first one lies at `rotation_deg` from the
        sketch's x axis. Both ends of the arc must be points of the ellipse.
        """
        return self._curve_to("ellipse_arc", (x, y), **self._ellipse(center, radii, rotation_deg), ccw=bool(ccw))

    def ellipse(
        self,
        cx: ScalarLike,
        cy: ScalarLike,
        rx: ScalarLike,
        ry: ScalarLike,
        *,
        rotation_deg: ScalarLike = 0.0,
    ) -> "Sketch2D":
        """Set the outer contour to an ellipse with the half axes `rx` and `ry`.

        `rx` lies at `rotation_deg` from the sketch's x axis.
        """
        turn = as_expr(rotation_deg, owner=self._model) * (math.pi / 180)
        start = (cx + rx * cos(turn), cy + rx * sin(turn))
        fields = self._ellipse((cx, cy), (rx, ry), rotation_deg)
        return self.move_to(*start)._curve_to("ellipse_arc", start, **fields)

    def _ellipse(
        self, center: Sequence[ScalarLike], radii: Sequence[ScalarLike], rotation_deg: ScalarLike
    ) -> dict[str, Any]:
        return {
            "center": _pt2_dict(center, owner=self._model),
            "radii": _pt2_dict(radii, owner=self._model),
            "rotation_deg": as_expr(rotation_deg, owner=self._model).to_dict(),
        }

    def bezier_to(
        self, x: ScalarLike, y: ScalarLike, *, controls: Sequence[Sequence[ScalarLike]]
    ) -> "Sketch2D":
        """Append a Bézier curve from the current cursor to `(x, y)`.

        `controls` are the control points between the two ends: one makes a quadratic
        curve and two a cubic one.
        """
        if not controls:
            raise ValueError("bezier_to needs at least one control point")
        return self._curve_to(
            "bezier", (x, y), controls=[_pt2_dict(p, owner=self._model) for p in controls]
        )

    def spline_to(
        self,
        points: Sequence[Sequence[ScalarLike]],
        *,
        start_tangent: Optional[Sequence[ScalarLike]] = None,
        end_tangent: Optional[Sequence[ScalarLike]] = None,
    ) -> "Sketch2D":
        """Append a smooth curve from the current cursor through `points`, ending at the last.

        A tangent is a direction of travel. Only its direction counts. Without one the
        curve does not bend at that end.
        """
        if not points:
            raise ValueError("spline_to needs at least one point")
        fields = {"points": [_pt2_dict(p, owner=self._model) for p in points[:-1]]}
        for name, way in (("start_tangent", start_tangent), ("end_tangent", end_tangent)):
            if way is not None:
                fields[name] = _pt2_dict(way, owner=self._model)
        return self._curve_to("spline", points[-1], **fields)

    def _curve_to(self, kind: str, end: Sequence[ScalarLike], **fields: Any) -> "Sketch2D":
        if self._cursor is None:
            raise ValueError(f"Call move_to(x0, y0) before {kind}_to(...)")
        start = [c.to_dict() for c in self._cursor]
        self._segments.append(
            {"kind": kind, "start": start, "end": _pt2_dict(end, owner=self._model), **fields}
        )
        self._cursor = (as_expr(end[0], owner=self._model), as_expr(end[1], owner=self._model))
        return self

    def closed_spline(self, points: Sequence[Sequence[ScalarLike]]) -> "Sketch2D":
        """Set the outer contour to one smooth closed curve through at least three points."""
        if len(points) < 3:
            raise ValueError("closed_spline needs at least three points")
        return self.move_to(*points[0])._curve_to(
            "spline",
            points[0],
            points=[_pt2_dict(p, owner=self._model) for p in points[1:]],
            closed=True,
        )

    def close(self) -> "Sketch2D":
        """Close the outer loop back to the starting point with a line segment."""
        if self._start is None or self._cursor is None:
            raise ValueError("Cannot close an empty Sketch2D")
        # Constants and recomputed expressions may have distinct Expr
        # objects even when both endpoints have identical symbolic trees.
        if any(a.to_dict() != b.to_dict() for a, b in zip(self._cursor, self._start)):
            self._segments.append(
                {
                    "kind": "line",
                    "start": [self._cursor[0].to_dict(), self._cursor[1].to_dict()],
                    "end": [self._start[0].to_dict(), self._start[1].to_dict()],
                }
            )
            self._cursor = self._start
        return self

    def rect(self, x0: ScalarLike, y0: ScalarLike, w: ScalarLike, h: ScalarLike) -> "Sketch2D":
        """Set the outer contour to an axis-aligned rectangle `[x0, x0+w] x [y0, y0+h]`."""
        x, y = as_expr(x0, owner=self._model), as_expr(y0, owner=self._model)
        we, he = as_expr(w, owner=self._model), as_expr(h, owner=self._model)
        return self.move_to(x, y).line_to(x + we, y).line_to(x + we, y + he).line_to(x, y + he).close()

    def circle(self, cx: ScalarLike, cy: ScalarLike, r: ScalarLike) -> "Sketch2D":
        """Set the outer contour to a circle."""
        x, y = as_expr(cx, owner=self._model), as_expr(cy, owner=self._model)
        re = as_expr(r, owner=self._model)
        start = self.move_to(x + re, y)
        return start.arc_to(x - re, y, center=(x, y)).arc_to(x + re, y, center=(x, y))

    def rounded_rect(
        self,
        x0: ScalarLike,
        y0: ScalarLike,
        w: ScalarLike,
        h: ScalarLike,
        r: ScalarLike,
    ) -> "Sketch2D":
        """Set the outer contour to a rectangle with exact circular arc corner fillets of radius `r`."""
        x, y = as_expr(x0, owner=self._model), as_expr(y0, owner=self._model)
        we, he = as_expr(w, owner=self._model), as_expr(h, owner=self._model)
        re = as_expr(r, owner=self._model)
        return (
            self.move_to(x + re, y)
            .line_to(x + we - re, y)
            .arc_to(x + we, y + re, center=(x + we - re, y + re), ccw=True)
            .line_to(x + we, y + he - re)
            .arc_to(x + we - re, y + he, center=(x + we - re, y + he - re), ccw=True)
            .line_to(x + re, y + he)
            .arc_to(x, y + he - re, center=(x + re, y + he - re), ccw=True)
            .line_to(x, y + re)
            .arc_to(x + re, y, center=(x + re, y + re), ccw=True)
        )

    def circle_hole(self, cx: ScalarLike, cy: ScalarLike, r: ScalarLike) -> "Sketch2D":
        """Add an exact circular interior through-hole (two 180° analytic arcs — zero Booleans!)."""
        cxe, cye = as_expr(cx, owner=self._model), as_expr(cy, owner=self._model)
        re = as_expr(r, owner=self._model)
        p_right = [ (cxe + re).to_dict(), cye.to_dict() ]
        p_left = [ (cxe - re).to_dict(), cye.to_dict() ]
        ctr = [ cxe.to_dict(), cye.to_dict() ]
        self._holes.append(
            {
                "segments": [
                    {"kind": "arc", "start": p_right, "end": p_left, "center": ctr, "ccw": False},
                    {"kind": "arc", "start": p_left, "end": p_right, "center": ctr, "ccw": False},
                ]
            }
        )
        return self

    def rect_hole(self, x0: ScalarLike, y0: ScalarLike, w: ScalarLike, h: ScalarLike) -> "Sketch2D":
        """Add a rectangular interior through-hole `[x0, x0+w] x [y0, y0+h]`."""
        x, y = as_expr(x0, owner=self._model), as_expr(y0, owner=self._model)
        we, he = as_expr(w, owner=self._model), as_expr(h, owner=self._model)
        return self.polygon_hole([(x, y), (x, y + he), (x + we, y + he), (x + we, y)])

    def polygon_hole(self, points: Sequence[Sequence[ScalarLike]]) -> "Sketch2D":
        """Add a polygonal interior through-hole loop."""
        self._holes.append({"points": [_pt2_dict(p, owner=self._model) for p in points]})
        return self

    def hole(self, outline: "Sketch2D") -> "Sketch2D":
        """Add the closed outline of another sketch as an interior through-hole.

        Only the outline's own 2D coordinates count, not the plane it was drawn on.
        """
        if outline._model is not self._model:
            raise ValueError("Cannot combine sketches of different Model instances")
        if not outline._segments or outline._holes:
            raise ValueError("A hole needs an outline without holes of its own")
        self._holes.append({"segments": list(outline._segments)})
        return self

    def outline(self, sides: Sequence[Line | Arc]) -> "Sketch2D":
        """Set the outer loop to lines and arcs that follow each other, such as those of `Model.constraints`."""
        self._segments = [side.to_dict() for side in sides]
        self._start = self._cursor = tuple(sides[0].start)
        return self

    def outline_hole(self, sides: Sequence[Line | Arc]) -> "Sketch2D":
        """Add an interior through-hole loop of lines and arcs that follow each other."""
        self._holes.append({"segments": [side.to_dict() for side in sides]})
        return self

    def _profile(self) -> dict[str, Any]:
        """The outer loop in its plane, as a program stores it."""
        return _profile_dict(
            owner=self._model,
            origin=self._origin,
            x_dir=self._x_dir,
            y_dir=self._y_dir,
            segments=self._segments,
        )

    def extrude(self, depth_or_dir: ScalarLike | Sequence[ScalarLike]) -> SolidRef:
        """Extrude this 2D sketch (including arcs and holes).

        Pass a scalar `depth` to extrude along the plane normal `x_dir x y_dir`,
        or a 3-vector `(dx, dy, dz)` for an explicit extrusion vector.
        """
        if not self._segments:
            raise ValueError("Cannot extrude an empty Sketch2D")
        if isinstance(depth_or_dir, (list, tuple)):
            direction: Sequence[ScalarLike] = depth_or_dir
        else:
            d = as_expr(depth_or_dir, owner=self._model)
            nx, ny, nz = _cross3(self._x_dir, self._y_dir, owner=self._model)
            direction = (nx * d, ny * d, nz * d)
        node: dict[str, Any] = {
            "op": "extrude",
            "profile": self._profile(),
            "direction": _vec3_dict(direction, owner=self._model),
        }
        if self._holes:
            node["holes"] = list(self._holes)
        return self._model._add_node(node)

    def revolve(
        self,
        angle_deg: ScalarLike = 360.0,
        *,
        axis_origin: Optional[Sequence[ScalarLike]] = None,
        axis_dir: Optional[Sequence[ScalarLike]] = None,
    ) -> SolidRef:
        """Revolve this 2D profile around `axis_dir` (defaults to the sketch's `y_dir` through `origin`)."""
        if self._holes:
            raise ValueError("revolve does not support interior sketch holes")
        return self._model._add_node(
            {
                "op": "revolve",
                "profile": self._profile(),
                "axis_origin": _vec3_dict(
                    axis_origin if axis_origin is not None else self._origin, owner=self._model
                ),
                "axis_dir": _vec3_dict(
                    axis_dir if axis_dir is not None else self._y_dir, owner=self._model
                ),
                "angle_deg": as_expr(angle_deg, owner=self._model).to_dict(),
            }
        )

    def sweep(
        self,
        path: "SweepPath",
        *,
        scale: ScalarLike | Sequence[ScalarLike] | Sequence[tuple[ScalarLike, ScalarLike]] = 1.0,
        twist_deg: ScalarLike = 0.0,
    ) -> SolidRef:
        """Carry this sketch, with its holes, along `path`.

        The sketch rides on the path with its own point `(0, 0)`, wherever its plane was
        placed, and is turned square to the start of the path by the smallest turn. So
        only the directions of the sketch plane matter, and it has to face roughly along
        the start of the path. From there the outline follows every bend without turning
        about the path.

        `twist_deg` turns it about the path, evenly from start to end. `scale` changes its
        size: a number is the size at the end, a list has sizes at even shares of the
        length, and a list of `(share, size)` pairs places them. A smooth curve goes
        through three or more sizes. Around a closed path the last size has to be the
        first one, and the twist has to bring the outline back onto itself.

        Raises `CadBuildError` when built if the path bends more sharply than the outline
        is wide, or if the sweep runs into itself.
        """
        if not isinstance(path, SweepPath) or path._model is not self._model:
            raise ValueError("sweep needs a path from the same solidgrad.Model")
        if not self._segments:
            raise ValueError("Cannot sweep an empty Sketch2D")
        if not path._steps:
            raise ValueError("Cannot sweep along an empty path")
        if isinstance(scale, (list, tuple)):
            sizes = list(scale)
            if len(sizes) < 2:
                raise ValueError("scale needs a size for the start and one for the end")
            if not all(isinstance(s, (list, tuple)) for s in sizes):
                sizes = [(i / (len(sizes) - 1), s) for i, s in enumerate(sizes)]
        elif isinstance(scale, (int, float)) and scale == 1:
            sizes = []
        else:
            sizes = [(0.0, 1.0), (1.0, scale)]
        node: dict[str, Any] = {
            "op": "sweep",
            "profile": _profile_dict(
                owner=self._model,
                origin=self._origin,
                x_dir=self._x_dir,
                y_dir=self._y_dir,
                segments=self._segments,
            ),
            "path": path._to_dict(),
            "twist_deg": as_expr(twist_deg, owner=self._model).to_dict(),
            "sizes": [_pt2_dict(s, owner=self._model) for s in sizes],
        }
        if self._holes:
            node["holes"] = list(self._holes)
        return self._model._add_node(node)


class SweepPath:
    """A path in space for `Sketch2D.sweep`, made of lines, arcs and smooth curves."""

    def __init__(self, model: "Model", start: Sequence[ScalarLike]) -> None:
        self._model = model
        self._start = _vec3_dict(start, owner=model)
        self._cursor = self._start
        self._steps: list[dict[str, Any]] = []
        self._closed = False

    def _add(self, step: dict[str, Any], end: list[dict[str, Any]]) -> "SweepPath":
        if self._closed:
            raise ValueError("The path is closed already")
        self._steps.append(step)
        self._cursor = end
        return self

    def line_to(
        self,
        x: ScalarLike,
        y: ScalarLike,
        z: ScalarLike,
        *,
        radius: Optional[ScalarLike] = None,
    ) -> "SweepPath":
        """Go straight to a point. `radius` rounds the corner there if another line follows.

        Without a radius two lines meet in a mitre, as in a picture frame.
        """
        to = _vec3_dict((x, y, z), owner=self._model)
        step: dict[str, Any] = {"kind": "line", "to": to}
        if radius is not None:
            step["radius"] = as_expr(radius, owner=self._model).to_dict()
        return self._add(step, to)

    def arc_to(
        self,
        x: ScalarLike,
        y: ScalarLike,
        z: ScalarLike,
        *,
        through: Optional[Sequence[ScalarLike]] = None,
    ) -> "SweepPath":
        """Follow a circular arc to a point.

        The arc passes `through` a point. Without one it goes on smoothly from the line or
        arc before it.
        """
        to = _vec3_dict((x, y, z), owner=self._model)
        step: dict[str, Any] = {"kind": "arc", "to": to}
        if through is not None:
            step["through"] = _vec3_dict(through, owner=self._model)
        return self._add(step, to)

    def curve_to(
        self,
        *points: Sequence[ScalarLike],
        start_dir: Optional[Sequence[ScalarLike]] = None,
        end_dir: Optional[Sequence[ScalarLike]] = None,
    ) -> "SweepPath":
        """Follow a smooth curve through all `points` and end at the last one.

        The curve leaves in the direction `start_dir` and arrives in the direction
        `end_dir`. Without them it goes on smoothly from a line or an arc beside it.
        """
        if not points:
            raise ValueError("curve_to needs at least one point")
        encoded = [_vec3_dict(p, owner=self._model) for p in points]
        step: dict[str, Any] = {"kind": "curve", "points": encoded}
        if start_dir is not None:
            step["start_dir"] = _vec3_dict(start_dir, owner=self._model)
        if end_dir is not None:
            step["end_dir"] = _vec3_dict(end_dir, owner=self._model)
        return self._add(step, encoded[-1])

    def close(self) -> "SweepPath":
        """Join the end to the start, by a straight line unless they are one point already."""
        if not self._steps:
            raise ValueError("Cannot close an empty path")
        if self._cursor != self._start:
            self._add({"kind": "line", "to": self._start}, self._start)
        self._closed = True
        return self

    def _to_dict(self) -> dict[str, Any]:
        return {"start": self._start, "steps": list(self._steps), "closed": self._closed}


class Frame:
    """Composable local 3D coordinate frame / workplane bound to a `Model`."""

    def __init__(
        self,
        model: "Model",
        origin: Sequence[ScalarLike] = (0.0, 0.0, 0.0),
        x_dir: Sequence[ScalarLike] = (1.0, 0.0, 0.0),
        y_dir: Sequence[ScalarLike] = (0.0, 1.0, 0.0),
    ) -> None:
        self._model = model
        self.origin = tuple(as_expr(c, owner=model) for c in origin)
        self.x_dir = tuple(as_expr(c, owner=model) for c in x_dir)
        self.y_dir = tuple(as_expr(c, owner=model) for c in y_dir)
        self.z_dir = _cross3(self.x_dir, self.y_dir, owner=model)

    def offset(self, dz: ScalarLike) -> "Frame":
        """Return a parallel `Frame` shifted along its local normal `z_dir` by `dz`."""
        return self.translate(0.0, 0.0, dz)

    def translate(self, dx: ScalarLike, dy: ScalarLike, dz: ScalarLike) -> "Frame":
        """Return a new `Frame` shifted by `(dx, dy, dz)` in local `(x_dir, y_dir, z_dir)` coordinates."""
        xe, ye, ze = (
            as_expr(dx, owner=self._model),
            as_expr(dy, owner=self._model),
            as_expr(dz, owner=self._model),
        )
        new_origin = tuple(
            self.origin[i] + self.x_dir[i] * xe + self.y_dir[i] * ye + self.z_dir[i] * ze
            for i in range(3)
        )
        return Frame(self._model, origin=new_origin, x_dir=self.x_dir, y_dir=self.y_dir)

    def sketch(self) -> Sketch2D:
        """Start a fluent `Sketch2D` on this workplane."""
        return Sketch2D(self._model, origin=self.origin, x_dir=self.x_dir, y_dir=self.y_dir)

    def text(
        self,
        text: str,
        size: ScalarLike,
        *,
        font: FontLike,
        x: ScalarLike = 0.0,
        y: ScalarLike = 0.0,
        halign: str = "start",
        valign: str = "baseline",
        spacing: float = 0.0,
        leading: Optional[float] = None,
        font_index: int = 0,
        variations: Optional[Mapping[str, float]] = None,
        features: Optional[Mapping[str, Any]] = None,
    ) -> Text:
        """Lay out `text` on this workplane with the outlines of a font file.

        `font` is the path or the bytes of a TrueType or OpenType file. `size` is the
        height of its em square, as a font size is on a page. `size`, `x` and `y` may
        depend on parameters. The text may have several lines.

        `halign` is "start" (where a line begins on a page), "left", "center" or "right"
        of the drawn letters, line by line. `valign` is "baseline" (of the first line),
        "bottom", "center" or "top" of all the drawn letters.

        `spacing` is added between letters and `leading` is the distance between lines,
        both as shares of `size`. `variations` sets the axes of a variable font, such as
        `{"wght": 700}`, and `features` its OpenType features, such as `{"kern": False}`.
        `font_index` picks a face from a font collection.

        Call `.extrude(depth)` on the result for one solid with all the letters. Needs
        `pip install 'solidgrad[text]'`.
        """
        return lettering(
            self, text, size, font, x, y, halign, valign, spacing, leading, font_index,
            variations, features,
        )

    def extrude(
        self,
        points: Sequence[Sequence[ScalarLike]],
        depth: ScalarLike,
        *,
        holes: Optional[Sequence[Any]] = None,
    ) -> SolidRef:
        """Extrude a 2D polygon `points` (with optional `holes`) on this workplane along `z_dir * depth`."""
        d = as_expr(depth, owner=self._model)
        direction = tuple(self.z_dir[i] * d for i in range(3))
        return self._model.extrude(
            points,
            direction,
            origin=self.origin,
            x_dir=self.x_dir,
            y_dir=self.y_dir,
            holes=holes,
        )


Workplane = Frame


class Model:
    """Parametric CAD model builder that traces Python calls into a native Rust B-rep DAG."""

    def __init__(self) -> None:
        self._params: list[ParamSpec] = []
        self._param_by_name: dict[str, int] = {}
        self._nodes: list[dict[str, Any]] = []
        self._constraints: list[Constraints] = []
        self._num_solved = 0
        # The nodes that read a solid of a STEP file.
        self._read: dict[tuple[int, str], int] = {}

    def param(
        self,
        name: str,
        init: float,
        bounds: Optional[tuple[float, float]] = None,
    ) -> Expr:
        """Register a named scalar parameter and return its symbolic `Expr` handle."""
        if name in self._param_by_name:
            raise ValueError(f"Duplicate parameter name: {name!r}")
        if bounds is not None:
            lo, hi = float(bounds[0]), float(bounds[1])
            if lo > hi:
                raise ValueError(f"Parameter {name!r} bounds ({lo}, {hi}) have lower > upper")
            bounds = (lo, hi)
        idx = len(self._params)
        self._params.append(ParamSpec(name=name, index=idx, init=float(init), bounds=bounds))
        self._param_by_name[name] = idx
        return Expr({"op": "param", "index": idx}, owner=self)

    def _expr(self, val: ScalarLike) -> Expr:
        return as_expr(val, owner=self)

    def _add_node(self, node: dict[str, Any]) -> SolidRef:
        idx = len(self._nodes)
        self._nodes.append(node)
        return SolidRef(self, idx)

    def add(self, part: StepPart) -> SolidRef:
        """A solid of a STEP file, which `read_step` found, where the file has it."""
        key = (part.entity, part._text)
        if key not in self._read:
            self._read[key] = self._add_node(
                {"op": "step", "text": part._text, "solid": part.entity, "units": part._units}
            ).node_id
        return self._add_node(
            {
                "op": "place",
                "target": self._read[key],
                "turn": part._turn,
                "scale": part._scale,
                "shift": part._shift,
            }
        )

    def cube(
        self,
        sx: ScalarLike,
        sy: ScalarLike,
        sz: ScalarLike,
        *,
        centered: bool = False,
    ) -> SolidRef:
        """Axis-aligned box of size `(sx, sy, sz)`.

        Corner-aligned on `[0, sx] x [0, sy] x [0, sz]` by default; pass
        `centered=True` to center at `(0, 0, 0)`.
        """
        sx_e, sy_e, sz_e = self._expr(sx), self._expr(sy), self._expr(sz)
        ref = self._add_node(
            {"op": "cube", "sx": sx_e.to_dict(), "sy": sy_e.to_dict(), "sz": sz_e.to_dict()}
        )
        if centered:
            ref = ref.translate(-0.5 * sx_e, -0.5 * sy_e, -0.5 * sz_e)
        return ref

    box = cube

    def bicubic_block(
        self,
        sx: ScalarLike,
        sy: ScalarLike,
        sz: ScalarLike,
        offsets: Sequence[ScalarLike],
    ) -> SolidRef:
        """Block with one editable bicubic Bézier roof and five planar faces.

        The base spans [0, sx] × [0, sy] at z = 0. The roof has a regular
        4 × 4 control lattice. Boundary heights equal sz. Supply four
        offsets from sz in order (1,1), (2,1), (1,2), (2,2), with x
        varying first. These are control heights, not interpolated samples.
        Dimensions and all resulting control heights must be positive.
        """
        if len(offsets) != 4:
            raise ValueError("bicubic_block requires exactly four interior offsets")
        return self._add_node({
            "op": "bicubic_block",
            "sx": self._expr(sx).to_dict(),
            "sy": self._expr(sy).to_dict(),
            "sz": self._expr(sz).to_dict(),
            "offsets": [self._expr(d).to_dict() for d in offsets],
        })

    def cylinder(
        self,
        radius: ScalarLike,
        height: ScalarLike,
        *,
        segments: int = 32,
        centered: bool = False,
    ) -> SolidRef:
        """Cylinder along `+Z` of `radius` and `height`.

        Centered in XY with base at `z = 0` (`z in [0, height]`) by default;
        pass `centered=True` to center Z on `[-height/2, +height/2]`.
        """
        r_e, h_e = self._expr(radius), self._expr(height)
        ref = self._add_node(
            {
                "op": "cylinder",
                "radius": r_e.to_dict(),
                "height": h_e.to_dict(),
                "segments": int(segments),
            }
        )
        if centered:
            ref = ref.translate(0.0, 0.0, -0.5 * h_e)
        return ref

    def sphere(self, radius: ScalarLike, *, segments: int = 32) -> SolidRef:
        """Sphere of `radius` centered at `(0, 0, 0)`."""
        return self._add_node(
            {"op": "sphere", "radius": self._expr(radius).to_dict(), "segments": int(segments)}
        )

    def cone(
        self,
        radius_bottom: ScalarLike,
        radius_top: ScalarLike,
        height: ScalarLike,
        *,
        segments: int = 32,
        centered: bool = False,
    ) -> SolidRef:
        """Cone or frustum along `+Z` with `radius_bottom` at `z = 0` and `radius_top` at `z = height`.

        Centered in XY; pass `centered=True` to center Z on `[-height/2, +height/2]`.
        """
        rb_e, rt_e, h_e = self._expr(radius_bottom), self._expr(radius_top), self._expr(height)
        ref = self._add_node(
            {
                "op": "cone",
                "radius_bottom": rb_e.to_dict(),
                "radius_top": rt_e.to_dict(),
                "height": h_e.to_dict(),
                "segments": int(segments),
            }
        )
        if centered:
            ref = ref.translate(0.0, 0.0, -0.5 * h_e)
        return ref

    def torus(
        self,
        major_radius: ScalarLike,
        minor_radius: ScalarLike,
        *,
        segments: int = 32,
    ) -> SolidRef:
        """Torus centered at `(0, 0, 0)` in the XY plane with ring axis `+Z`."""
        return self._add_node(
            {
                "op": "torus",
                "major_radius": self._expr(major_radius).to_dict(),
                "minor_radius": self._expr(minor_radius).to_dict(),
                "segments": int(segments),
            }
        )

    def wedge(
        self,
        sx: ScalarLike,
        sy: ScalarLike,
        sz: ScalarLike,
        *,
        centered: bool = False,
    ) -> SolidRef:
        """Right-triangular prism: right triangle in XZ (`[0, sx] x [0, sz]`, hypotenuse `(sx,0)-(0,sz)`) extruded along `+Y` (`[0, sy]`).

        Pass `centered=True` to center its bounding box at `(0, 0, 0)`.
        """
        sx_e, sy_e, sz_e = self._expr(sx), self._expr(sy), self._expr(sz)
        ref = self._add_node(
            {"op": "wedge", "sx": sx_e.to_dict(), "sy": sy_e.to_dict(), "sz": sz_e.to_dict()}
        )
        if centered:
            ref = ref.translate(-0.5 * sx_e, -0.5 * sy_e, -0.5 * sz_e)
        return ref

    def prism(
        self,
        sides: int,
        radius: ScalarLike,
        height: ScalarLike,
        *,
        centered: bool = False,
    ) -> SolidRef:
        """Regular `sides`-sided prism of circumradius `radius` along `+Z` (`z in [0, height]`).

        Centered in XY; pass `centered=True` to center Z on `[-height/2, +height/2]`.
        """
        r_e, h_e = self._expr(radius), self._expr(height)
        ref = self._add_node(
            {
                "op": "prism",
                "sides": int(sides),
                "radius": r_e.to_dict(),
                "height": h_e.to_dict(),
            }
        )
        if centered:
            ref = ref.translate(0.0, 0.0, -0.5 * h_e)
        return ref

    def frame(
        self,
        origin: Sequence[ScalarLike] = (0.0, 0.0, 0.0),
        x_dir: Sequence[ScalarLike] = (1.0, 0.0, 0.0),
        y_dir: Sequence[ScalarLike] = (0.0, 1.0, 0.0),
    ) -> Frame:
        """Create a composable local 3D `Frame` / `Workplane`."""
        return Frame(self, origin=origin, x_dir=x_dir, y_dir=y_dir)

    def xy(self, z: ScalarLike = 0.0) -> Frame:
        """Convenience XY `Frame` offset to `z`."""
        return Frame(self, origin=(0.0, 0.0, z), x_dir=(1.0, 0.0, 0.0), y_dir=(0.0, 1.0, 0.0))

    def xz(self, y: ScalarLike = 0.0) -> Frame:
        """Convenience XZ `Frame` offset to `y` (normal `-Y`)."""
        return Frame(self, origin=(0.0, y, 0.0), x_dir=(1.0, 0.0, 0.0), y_dir=(0.0, 0.0, 1.0))

    def yz(self, x: ScalarLike = 0.0) -> Frame:
        """Convenience YZ `Frame` offset to `x` (normal `+X`)."""
        return Frame(self, origin=(x, 0.0, 0.0), x_dir=(0.0, 1.0, 0.0), y_dir=(0.0, 0.0, 1.0))

    def sketch(
        self,
        *,
        origin: Sequence[ScalarLike] = (0.0, 0.0, 0.0),
        x_dir: Sequence[ScalarLike] = (1.0, 0.0, 0.0),
        y_dir: Sequence[ScalarLike] = (0.0, 1.0, 0.0),
    ) -> Sketch2D:
        """Start a fluent 2D `Sketch2D` (lines, arcs, and holes) on the specified plane."""
        return Sketch2D(self, origin=origin, x_dir=x_dir, y_dir=y_dir)

    def constraints(self) -> Constraints:
        """Start a sketch whose points are found from constraints such as "these lines are parallel"."""
        out = Constraints(self)
        self._constraints.append(out)
        return out

    def _solved(self) -> Expr:
        self._num_solved += 1
        return Expr({"op": "solved", "index": self._num_solved - 1}, owner=self)

    def extrude(
        self,
        points: Sequence[Sequence[ScalarLike]],
        direction: Sequence[ScalarLike],
        *,
        origin: Sequence[ScalarLike] = (0.0, 0.0, 0.0),
        x_dir: Sequence[ScalarLike] = (1.0, 0.0, 0.0),
        y_dir: Sequence[ScalarLike] = (0.0, 1.0, 0.0),
        holes: Optional[Sequence[Any]] = None,
    ) -> SolidRef:
        """Extrude a closed 2D polygon `points` (with optional `holes`) on `(origin, x_dir, y_dir)` along `direction`."""
        node: dict[str, Any] = {
            "op": "extrude",
            "profile": _profile_dict(
                points, owner=self, origin=origin, x_dir=x_dir, y_dir=y_dir
            ),
            "direction": _vec3_dict(direction, owner=self),
        }
        if holes:
            node["holes"] = [_hole_dict(h, owner=self) for h in holes]
        return self._add_node(node)

    def revolve(
        self,
        points: Sequence[Sequence[ScalarLike]],
        *,
        axis_origin: Sequence[ScalarLike] = (0.0, 0.0, 0.0),
        axis_dir: Sequence[ScalarLike] = (0.0, 0.0, 1.0),
        angle_deg: ScalarLike = 360.0,
        origin: Sequence[ScalarLike] = (0.0, 0.0, 0.0),
        x_dir: Sequence[ScalarLike] = (1.0, 0.0, 0.0),
        y_dir: Sequence[ScalarLike] = (0.0, 0.0, 1.0),
    ) -> SolidRef:
        """Revolve a closed 2D line profile around `axis_dir` by `angle_deg` (default: XZ profile around `+Z`)."""
        return self._add_node(
            {
                "op": "revolve",
                "profile": _profile_dict(
                    points, owner=self, origin=origin, x_dir=x_dir, y_dir=y_dir
                ),
                "axis_origin": _vec3_dict(axis_origin, owner=self),
                "axis_dir": _vec3_dict(axis_dir, owner=self),
                "angle_deg": self._expr(angle_deg).to_dict(),
            }
        )

    def loft(
        self,
        profiles: Sequence["Sketch2D | dict[str, Any]"],
        *,
        closed: bool = False,
        smooth: bool = False,
    ) -> SolidRef:
        """Join sections, each a sketch or `{"points": [...], "origin": ..., "x_dir": ..., "y_dir": ...}`.

        Each side of a section runs to the side with the same number in the next one. Two
        sections with other numbers of corners divide each other's sides at the points that
        face their corners, seen from the middle, and so does a circle or smooth curve.
        The walls are straight from section to section, or with `smooth` one curved wall
        through all of them. A `closed` loft returns to its first section.
        """
        encoded = []
        for p in profiles:
            if isinstance(p, Sketch2D):
                if p._model is not self:
                    raise ValueError("Cannot combine sketches of different Model instances")
                if p._holes:
                    raise ValueError("loft does not support interior sketch holes")
                encoded.append(p._profile())
                continue
            encoded.append(
                _profile_dict(
                    p["points"],
                    owner=self,
                    origin=p.get("origin", (0.0, 0.0, 0.0)),
                    x_dir=p.get("x_dir", (1.0, 0.0, 0.0)),
                    y_dir=p.get("y_dir", (0.0, 1.0, 0.0)),
                )
            )
        node: dict[str, Any] = {"op": "loft", "profiles": encoded, "closed": bool(closed)}
        if smooth:
            node["smooth"] = True
        return self._add_node(node)

    def path(self, start: Sequence[ScalarLike] = (0.0, 0.0, 0.0)) -> SweepPath:
        """Start a path in space for `Sketch2D.sweep`."""
        return SweepPath(self, start)

    def sweep_circle(
        self,
        profile_radius: ScalarLike,
        path_radius: ScalarLike,
        *,
        path_center: Sequence[ScalarLike] = (0.0, 0.0, 0.0),
        path_normal: Sequence[ScalarLike] = (0.0, 0.0, 1.0),
        profile_segments: int = 12,
        path_segments: int = 32,
    ) -> SolidRef:
        """Sweep a circle along a circular path as an analytic ring torus.

        Requires 0 < profile_radius < path_radius. The two segment arguments
        are retained for compatibility. Set circle_segments on the capture
        to control mesh density.
        """
        return self._add_node(
            {
                "op": "sweep_circle",
                "profile_radius": self._expr(profile_radius).to_dict(),
                "profile_segments": int(profile_segments),
                "path_center": _vec3_dict(path_center, owner=self),
                "path_radius": self._expr(path_radius).to_dict(),
                "path_normal": _vec3_dict(path_normal, owner=self),
                "path_segments": int(path_segments),
            }
        )

    def sweep_helix(
        self,
        profile_radius: ScalarLike,
        helix_radius: ScalarLike,
        pitch: ScalarLike,
        height: ScalarLike,
        turns: ScalarLike,
        *,
        profile_segments: int = 10,
        path_segments: int = 32,
    ) -> SolidRef:
        """Sweep a normal disk along a helix using clamped spline panels.

        Height and signed turns define the path. The pitch argument is
        retained for compatibility and has zero derivative. Profile and
        path segment counts set mesh minima. Increase circle_segments at
        capture for more accurate mesh integrals. Changing turns can change
        the panel count and require a new capture. The normal disks
        must stay disjoint, including near the ends of a partial turn.
        The kernel rejects contact or unresolved turn clearance.
        """
        return self._add_node(
            {
                "op": "sweep_helix",
                "profile_radius": self._expr(profile_radius).to_dict(),
                "profile_segments": int(profile_segments),
                "helix_radius": self._expr(helix_radius).to_dict(),
                "pitch": self._expr(pitch).to_dict(),
                "height": self._expr(height).to_dict(),
                "turns": self._expr(turns).to_dict(),
                "path_segments": int(path_segments),
            }
        )

    def compile(self, output: SolidRef, *, fit: Optional[float] = None) -> "CompiledProgram":
        """Compile a single output `SolidRef` into a differentiable `CompiledProgram`.

        Surfaces that miss each other by almost nothing are taken as drawn, with a
        thin slit or sliver between them. Imported or rounded dimensions often
        leave such gaps where faces were meant to meet. `fit` closes them: gaps up
        to this share of the part's size, at most 5e-6, then count as closed where
        faces almost touch. Values and gradients can be off by about that share.
        `handle.fit` tells what was used, and `handle.near_misses` whether something
        was left apart as drawn. Building such a part gives a `NearMissWarning`.
        """
        if output._model is not self:
            raise ValueError("Output SolidRef must belong to this Model")
        spec = {
            "num_params": len(self._params),
            "param_names": [p.name for p in self._params],
            "nodes": self._nodes,
            "output": output.node_id,
        }
        systems = [c.to_dict() for c in self._constraints]
        if systems:
            spec["systems"] = systems
        if fit is not None:
            if not 0. < fit <= 5e-6:
                raise ValueError("fit must be above 0 and at most 5e-6")
            spec["fit"] = float(fit)
        spec_json = json.dumps(spec)
        rust_prog = _solidgrad.Program.from_json(spec_json)
        return CompiledProgram(rust_prog, list(self._params), spec_json, output)

    def compile_many(
        self, outputs: dict[str, SolidRef], *, fit: Optional[float] = None
    ) -> dict[str, "CompiledProgram"]:
        """Compile multiple named parts sharing ONE parameter vector `theta`.

        Because dead DAG nodes are skipped per output in Rust, each compiled part
        evaluates only its own ancestors while sharing identical parameter indices
        (ideal for multi-link articulated assemblies).
        """
        return {name: self.compile(ref, fit=fit) for name, ref in outputs.items()}


@dataclass(frozen=True)
class ShapeChange:
    """Where moving one parameter alone changes which faces a part has."""

    parameter: int
    name: str
    # How far the parameter can move until then, with its sign. Zero if faces
    # line up already, so that any move changes the shape.
    by: float
    # The parameter's value there.
    at: float
    # The faces that meet.
    between: tuple[str, str]


@dataclass(frozen=True)
class Distance:
    """A distance and where it was measured."""

    # Connected to theta, for a loss.
    value: torch.Tensor
    # Both ends of the shortest line. One of them if several are equally short.
    points: tuple[tuple[float, float, float], tuple[float, float, float]]
    # The faces at each end. An edge or a corner has the names of all its faces.
    between: tuple[str, str]


def _name_changes(program: "CompiledProgram", theta: Sequence[float], found: Any) -> list[ShapeChange]:
    names = program.param_names
    return [ShapeChange(k, names[k], by, theta[k] + by, (a, b)) for k, by, a, b in found]


class CompiledProgram:
    """Compiled differentiable CAD program callable inside PyTorch autograd graphs."""

    def __init__(
        self,
        rust_program: _solidgrad.Program,
        params: list[ParamSpec],
        spec_json: str,
        part: Optional[SolidRef] = None,
    ) -> None:
        self._part = part
        self._rust = rust_program
        self._params = params
        self._spec_json = spec_json
        self._model = None if part is None else part._model

    @property
    def num_params(self) -> int:
        return len(self._params)

    @property
    def param_names(self) -> list[str]:
        return [p.name for p in self._params]

    @property
    def bounds(self) -> list[Optional[tuple[float, float]]]:
        return [p.bounds for p in self._params]

    @property
    def spec_json(self) -> str:
        return self._spec_json

    @property
    def rust_program(self) -> _solidgrad.Program:
        return self._rust

    def initial_theta(
        self,
        *,
        device: str | torch.device = "cpu",
        dtype: torch.dtype = torch.float64,
        requires_grad: bool = True,
    ) -> torch.Tensor:
        """Return initial parameter tensor (defaults to `float64`; pass `mesh_dtype=torch.float32` in `forward` for `nvdiffrast`)."""
        return torch.tensor(
            [p.init for p in self._params],
            device=device,
            dtype=dtype,
            requires_grad=requires_grad,
        )

    def params_dict(self, theta: torch.Tensor | Sequence[float]) -> dict[str, float]:
        vals = theta.detach().cpu().tolist() if isinstance(theta, torch.Tensor) else list(theta)
        return {p.name: float(v) for p, v in zip(self._params, vals)}

    def forward(
        self,
        theta: torch.Tensor,
        *,
        circle_segments: int = 24,
        height_segments: int = 2,
        probe_h: float = 1e-6,
        expected_signature: Optional[_solidgrad.TopologySignature] = None,
        mesh_dtype: Optional[torch.dtype] = None,
        mesh_frame: MeshFrame | None = None,
        retain_handle: bool = False,
        pre_captured: Optional[_solidgrad.CaptureHandle] = None,
    ) -> tuple[torch.Tensor, torch.Tensor, CaptureMeta]:
        """Evaluate B-rep mesh `(verts, faces)` connected to `theta` via PyTorch autograd.

        A fixed mesh_frame expresses positions in local coordinates before
        conversion to mesh_dtype. Captures and exports stay in world space.
        `probe_h` has no effect, because every rate is analytic.
        """
        meta = CaptureMeta(mesh_frame=mesh_frame)
        retain_for_grad = bool(torch.is_grad_enabled() and theta.requires_grad)
        verts, faces = BRepDiffFunction.apply(
            theta,
            self._rust,
            int(circle_segments),
            int(height_segments),
            expected_signature,
            meta,
            mesh_dtype,
            bool(retain_handle),
            pre_captured,
            retain_for_grad,
        )
        return verts, faces, meta

    def extrusion_distance(self, theta: torch.Tensor, points: torch.Tensor) -> torch.Tensor:
        """Signed distance to a normal extrusion of lines and circular arcs.

        Evaluates the original sketch in float64 using torch, without meshing.
        Points have shape (..., 3). Results have shape (...) and are negative
        in material. Requires a valid simple profile with disjoint, strictly
        interior through holes, constant orthonormal axes and scalar depth
        or a normal vector (constant or along a principal axis). Supports
        rotate and translate. This does not build or validate the B-rep.
        Use away from ties, medial axes,
        singular expressions and exact contact for differentiable results.
        Nonzero upstream gradients at exact contact raise DiffError.
        """
        from ._extrusion import extrusion_distance

        return extrusion_distance(json.loads(self.spec_json), theta, points, self._rust)

    def forward_with_normals(
        self,
        theta: torch.Tensor,
        *,
        circle_segments: int = 24,
        height_segments: int = 2,
        probe_h: float = 1e-6,
        expected_signature: Optional[_solidgrad.TopologySignature] = None,
        mesh_dtype: Optional[torch.dtype] = None,
        mesh_frame: MeshFrame | None = None,
        retain_handle: bool = False,
        pre_captured: Optional[_solidgrad.CaptureHandle] = None,
    ) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor, CaptureMeta]:
        """Evaluate watertight `(verts, faces)` PLUS differentiable split-corner
        analytical `(normals, attr_faces, face_ids)` for RGB/shading `nvdiffrast`.
        With mesh_frame, rotate normals and transform positions into the
        fixed local frame before conversion. The capture stays in world space.
        """
        meta = CaptureMeta(mesh_frame=mesh_frame)
        retain_for_grad = bool(torch.is_grad_enabled() and theta.requires_grad)
        verts, faces, normals, attr_faces, face_ids = BRepDiffNormalsFunction.apply(
            theta,
            self._rust,
            int(circle_segments),
            int(height_segments),
            expected_signature,
            meta,
            mesh_dtype,
            bool(retain_handle),
            pre_captured,
            retain_for_grad,
        )
        return verts, faces, normals, attr_faces, face_ids, meta

    def __call__(
        self,
        theta: torch.Tensor,
        *,
        circle_segments: int = 24,
        height_segments: int = 2,
        probe_h: float = 1e-6,
        expected_signature: Optional[_solidgrad.TopologySignature] = None,
        mesh_dtype: Optional[torch.dtype] = None,
        mesh_frame: MeshFrame | None = None,
        retain_handle: bool = False,
        pre_captured: Optional[_solidgrad.CaptureHandle] = None,
    ) -> tuple[torch.Tensor, torch.Tensor, CaptureMeta]:
        return self.forward(
            theta,
            circle_segments=circle_segments,
            height_segments=height_segments,
            probe_h=probe_h,
            expected_signature=expected_signature,
            mesh_dtype=mesh_dtype,
            mesh_frame=mesh_frame,
            retain_handle=retain_handle,
            pre_captured=pre_captured,
        )

    def capture(
        self,
        theta: torch.Tensor | Sequence[float],
        *,
        circle_segments: int = 24,
        height_segments: int = 2,
        expected_signature: Optional[_solidgrad.TopologySignature] = None,
        retain_for_grad: bool = True,
    ) -> _solidgrad.CaptureHandle:
        """Build the solid and its mesh at `theta`. Every capture can give
        gradients, so `retain_for_grad` has no effect."""
        vals = theta.detach().cpu().tolist() if isinstance(theta, torch.Tensor) else [float(x) for x in theta]
        return self._rust.capture(
            vals,
            int(circle_segments),
            int(height_segments),
            expected_signature,
            bool(retain_for_grad),
        )

    def section(
        self,
        theta: torch.Tensor,
        *,
        origin: Sequence[ScalarLike] = (0.0, 0.0, 0.0),
        normal: Sequence[ScalarLike] = (0.0, 0.0, 1.0),
        x_dir: Optional[Sequence[ScalarLike]] = None,
        segments: int = 64,
        pre_captured: Optional[_solidgrad.CaptureHandle] = None,
    ) -> Section:
        """Cut the part by the plane through `origin` with this `normal`.

        Gives the exact area, centroid and second moments of the cut, all
        differentiable, and its outline as points for drawing. The plane may use the
        model's parameters, so that it can follow the part. `x_dir` sets the first
        direction in the plane. `segments` is the number of points on a full circle.

        A plane on which a face of the part lies raises `CadBuildError`, because the
        area jumps there. Where a plane runs along an edge of the part the values
        exist, and asking for a gradient raises `DiffError`.
        """
        if theta.ndim != 1 or theta.dtype not in (torch.float32, torch.float64):
            raise TypeError("section requires a 1D float32 or float64 tensor")
        if segments < 3:
            raise ValueError("section needs at least 3 segments")
        handle = _capture_for_forward(
            theta, self._rust, 24, 2, None, pre_captured, torch.is_grad_enabled(),
        )
        return cut(handle, theta, origin, normal, x_dir, segments, self._model)

    def plate_moments(
        self,
        theta: torch.Tensor,
        *,
        circle_segments: int = 24,
        height_segments: int = 2,
        pre_captured: Optional[_solidgrad.CaptureHandle] = None,
    ) -> torch.Tensor:
        """Continuous [volume, integral x, integral y, integral z] in world coordinates.

        Divide the last three components by volume for the centroid. Works for
        any part and integrates over the exact surfaces, so the sampling only
        sets the capture's mesh. A parameter whose rate differs in its two
        directions raises an error. Use float64 for quantitative work.
        """
        if theta.ndim != 1 or theta.dtype not in (torch.float32, torch.float64):
            raise TypeError("plate_moments requires a 1D float32 or float64 tensor")
        if pre_captured is not None and not isinstance(pre_captured, _solidgrad.CaptureHandle):
            raise TypeError("plate_moments requires an ordinary capture")
        handle = _capture_for_forward(
            theta, self._rust, circle_segments, height_segments, None, pre_captured,
            torch.is_grad_enabled(),
        )
        return _PlateIntegral.apply(theta, handle.plate_moments, handle.plate_moments_jacobian)

    def plate_inertia(
        self,
        theta: torch.Tensor,
        *,
        circle_segments: int = 24,
        height_segments: int = 2,
        pre_captured: Optional[_solidgrad.CaptureHandle] = None,
        shared_reverse: bool = False,
    ) -> torch.Tensor:
        """Continuous centroidal inertia at unit density in world axes.

        Returns [xx, yy, zz, xy, xz, yz] in length units to the fifth power,
        with negative products of inertia off the diagonal. Works for any part
        and integrates over the exact surfaces. Use float64 for quantitative
        work. With shared_reverse=True, backward contracts the rates without
        keeping the full Jacobian.
        """
        if theta.ndim != 1 or theta.dtype not in (torch.float32, torch.float64):
            raise TypeError("plate_inertia requires a 1D float32 or float64 tensor")
        if pre_captured is not None and not isinstance(pre_captured, _solidgrad.CaptureHandle):
            raise TypeError("plate_inertia requires an ordinary capture")
        handle = _capture_for_forward(
            theta, self._rust, circle_segments, height_segments, None, pre_captured,
            torch.is_grad_enabled(),
        )
        if shared_reverse:
            return _PlateInertia.apply(theta, handle)
        return _PlateIntegral.apply(theta, handle.plate_inertia, handle.plate_inertia_jacobian)

    def integrals(
        self,
        theta: torch.Tensor,
        *,
        circle_segments: int = 24,
        height_segments: int = 2,
        pre_captured: Optional[_solidgrad.CaptureHandle] = None,
    ) -> torch.Tensor:
        """Volume, surface area, the three first moments and the six components
        of `plate_inertia`, in one tensor.

        Backward asks only for the rates of values that the loss uses. It raises
        an error where one has no derivative. `slope` still gives the rate in
        any one direction there.
        """
        if theta.ndim != 1 or theta.dtype not in (torch.float32, torch.float64):
            raise TypeError("integrals requires a 1D float32 or float64 tensor")
        handle = _capture_for_forward(
            theta, self._rust, circle_segments, height_segments, None, pre_captured,
            torch.is_grad_enabled(),
        )
        return _Integrals.apply(theta, handle)

    def freedom(self, theta: torch.Tensor | Sequence[float]) -> list[Freedom]:
        """What the constraints leave open, for each `Model.constraints` that the part uses."""
        vals = theta.detach().cpu().tolist() if isinstance(theta, torch.Tensor) else list(theta)
        return [Freedom(*f) for f in self._rust.solved(vals)[3]]

    def values(self, theta: torch.Tensor, exprs: Sequence[ScalarLike]) -> torch.Tensor:
        """Expressions evaluated at `theta`, such as the coordinates of solved points.

        The result is differentiable. Solved values must belong to constraints
        that the part uses.
        """
        from ._extrusion import _scalar, with_solved

        at = theta.double()
        if json.loads(self.spec_json).get("systems"):
            at = with_solved(self._rust, at)
        out = [_scalar(as_expr(e).to_dict(), at) for e in exprs]
        return torch.stack(out) if out else at[:0]

    def slope(
        self,
        theta: torch.Tensor | Sequence[float],
        way: torch.Tensor | Sequence[float],
        *,
        pre_captured: Optional[_solidgrad.CaptureHandle] = None,
    ) -> list[Optional[float]]:
        """The rates of the `integrals` as `theta` starts to move along `way`.

        Exact, also where faces line up. There the rates for `way` and its
        opposite are not each other's negative, and moving two parameters
        together can differ from the sum of moving each. `None` where a value
        jumps, as area does when a gap opens, or where the rate is not known.
        """
        handle = self._measured(theta, pre_captured)
        way = way.detach().cpu().tolist() if isinstance(way, torch.Tensor) else list(way)
        return handle.integral_slope(way)

    def shape_changes(
        self,
        theta: torch.Tensor | Sequence[float],
        *,
        located: bool = True,
        pre_captured: Optional[_solidgrad.CaptureHandle] = None,
    ) -> list[ShapeChange]:
        """How far each dimension can move alone until the part's faces change.

        Names the dimension and the two faces that meet, nearest first in each
        direction. `located` builds the part on the way to find the exact place.
        Without it distances are estimates from the rates here. This sees faces
        of the part only, not solids that are now hidden inside it or cut
        nothing yet.
        """
        vals = theta.detach().cpu().tolist() if isinstance(theta, torch.Tensor) else [float(x) for x in theta]
        handle = self._measured(vals, pre_captured)
        return _name_changes(self, vals, handle.shape_changes(located))

    def faces(
        self,
        theta: torch.Tensor | Sequence[float],
        pick: Optional[FacePick] = None,
        *,
        pre_captured: Optional[_solidgrad.CaptureHandle] = None,
    ) -> list[Face]:
        """The faces of the part at `theta`, or those that `pick` finds, with
        their names, kinds, areas, places and edges. Plain numbers without
        gradients."""
        found = self._measured(theta, pre_captured).faces_json(self._steps(pick))
        return [_record(Face, f) for f in json.loads(found)]

    def edges(
        self,
        theta: torch.Tensor | Sequence[float],
        pick: Optional[EdgePick] = None,
        *,
        pre_captured: Optional[_solidgrad.CaptureHandle] = None,
    ) -> list[Edge]:
        """The edges of the part at `theta`, or those that `pick` finds. Plain
        numbers without gradients."""
        found = self._measured(theta, pre_captured).edges_json(self._steps(pick))
        return [_record(Edge, e) for e in json.loads(found)]

    def distance(
        self,
        theta: torch.Tensor | Sequence[float],
        other: "CompiledProgram",
        *,
        pre_captured: Optional[_solidgrad.CaptureHandle] = None,
        other_captured: Optional[_solidgrad.CaptureHandle] = None,
    ) -> Distance:
        """The shortest distance to another part of the same model, such as one
        of `compile_many`. Zero if they touch or overlap.

        Measured on the exact surfaces. `value` has the derivative in `theta`.
        Backward raises `DiffError` where a dimension has none, as when a shaft
        sits exactly in the middle of its hole and either way brings it closer,
        or when the parts touch. The volume of `a & b` can part overlapping ones.
        """
        if self._part is None or other._part is None or self._part._model is not other._part._model:
            raise ValueError("both parts must belong to the same solidgrad.Model")
        handles = self._measured(theta, pre_captured), other._measured(theta, other_captured)
        return self._distance(theta, handles[0].distance(handles[1]))

    def thinnest_wall(
        self,
        theta: torch.Tensor | Sequence[float],
        *,
        opening_deg: float = 30.0,
        pre_captured: Optional[_solidgrad.CaptureHandle] = None,
    ) -> Optional[Distance]:
        """The least thickness of the part, and where it is.

        That is the shortest line through material that is square to the surface
        at both ends, such as across a plate, a tube's wall or a rod. Sides that
        open by up to `opening_deg` count as a wall too, measured where they are
        closest. If they meet there, as on a knife, the thickness is zero.
        Wider corners do not count. `None` if the part has no opposite sides.
        `value` has the derivative in `theta`, as in `distance`.
        """
        if not 0. <= opening_deg < 90.:
            raise ValueError("opening_deg must be from 0 to below 90")
        found = self._measured(theta, pre_captured).thinnest(math.radians(opening_deg))
        return None if found is None else self._distance(theta, found)

    def bounding_box(
        self,
        theta: torch.Tensor | Sequence[float],
        *,
        pre_captured: Optional[_solidgrad.CaptureHandle] = None,
    ) -> torch.Tensor:
        """The least and the greatest x, y and z, as two rows, with derivatives.

        Exact for curved faces too.
        """
        found = self._measured(theta, pre_captured).extent()
        flat = [found[axis][side] for side in (0, 1) for axis in (0, 1, 2)]
        return self._rated(theta, flat).reshape(2, 3)

    def signed_distance(
        self,
        theta: torch.Tensor | Sequence[float],
        points: torch.Tensor | Sequence[Sequence[float]],
        *,
        pre_captured: Optional[_solidgrad.CaptureHandle] = None,
    ) -> torch.Tensor:
        """The distance of each point `(..., 3)` from the part's surface, negative
        inside, with derivatives in `theta` and in the points.

        Works for any part, on its exact surfaces. Zero on the surface, where
        there is no derivative.
        """
        if not isinstance(points, torch.Tensor):
            points = torch.tensor(points, dtype=torch.float64)
        if points.ndim < 1 or points.shape[-1] != 3:
            raise ValueError(f"points must have shape (..., 3), got {tuple(points.shape)}")
        flat = points.reshape(-1, 3)
        rows = flat.detach().to(device="cpu", dtype=torch.float64).tolist()
        found = self._measured(theta, pre_captured).signed_distances(rows)
        out = self._rated(theta, found)
        if points.requires_grad:
            out = out + _AtPoints.apply(flat, [f[4] for f in found]).to(out)
        return out.reshape(points.shape[:-1])

    def contains(
        self,
        theta: torch.Tensor | Sequence[float],
        points: torch.Tensor | Sequence[Sequence[float]],
        *,
        pre_captured: Optional[_solidgrad.CaptureHandle] = None,
    ) -> torch.Tensor:
        """Whether each point `(..., 3)` is in the part or on its surface."""
        with torch.no_grad():
            return self.signed_distance(theta, points, pre_captured=pre_captured) <= 0

    def _rated(self, theta: Any, found: Sequence[Any]) -> torch.Tensor:
        if not isinstance(theta, torch.Tensor):
            theta = torch.tensor([float(x) for x in theta], dtype=torch.float64)
        return _Measured.apply(theta, [f[0] for f in found], [f[3] for f in found], self.param_names)

    def _distance(self, theta: Any, found: Any) -> Distance:
        ends = tuple(tuple(p) for p in found[1])
        return Distance(self._rated(theta, [found])[0], ends, tuple(found[2]))

    def _steps(self, pick: Optional[FacePick | EdgePick]) -> str:
        if pick is None:
            return "[]"
        if self._part is None:
            raise ValueError("this program does not know its part, so it takes no pick")
        return json.dumps(pick._of(self._part))

    def _measured(self, theta: Any, handle: Any) -> Any:
        """A capture for exact values, for which a coarse mesh will do."""
        # With fewer sides the mesh of a ring can fold.
        return handle if handle is not None else self.capture(theta, circle_segments=8)

    def export_step(
        self,
        theta: torch.Tensor | Sequence[float],
        path: str | Path,
    ) -> Path:
        """Write exact ISO 10303-21 STEP B-rep at `theta` without paying for tessellation."""
        vals = theta.detach().cpu().tolist() if isinstance(theta, torch.Tensor) else [float(x) for x in theta]
        out = Path(path)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_bytes(self._rust.export_step_bytes(vals))
        return out
