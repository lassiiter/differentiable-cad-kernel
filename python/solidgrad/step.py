"""Reading STEP files as exact solids."""

from __future__ import annotations

import os
from dataclasses import dataclass, field
from typing import Optional, Union

from . import _solidgrad


@dataclass(frozen=True)
class StepPart:
    """One solid of a STEP file, where the file has it, in millimetres.

    `Model.add` puts it in a model. There it is a solid like any other, which
    can be moved, cut, joined and measured.
    """

    name: str
    # Its number in the file. All uses of one solid in an assembly share it.
    entity: int
    _units: Optional[int] = field(repr=False)
    # Rows of its rotation or mirror image, its scale and its shift.
    _turn: list[list[float]] = field(repr=False)
    _scale: float = field(repr=False)
    _shift: list[float] = field(repr=False)
    # A STEP file with this solid alone.
    _text: str = field(repr=False)

    def problem(self) -> Optional[str]:
        """Why this solid cannot be read, or None if it can.

        Finding that out reads the shape, which can take seconds for a large part.
        """
        return _solidgrad._step_problem(self._text, self.entity, self._units)


def read_step(path: Union[str, "os.PathLike[str]"]) -> list[StepPart]:
    """All solids of a STEP file, each as often as its assembly uses it.

    Shapes are read when they are needed. Building a model with a part that
    cannot be read raises `CadBuildError`, and `StepPart.problem` tells that in
    advance. Surfaces and curves that are not part of a solid are left out.
    """
    with open(path, "rb") as file:
        uses, texts = _solidgrad._list_step(file.read())
    return [StepPart(*use, texts[use[1]]) for use in uses]
