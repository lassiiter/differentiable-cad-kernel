"""Compatibility imports for existing dcad programs. New code uses solidgrad."""

import sys as _sys
from importlib import import_module as _import_module

from solidgrad import *  # noqa: F401,F403
from solidgrad import SolidGradError as DcadError
from solidgrad import __all__ as _exports
from solidgrad import _solidgrad as _dcad

__all__ = [*_exports, "DcadError"]
_sys.modules[__name__ + "._dcad"] = _dcad
for _name in ("cad", "expr", "autograd", "export", "optim", "sim", "transforms",
              "mesh_frame", "_extrusion", "_joined"):
    _module = _import_module("solidgrad." + _name)
    globals()[_name] = _module
    _sys.modules[__name__ + "." + _name] = _module
