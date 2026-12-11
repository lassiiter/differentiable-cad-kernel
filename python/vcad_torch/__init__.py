"""vcad-torch: Differentiable frozen-topology B-rep CAD bridge for PyTorch and nvdiffrast."""

from ._vcad_torch import (
    CadBuildError,
    CaptureHandle,
    DiffError,
    Program,
    TopologyChangedError,
    TopologySignature,
    UnsupportedSurfaceError,
    VcadTorchError,
)
from .autograd import BRepDiffFunction, CaptureMeta
from .cad import CompiledProgram, Model, ParamSpec, SolidRef
from .export import export_stl, export_urdf, export_usd
from .expr import Expr, as_expr, atan2, cos, maximum, minimum, sin, sqrt, tan
from .optim import OptimizeResult, StepRecord, TrustRegionAdam, clamp_bounds
from .sim import (
    Assembly,
    InertialSI,
    Joint,
    Link,
    export_part,
    mass_properties,
    validate_mjcf,
    validate_usd,
)
from .transforms import apply_revolute_joint, apply_rigid_transform, rodrigues_matrix

__all__ = [
    "Assembly",
    "InertialSI",
    "Joint",
    "Link",
    "export_part",
    "mass_properties",
    "validate_mjcf",
    "validate_usd",
    "BRepDiffFunction",
    "CadBuildError",
    "CaptureHandle",
    "CaptureMeta",
    "CompiledProgram",
    "DiffError",
    "Expr",
    "Model",
    "OptimizeResult",
    "ParamSpec",
    "Program",
    "SolidRef",
    "StepRecord",
    "TopologyChangedError",
    "TopologySignature",
    "TrustRegionAdam",
    "UnsupportedSurfaceError",
    "VcadTorchError",
    "apply_revolute_joint",
    "apply_rigid_transform",
    "as_expr",
    "atan2",
    "clamp_bounds",
    "cos",
    "export_stl",
    "export_urdf",
    "export_usd",
    "maximum",
    "minimum",
    "rodrigues_matrix",
    "sin",
    "sqrt",
    "tan",
]
