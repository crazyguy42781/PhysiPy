# SPDX-License-Identifier: MIT
"""PhysiPy: physics formulas and constants as plain Python functions.

Every module is imported here, so both of these work::

    import PhysiPy
    PhysiPy.Mechanics.force(2, 3)

    from PhysiPy import Mechanics
"""
from importlib.metadata import PackageNotFoundError, version

from . import constants
from . import Charge
from . import Conversions
from . import Electricity
from . import Electromagnetism
from . import Electrostatics
from . import Errors
from . import FluidStatePhysics
from . import Gravitation
from . import Mass
from . import Mechanics
from . import Nlm
from . import QuantumMechanics
from . import SolidStatePhysics
from . import Subatomic
from . import Thermodynamics
from . import Waves
from . import equations
from .Explain import describe, explain

try:
    __version__ = version("PhysiPy-Python")
except PackageNotFoundError:  # running from a source folder that is not installed
    __version__ = "unknown"

__all__ = [
    "Charge",
    "constants",
    "Conversions",
    "Electricity",
    "Electromagnetism",
    "Electrostatics",
    "equations",
    "describe",
    "Errors",
    "explain",
    "FluidStatePhysics",
    "Gravitation",
    "Mass",
    "Mechanics",
    "Nlm",
    "QuantumMechanics",
    "SolidStatePhysics",
    "Subatomic",
    "Thermodynamics",
    "Waves",
]