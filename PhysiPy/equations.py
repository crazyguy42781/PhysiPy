# SPDX-License-Identifier: MIT
"""Small everyday formulas: weight, density, volume and area.

Plain numbers must use SI units. Quantities from Pint or physipy also work.
"""
from . import constants as const
from ._units import constant_or_default


def weight(mass, gravitational_field_strength=None):
    """Return weight (a force): W = m g.

    Args:
        mass: Mass (kg).
        gravitational_field_strength: g (m/s^2). Defaults to standard gravity,
            9.80665 m/s^2, for plain numbers. Pass it with units if the mass
            has units.

    Returns:
        Weight (N).
    """
    g = constant_or_default(gravitational_field_strength, const.g,
                            "gravitational_field_strength", mass)
    return mass * g


def density(mass, vol):
    """Return density: rho = m / V.

    Args:
        mass: Mass (kg).
        vol: Volume (m^3). Must not be zero.

    Returns:
        Density (kg/m^3).
    """
    return mass / vol


def volume(length, width, height):
    """Return the volume of a box: V = l w h.

    Args:
        length: Length (m).
        width: Width (m).
        height: Height (m).

    Returns:
        Volume (m^3).
    """
    return length * width * height


def area(length, width):
    """Return the area of a rectangle: A = l w.

    Args:
        length: Length (m).
        width: Width (m).

    Returns:
        Area (m^2).
    """
    return length * width