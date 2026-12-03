# SPDX-License-Identifier: MIT
"""Fluid and gas formulas: pressure, flow, drag, and the simple gas laws.

Plain numbers must use SI units (named in each docstring), except that a
plain-number angle is in degrees. Quantities from a unit library such as
Pint or physipy can be passed instead.

``mach_number`` compares a speed with the speed of sound. For plain numbers
the speed of sound defaults to 343 m/s (dry air at 20 C). If your inputs have
units, pass ``speed_of_sound`` with units too, otherwise a TypeError is
raised.
"""
import math

from . import constants as const
from ._units import constant_or_default
from .Thermodynamics import amount_of_gas


def _cosine(angle):
    """Cosine of an angle: plain numbers are degrees, quantities convert themselves."""
    if not hasattr(angle, "to"):
        angle = math.radians(angle)
    return math.cos(angle)


def hydrostatic_pressure(density, height, gravitational_field_strength):
    """Return the pressure due to a column of fluid: P = rho g h.

    This is the gauge pressure, without the atmosphere above.

    Args:
        density: Fluid density (kg/m^3).
        height: Depth of fluid above the point (m).
        gravitational_field_strength: Local g (N/kg, equal to m/s^2).

    Returns:
        Pressure (Pa).
    """
    return density * gravitational_field_strength * height


def capillary_pressure(surface_tension, radius, contact_angle=0):
    """Return the pressure difference across a curved liquid surface in a tube.

    dP = 2 gamma cos(theta) / r

    With the default contact angle of 0 this is 2 gamma / r, which is also
    the result for a meniscus whose radius of curvature is r.

    Args:
        surface_tension: Surface tension, gamma (N/m).
        radius: Radius of the tube (m).
        contact_angle: Contact angle between liquid and wall. A plain number
            is in degrees. A unit-library angle may be in degrees or radians.

    Returns:
        Pressure difference (Pa).
    """
    return 2 * surface_tension * _cosine(contact_angle) / radius


def bernoullis_equation(static_pressure, dynamic_pressure, density, height,
                        gravitational_field_strength):
    """Return the Bernoulli total: P + q + rho g h.

    The total is the same at every point along a streamline of steady,
    incompressible, frictionless flow. The dynamic pressure is q = rho v^2 / 2.

    Args:
        static_pressure: Static pressure (Pa).
        dynamic_pressure: Dynamic pressure, rho v^2 / 2 (Pa).
        density: Fluid density (kg/m^3).
        height: Height above the reference level (m).
        gravitational_field_strength: Local g (N/kg, equal to m/s^2).

    Returns:
        Total pressure (Pa).
    """
    return static_pressure + dynamic_pressure + \
        density * gravitational_field_strength * height


def poiseuilles_law(radius, pressure_difference, viscosity, length):
    """Return the flow rate of a viscous fluid in a pipe: Q = pi r^4 dP / (8 mu L).

    Valid for steady laminar flow in a long, narrow, circular pipe.

    Args:
        radius: Radius of the pipe (m).
        pressure_difference: Pressure drop along the pipe (Pa).
        viscosity: Dynamic viscosity, mu (Pa s).
        length: Length of the pipe (m).

    Returns:
        Volume flow rate (m^3/s).
    """
    return (math.pi * radius ** 4 * pressure_difference) / (8 * viscosity * length)


def reynolds_number(density, velocity, length, viscosity):
    """Return the Reynolds number: Re = rho v L / mu.

    Args:
        density: Fluid density (kg/m^3).
        velocity: Flow speed (m/s).
        length: Characteristic length, such as a pipe's diameter (m).
        viscosity: Dynamic viscosity, mu (Pa s).

    Returns:
        Reynolds number (dimensionless).
    """
    return (density * velocity * length) / viscosity


def stokes_law(viscosity, particle_radius, velocity):
    """Return the drag force on a small sphere: F = 6 pi mu r v.

    Valid at low Reynolds number (slow, small particles).

    Args:
        viscosity: Dynamic viscosity of the fluid, mu (Pa s).
        particle_radius: Radius of the sphere (m).
        velocity: Speed of the sphere relative to the fluid (m/s).

    Returns:
        Drag force (N).
    """
    return 6 * math.pi * viscosity * particle_radius * velocity


def mach_number(velocity, speed_of_sound=None):
    """Return the Mach number: M = v / (speed of sound).

    Args:
        velocity: Speed of the object (m/s).
        speed_of_sound: Speed of sound in the medium (m/s). Defaults to
            343 m/s, dry air at 20 C. It changes with temperature and medium.

    Returns:
        Mach number (dimensionless).
    """
    c = constant_or_default(speed_of_sound, const.speed_of_sound_air,
                            "speed_of_sound", velocity)
    return velocity / c


def compressibility(volume_change, initial_volume, pressure_change):
    """Return the compressibility of a fluid: beta = -(1 / V) dV / dP.

    It is positive for ordinary materials: more pressure means less volume.

    Args:
        volume_change: Change in volume (m^3). Negative when compressed.
        initial_volume: Original volume (m^3).
        pressure_change: Change in pressure (Pa).

    Returns:
        Compressibility (1/Pa).
    """
    return -volume_change / (initial_volume * pressure_change)


def boyles_law(initial_pressure, initial_volume, final_pressure, final_volume):
    """Return (P1 V1) / (P2 V2), which is 1 when Boyle's law holds.

    Boyle's law: at constant temperature and amount, P V is constant.
    Any consistent units may be used, because they cancel.

    Args:
        initial_pressure: Initial pressure.
        initial_volume: Initial volume.
        final_pressure: Final pressure.
        final_volume: Final volume.

    Returns:
        The ratio (dimensionless).
    """
    return (initial_pressure * initial_volume) / (final_pressure * final_volume)


def charles_law(initial_volume, initial_temperature, final_volume,
                final_temperature):
    """Return (V1 T2) / (V2 T1), which is 1 when Charles's law holds.

    Charles's law: at constant pressure and amount, V / T is constant.
    Temperatures must be absolute (K).

    Args:
        initial_volume: Initial volume (any unit).
        initial_temperature: Initial absolute temperature (K).
        final_volume: Final volume (same unit as the initial volume).
        final_temperature: Final absolute temperature (K).

    Returns:
        The ratio (dimensionless).
    """
    return (initial_volume * final_temperature) / (final_volume * initial_temperature)


def gaylussacs_law(initial_pressure, initial_temperature, final_pressure,
                   final_temperature):
    """Return (P1 T2) / (P2 T1), which is 1 when Gay-Lussac's law holds.

    Gay-Lussac's law: at constant volume and amount, P / T is constant.
    Temperatures must be absolute (K).

    Args:
        initial_pressure: Initial pressure (any unit).
        initial_temperature: Initial absolute temperature (K).
        final_pressure: Final pressure (same unit as the initial pressure).
        final_temperature: Final absolute temperature (K).

    Returns:
        The ratio (dimensionless).
    """
    return (initial_pressure * final_temperature) / (final_pressure * initial_temperature)


def avogadros_law(initial_volume, initial_moles, final_volume, final_moles):
    """Return (V1 n2) / (V2 n1), which is 1 when Avogadro's law holds.

    Avogadro's law: at constant temperature and pressure, V / n is constant.

    Args:
        initial_volume: Initial volume (any unit).
        initial_moles: Initial amount of gas (mol).
        final_volume: Final volume (same unit as the initial volume).
        final_moles: Final amount of gas (mol).

    Returns:
        The ratio (dimensionless).
    """
    return (initial_volume * final_moles) / (final_volume * initial_moles)


# Returns the amount of gas in moles. Note that Thermodynamics.ideal_gas_law
# is an older name that returns the number of molecules instead.
ideal_gas_law = amount_of_gas