# SPDX-License-Identifier: MIT
"""Gravitation formulas.

Plain numbers must use SI units (named in each docstring). Quantities from a
unit library such as Pint or physipy can be passed instead.

Several formulas need the gravitational constant G, Earth's gravity or
Earth's radius. For plain numbers these default to the SI values in
``constants.py``. If your inputs have units, pass the constant with units
too, for example::

    G = 6.6743e-11 * u.m**3 / (u.kg * u.s**2)
    escape_velocity(mass, radius, gravitational_constant=G)

Leaving it out then raises a TypeError instead of returning a result with
the wrong units.
"""
import math

from . import constants as const
from ._units import constant_or_default


def gravitational_force(mass1, mass2, distance, gravitational_constant=None):
    """Return the attractive force between two masses: F = G m1 m2 / r^2.

    Args:
        mass1: First mass (kg).
        mass2: Second mass (kg).
        distance: Distance between the centers of mass (m).
        gravitational_constant: G (m^3 kg^-1 s^-2). Defaults to the SI value.

    Returns:
        Force (N).
    """
    G = constant_or_default(gravitational_constant, const.G,
                            "gravitational_constant", mass1, mass2, distance)
    return G * mass1 * mass2 / distance ** 2


def gravitational_potential_energy(mass1, mass2, distance,
                                   gravitational_constant=None):
    """Return the potential energy of two masses: U = -G m1 m2 / r.

    The zero of energy is at infinite separation, so the value is negative.

    Args:
        mass1: First mass (kg).
        mass2: Second mass (kg).
        distance: Distance between the centers of mass (m).
        gravitational_constant: G (m^3 kg^-1 s^-2). Defaults to the SI value.

    Returns:
        Potential energy (J).
    """
    G = constant_or_default(gravitational_constant, const.G,
                            "gravitational_constant", mass1, mass2, distance)
    return -(G * mass1 * mass2) / distance


def gravitational_field_strength(mass, distance, gravitational_constant=None):
    """Return the field strength at a distance from a mass: g = G M / r^2.

    Args:
        mass: Mass producing the field (kg).
        distance: Distance from its center (m).
        gravitational_constant: G (m^3 kg^-1 s^-2). Defaults to the SI value.

    Returns:
        Field strength (N/kg, equal to m/s^2).
    """
    G = constant_or_default(gravitational_constant, const.G,
                            "gravitational_constant", mass, distance)
    return G * mass / distance ** 2


def gravitational_acceleration(mass, distance, gravitational_constant=None):
    """Return the acceleration of a small body toward a mass: a = G M / r^2.

    This is the same quantity as ``gravitational_field_strength``.

    Args:
        mass: Mass producing the field (kg).
        distance: Distance from its center (m).
        gravitational_constant: G (m^3 kg^-1 s^-2). Defaults to the SI value.

    Returns:
        Acceleration (m/s^2).
    """
    return gravitational_field_strength(mass, distance, gravitational_constant)


def gravitational_potential(mass, distance, gravitational_constant=None):
    """Return the potential per unit mass at a distance: V = -G M / r.

    Args:
        mass: Mass producing the field (kg).
        distance: Distance from its center (m).
        gravitational_constant: G (m^3 kg^-1 s^-2). Defaults to the SI value.

    Returns:
        Gravitational potential (J/kg).
    """
    G = constant_or_default(gravitational_constant, const.G,
                            "gravitational_constant", mass, distance)
    return -(G * mass) / distance


def escape_velocity(mass, radius, gravitational_constant=None):
    """Return the speed needed to escape from a radius: v = sqrt(2 G M / r).

    Args:
        mass: Mass of the body (kg).
        radius: Distance from its center, such as the surface radius (m).
        gravitational_constant: G (m^3 kg^-1 s^-2). Defaults to the SI value.

    Returns:
        Escape velocity (m/s).
    """
    G = constant_or_default(gravitational_constant, const.G,
                            "gravitational_constant", mass, radius)
    return (2 * G * mass / radius) ** 0.5


def orbital_velocity(mass, radius, gravitational_constant=None):
    """Return the speed of a circular orbit: v = sqrt(G M / r).

    Args:
        mass: Mass of the central body (kg).
        radius: Orbit radius, measured from the body's center (m).
        gravitational_constant: G (m^3 kg^-1 s^-2). Defaults to the SI value.

    Returns:
        Orbital speed (m/s).
    """
    G = constant_or_default(gravitational_constant, const.G,
                            "gravitational_constant", mass, radius)
    return (G * mass / radius) ** 0.5


def period_of_orbit(mass, radius, gravitational_constant=None):
    """Return the period of a circular orbit: T = 2 pi sqrt(r^3 / (G M)).

    Args:
        mass: Mass of the central body (kg).
        radius: Orbit radius, measured from the body's center (m).
        gravitational_constant: G (m^3 kg^-1 s^-2). Defaults to the SI value.

    Returns:
        Orbital period (s).
    """
    G = constant_or_default(gravitational_constant, const.G,
                            "gravitational_constant", mass, radius)
    return 2 * math.pi * (radius ** 3 / (G * mass)) ** 0.5


def keplers_third_law(period, semi_major_axis):
    """Return the ratio T^2 / a^3, which is the same for all bodies that
    orbit the same central mass.

    Args:
        period: Orbital period (s).
        semi_major_axis: Semi-major axis of the orbit (m).

    Returns:
        T^2 / a^3 (s^2/m^3). It equals 4 pi^2 / (G M).
    """
    return period ** 2 / semi_major_axis ** 3


def weight(mass, gravitational_field_strength):
    """Return weight, the gravitational force on a mass: W = m g.

    Args:
        mass: Mass (kg).
        gravitational_field_strength: Local g (N/kg, equal to m/s^2).
            About 9.81 on Earth, but 1.62 on the Moon.

    Returns:
        Weight (N).
    """
    return mass * gravitational_field_strength


def g_in_depth(depth, surface_gravity=None, radius=None):
    """Return gravity below the surface: g' = g (1 - d / R).

    Assumes a planet of uniform density, and depth no larger than the radius.
    Earth's density is not uniform, so this is only an approximation.

    Args:
        depth: Depth below the surface (m). Note this is meters, where
            earlier versions of PhysiPy used kilometers.
        surface_gravity: Gravity at the surface (m/s^2). Defaults to
            standard gravity.
        radius: Radius of the planet (m). Defaults to Earth's mean radius.

    Returns:
        Gravity at that depth (m/s^2).
    """
    g = constant_or_default(surface_gravity, const.g, "surface_gravity", depth)
    R = constant_or_default(radius, const.earth_radius, "radius", depth)
    return g * (1 - depth / R)


def areal_velocity(area_swept, time):
    """Return the rate at which a line to the center sweeps out area.

    This is constant for an orbiting body (Kepler's second law).

    Args:
        area_swept: Area swept out (m^2).
        time: Elapsed time (s).

    Returns:
        Areal velocity (m^2/s).
    """
    return area_swept / time


# Old names from earlier versions, kept so existing code keeps working.
gravity = gravitational_force            # was gravity(m1, m2, r)
G_Potential = gravitational_potential    # was G_Potential(M, r)
axial_velocity = areal_velocity          # misnamed; "axial" was a typo for "areal"