# SPDX-License-Identifier: MIT
"""Electricity formulas: Ohm's law, electrical power and Coulomb's law.

Plain numbers must use SI units (named in each docstring). Quantities from a
unit library such as Pint or physipy can be passed instead.

``force_electrostatics`` needs Coulomb's constant. For plain numbers it
defaults to the SI value in ``constants.py``. If your inputs have units, pass
the constant with units too, otherwise a TypeError is raised.
"""
from . import constants as const
from ._units import constant_or_default


def force_electrostatics(charge1, charge2, distance, coulombs_constant=None):
    """Return the force between two point charges: F = k q1 q2 / r^2.

    The sign shows the direction along the line joining the charges:
    positive means repulsion (like charges), negative means attraction
    (opposite charges).

    Args:
        charge1: First charge (C).
        charge2: Second charge (C).
        distance: Distance between the charges (m).
        coulombs_constant: Coulomb's constant k (N m^2 C^-2). Defaults to
            the SI value for a vacuum.

    Returns:
        Force (N).
    """
    k = constant_or_default(coulombs_constant, const.Coulombs_constant,
                            "coulombs_constant", charge1, charge2, distance)
    return k * charge1 * charge2 / distance ** 2


def resistance(voltage, current):
    """Return resistance from Ohm's law: R = V / I.

    Args:
        voltage: Potential difference (V).
        current: Current (A). Must not be zero.

    Returns:
        Resistance (ohm).

    Raises:
        ValueError: If the current is zero.
    """
    try:
        return voltage / current
    except ZeroDivisionError:
        raise ValueError("Current cannot be zero for resistance calculation.") from None


def current(voltage, resistance):
    """Return current from Ohm's law: I = V / R.

    Args:
        voltage: Potential difference (V).
        resistance: Resistance (ohm). Must not be zero.

    Returns:
        Current (A).

    Raises:
        ValueError: If the resistance is zero.
    """
    try:
        return voltage / resistance
    except ZeroDivisionError:
        raise ValueError("Resistance cannot be zero for current calculation.") from None


def voltage(current, resistance):
    """Return voltage from Ohm's law: V = I R.

    Args:
        current: Current (A).
        resistance: Resistance (ohm).

    Returns:
        Potential difference (V).
    """
    return current * resistance


def power(voltage, current):
    """Return electrical power: P = V I.

    Args:
        voltage: Potential difference (V).
        current: Current (A).

    Returns:
        Power (W).
    """
    return voltage * current


def ohms_law(voltage, resistance):
    """Return the current through a resistance: I = V / R.

    This is the same calculation as ``current``.

    Args:
        voltage: Potential difference (V).
        resistance: Resistance (ohm). Must not be zero.

    Returns:
        Current (A).

    Raises:
        ValueError: If the resistance is zero.
    """
    try:
        return voltage / resistance
    except ZeroDivisionError:
        raise ValueError("Resistance cannot be zero for ohms law calculation.") from None