# SPDX-License-Identifier: MIT
"""Electrostatics and basic circuit formulas.

Plain numbers must use SI units (named in each docstring). Quantities from a
unit library such as Pint or physipy can be passed instead.

Some formulas need a constant: Coulomb's constant, the vacuum permittivity
or the elementary charge. For plain numbers these default to the SI values
in ``constants.py``. If your inputs have units, pass the constant with units
too, otherwise a TypeError is raised.

Note: ``ohms_law`` here returns the *resistance* (V / I). The function of the
same name in ``Electricity`` returns the current.
"""
from functools import reduce
from operator import add

from . import constants as const
from . import Electricity
from ._units import constant_or_default


def electric_force(charge1, charge2, distance, coulombs_constant=None):
    """Return the force between two point charges: F = k q1 q2 / r^2.

    Positive means repulsion, negative means attraction.

    Args:
        charge1: First charge (C).
        charge2: Second charge (C).
        distance: Distance between the charges (m).
        coulombs_constant: k (N m^2 C^-2). Defaults to the SI value.

    Returns:
        Force (N).
    """
    return Electricity.force_electrostatics(charge1, charge2, distance,
                                            coulombs_constant)


def electric_field(charge, distance, coulombs_constant=None):
    """Return the electric field of a point charge: E = k q / r^2.

    Args:
        charge: Source charge (C).
        distance: Distance from the charge (m).
        coulombs_constant: k (N m^2 C^-2). Defaults to the SI value.

    Returns:
        Electric field (N/C, equal to V/m).
    """
    k = constant_or_default(coulombs_constant, const.Coulombs_constant,
                            "coulombs_constant", charge, distance)
    return k * charge / distance ** 2


def electric_potential(charge, distance, coulombs_constant=None):
    """Return the electric potential of a point charge: V = k q / r.

    Args:
        charge: Source charge (C).
        distance: Distance from the charge (m).
        coulombs_constant: k (N m^2 C^-2). Defaults to the SI value.

    Returns:
        Electric potential (V).
    """
    k = constant_or_default(coulombs_constant, const.Coulombs_constant,
                            "coulombs_constant", charge, distance)
    return k * charge / distance


def capacitance(charge, voltage):
    """Return capacitance: C = Q / V.

    Args:
        charge: Charge stored (C).
        voltage: Potential difference across the capacitor (V).

    Returns:
        Capacitance (F).
    """
    return charge / voltage


def electric_current(charge, time):
    """Return the average current: I = Q / t.

    Args:
        charge: Charge that passed (C).
        time: Elapsed time (s).

    Returns:
        Current (A).
    """
    return charge / time


def resistance(voltage, current):
    """Return resistance from Ohm's law: R = V / I.

    Args:
        voltage: Potential difference (V).
        current: Current (A).

    Returns:
        Resistance (ohm).
    """
    return voltage / current


def ohms_law(voltage, current):
    """Return resistance from Ohm's law: R = V / I.

    This is the same calculation as ``resistance``. (``Electricity.ohms_law``
    returns the current instead.)

    Args:
        voltage: Potential difference (V).
        current: Current (A).

    Returns:
        Resistance (ohm).
    """
    return voltage / current


def coulombs_law(electric_field, charge):
    """Return the force on a charge in an electric field: F = q E.

    Args:
        electric_field: Electric field at the charge (N/C).
        charge: The charge (C).

    Returns:
        Force (N).
    """
    return electric_field * charge


def gauss_law(charge_enclosed, epsilon_0=None):
    """Return the electric flux through a closed surface: Phi = Q / epsilon_0.

    Args:
        charge_enclosed: Total charge inside the surface (C).
        epsilon_0: Permittivity (F/m). Defaults to the vacuum value.

    Returns:
        Electric flux (N m^2 / C).
    """
    e0 = constant_or_default(epsilon_0, const.epsilon0, "epsilon_0",
                             charge_enclosed)
    return charge_enclosed / e0


def faradays_law(emf, time):
    """Return the magnitude of the flux change that produces a steady emf.

    From |emf| = |d(flux)| / dt, so |d(flux)| = emf * t. The minus sign of
    Lenz's law is not included.

    Args:
        emf: Induced emf, assumed constant (V).
        time: Time over which it acts (s).

    Returns:
        Magnitude of the change in magnetic flux (Wb).
    """
    return emf * time


def magnetic_field(force, charge, velocity):
    """Return the field from the force on a moving charge: B = F / (q v).

    Assumes the velocity is perpendicular to the field.

    Args:
        force: Magnetic force on the charge (N).
        charge: The charge (C).
        velocity: Speed of the charge (m/s).

    Returns:
        Magnetic field (T).
    """
    return force / (charge * velocity)


def lorentz_force(charge, velocity, magnetic_field):
    """Return the magnetic force on a moving charge: F = q v B.

    Assumes the velocity is perpendicular to the field.

    Args:
        charge: The charge (C).
        velocity: Speed of the charge (m/s).
        magnetic_field: Magnetic field (T).

    Returns:
        Force (N).
    """
    return charge * velocity * magnetic_field


def hall_voltage(magnetic_field, current, charge_carrier_density, thickness,
                 charge=None):
    """Return the Hall voltage across a conductor: V = I B / (n q t).

    Args:
        magnetic_field: Field perpendicular to the current (T).
        current: Current through the conductor (A).
        charge_carrier_density: Charge carriers per volume, n (1/m^3).
        thickness: Thickness of the conductor along the field (m).
        charge: Charge of one carrier, q (C). Defaults to the elementary
            charge, which is right for electrons and singly charged carriers.

    Returns:
        Hall voltage (V).
    """
    q = constant_or_default(charge, const.elementary_charge, "charge",
                            magnetic_field, current, charge_carrier_density,
                            thickness)
    return (magnetic_field * current) / (charge_carrier_density * q * thickness)


def drift_velocity(current, charge_carrier_density, cross_sectional_area,
                   charge=None):
    """Return the drift speed of charge carriers: v = I / (n q A).

    Args:
        current: Current (A).
        charge_carrier_density: Charge carriers per volume, n (1/m^3).
        cross_sectional_area: Cross-sectional area of the conductor (m^2).
        charge: Charge of one carrier, q (C). Defaults to the elementary
            charge, which is right for electrons and singly charged carriers.

    Returns:
        Drift velocity (m/s).
    """
    q = constant_or_default(charge, const.elementary_charge, "charge",
                            current, charge_carrier_density,
                            cross_sectional_area)
    return current / (q * charge_carrier_density * cross_sectional_area)


def resistivity(resistance, cross_sectional_area, length):
    """Return the resistivity of a wire's material: rho = R A / L.

    Args:
        resistance: Resistance of the wire (ohm).
        cross_sectional_area: Cross-sectional area (m^2).
        length: Length of the wire (m).

    Returns:
        Resistivity (ohm m).
    """
    return resistance * (cross_sectional_area / length)


def series_resistance(*resistances):
    """Return the total resistance of resistors in series: R = R1 + R2 + ...

    Args:
        *resistances: One or more resistances (ohm).

    Returns:
        Total resistance (ohm).

    Raises:
        ValueError: If no resistances are given.
    """
    if not resistances:
        raise ValueError("At least one resistance is required.")
    return reduce(add, resistances)


def parallel_resistance(*resistances):
    """Return the total resistance of resistors in parallel.

    1 / R = 1 / R1 + 1 / R2 + ...

    Args:
        *resistances: One or more resistances (ohm). None may be zero.

    Returns:
        Total resistance (ohm).

    Raises:
        ValueError: If no resistances are given.
    """
    if not resistances:
        raise ValueError("At least one resistance is required.")
    return 1 / reduce(add, (1 / r for r in resistances))