# SPDX-License-Identifier: MIT
"""Subatomic and nuclear formulas.

Plain numbers must use SI units (named in each docstring). Quantities from a
unit library such as Pint or physipy can be passed instead.

Energies are in joules. To convert to electron volts, divide by the
elementary charge (``constants.elementary_charge``). Lengths are in meters.

Formulas that need a physical constant (c or h) use the SI value from
``constants.py`` for plain numbers. If your inputs have units, pass the
constant with units too, otherwise a TypeError is raised.
"""
import math
from functools import reduce
from operator import add

from . import constants as const
from ._units import constant_or_default


def mass_energy_equivalence(mass, speed_of_light=None):
    """Return the rest energy of a mass: E = m c^2.

    Args:
        mass: Mass (kg).
        speed_of_light: c (m/s). Defaults to the SI value.

    Returns:
        Energy (J).
    """
    c = constant_or_default(speed_of_light, const.speed_of_light,
                            "speed_of_light", mass)
    return mass * c ** 2


def decay_energy(mass_parent, mass_daughters, speed_of_light=None):
    """Return the energy released by a decay: Q = (m_parent - sum m_daughters) c^2.

    A positive value means the decay can happen. Use rest masses of all the
    products, including any electrons.

    Args:
        mass_parent: Mass of the original particle or nucleus (kg).
        mass_daughters: Masses of the decay products (list of kg).
        speed_of_light: c (m/s). Defaults to the SI value.

    Returns:
        Energy released (J).
    """
    daughters = list(mass_daughters)
    if not daughters:
        raise ValueError("At least one daughter mass is required.")
    c = constant_or_default(speed_of_light, const.speed_of_light,
                            "speed_of_light", mass_parent, *daughters)
    return (mass_parent - reduce(add, daughters)) * c ** 2


def de_broglie_wavelength(momentum, plancks_constant=None):
    """Return the de Broglie wavelength: wavelength = h / p.

    For a particle with mass m and speed v, the momentum is p = m v.

    Args:
        momentum: Momentum of the particle (kg m/s). Must not be zero.
        plancks_constant: h (J s). Defaults to the SI value.

    Returns:
        Wavelength (m).
    """
    h = constant_or_default(plancks_constant, const.plancks_constant,
                            "plancks_constant", momentum)
    return h / momentum


def bohr_radius(atomic_number, n=1):
    """Return the orbit radius of a one-electron atom: r = n^2 a0 / Z.

    Applies to hydrogen and hydrogen-like ions such as He+ and Li2+.

    Args:
        atomic_number: Number of protons in the nucleus, Z (dimensionless).
        n: Principal quantum number, 1 for the ground state (dimensionless).

    Returns:
        Orbit radius (m), as a plain number.
    """
    return n ** 2 * const.bohr_radius / atomic_number


def energy_level_hydrogen(n, atomic_number=1):
    """Return the energy of level n in a one-electron atom: E = -Z^2 E_R / n^2.

    E_R is the Rydberg energy, about 13.6 eV. The result is negative because
    the electron is bound; zero is the free electron.

    Args:
        n: Principal quantum number, 1 for the ground state (dimensionless).
        atomic_number: Number of protons, Z. 1 for hydrogen (dimensionless).

    Returns:
        Energy (J), as a plain number. Divide by the elementary charge for eV.
    """
    rydberg_energy = const.finestructure_constant ** 2 * const.electron_mass \
        * const.speed_of_light ** 2 / 2
    return -rydberg_energy * atomic_number ** 2 / n ** 2


def radioactive_decay(initial_amount, decay_constant, time):
    """Return the amount remaining after a time: N = N0 exp(-lambda t).

    Args:
        initial_amount: Starting amount (number of nuclei, moles, or mass).
        decay_constant: Decay constant, lambda (1/s).
        time: Elapsed time (s).

    Returns:
        Amount remaining, in the same unit as the starting amount.
    """
    return initial_amount * math.exp(-decay_constant * time)


def half_life(decay_constant):
    """Return the half-life: t_half = ln(2) / lambda.

    Args:
        decay_constant: Decay constant, lambda (1/s). Must not be zero.

    Returns:
        Half-life (s).
    """
    return math.log(2) / decay_constant


# Old name from earlier versions, kept so existing code keeps working.
# It was never a binding energy: it computes the energy released by a decay.
binding_energy = decay_energy