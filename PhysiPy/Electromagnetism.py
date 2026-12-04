# SPDX-License-Identifier: MIT
"""Electromagnetism, optics and a few atomic formulas.

Plain numbers must use SI units (named in each docstring). Quantities from a
unit library such as Pint or physipy can be passed instead.

Some formulas need a constant (mu0, the elementary charge, h, ...). For plain
numbers these default to the SI values in ``constants.py``. If your inputs
have units, pass the constant with units too, otherwise a TypeError is raised.

Angles: a plain number is in degrees. Functions that return an angle give
degrees for plain input; if you pass an angle with units, the result is a
plain number in radians.

Several functions here used to repeat ones that now live in ``Electrostatics``
and ``Subatomic``. They are kept under their old names and simply point at the
shared version, so each formula exists once.
"""
import math

from . import constants as const
from . import Electrostatics
from . import Subatomic
from ._units import constant_or_default


def _radians(angle):
    """Plain numbers are degrees; unit-library angles convert themselves."""
    return angle if hasattr(angle, "to") else math.radians(angle)


def _angle_out(radians, like):
    """Return radians as degrees for plain input, or untouched for units."""
    return radians if hasattr(like, "to") else math.degrees(radians)


# --- Electric circuits and fields ------------------------------------------

resistivity = Electrostatics.resistivity
capacitance = Electrostatics.capacitance
coulombs_law = Electrostatics.electric_force
coulomb_law = coulombs_law
electric_field_strength = Electrostatics.electric_field
lorentz_force = Electrostatics.lorentz_force
hall_voltage = Electrostatics.hall_voltage


def electric_field(voltage, distance):
    """Return the uniform electric field between plates: E = V / d.

    (For the field of a point charge use ``electric_field_strength``.)

    Args:
        voltage: Potential difference (V).
        distance: Separation (m). Must not be zero.

    Returns:
        Electric field (V/m).
    """
    return voltage / distance


def electric_potential_energy(charge, voltage):
    """Return the energy of a charge in a potential: U = q V.

    Args:
        charge: Charge (C).
        voltage: Electric potential (V).

    Returns:
        Energy (J).
    """
    return charge * voltage


def electric_flux_density(charge, area):
    """Return the electric flux density: D = Q / A.

    Args:
        charge: Enclosed charge (C).
        area: Area (m^2). Must not be zero.

    Returns:
        Electric flux density (C/m^2).
    """
    return charge / area


def number_of_ions(charge, elementary_charge=None):
    """Return how many elementary charges make up a charge: n = Q / e.

    Args:
        charge: Total charge (C).
        elementary_charge: e (C). Defaults to the SI value.

    Returns:
        Number of charges (dimensionless).
    """
    e = constant_or_default(elementary_charge, const.elementary_charge,
                            "elementary_charge", charge)
    return charge / e


# --- Magnetism and induction -----------------------------------------------

def magnetic_field_strength(force, length, current):
    """Return the magnetic flux density from the force on a wire: B = F / (I L).

    The wire must be perpendicular to the field. (The old name says "field
    strength" but the result is B, in tesla.)

    Args:
        force: Force on the wire (N).
        length: Length of wire in the field (m).
        current: Current (A). length * current must not be zero.

    Returns:
        Magnetic flux density (T).
    """
    return force / (length * current)


def magnetic_flux_density(magnetic_flux, area):
    """Return the magnetic flux density: B = Phi / A.

    Args:
        magnetic_flux: Magnetic flux (Wb).
        area: Area, perpendicular to the field (m^2).

    Returns:
        Magnetic flux density (T).
    """
    return magnetic_flux / area


def magnetic_flux(magnetic_flux_density, area):
    """Return the magnetic flux: Phi = B A (field perpendicular to the area).

    Args:
        magnetic_flux_density: B (T).
        area: Area (m^2).

    Returns:
        Magnetic flux (Wb).
    """
    return magnetic_flux_density * area


def magnetic_force(magnetic_field, length, current):
    """Return the force on a wire perpendicular to a field: F = B I L.

    Args:
        magnetic_field: B (T).
        length: Length of wire in the field (m).
        current: Current (A).

    Returns:
        Force (N).
    """
    return magnetic_field * length * current


def number_of_flux_quanta(magnetic_flux, flux_quantum=None):
    """Return how many flux quanta a flux contains: n = Phi / Phi_0.

    Phi_0 = h / (2 e) = 2.067833848e-15 Wb. (The old function divided by
    R_K / 2 pi, which is not the flux quantum.)

    Args:
        magnetic_flux: Magnetic flux (Wb).
        flux_quantum: Phi_0 (Wb). Defaults to the SI value.

    Returns:
        Number of flux quanta (dimensionless).
    """
    phi0 = constant_or_default(flux_quantum, const.magnetic_flux_quantum,
                               "flux_quantum", magnetic_flux)
    return magnetic_flux / phi0


def faradays_law(emf, time, number_of_turns):
    """Return the flux change that produces an average emf: dPhi = emf dt / N.

    Args:
        emf: Average induced emf (V).
        time: Time over which the flux changes (s).
        number_of_turns: Turns in the coil. Must not be zero.

    Returns:
        Change in magnetic flux (Wb).
    """
    return emf * time / number_of_turns


def induced_emf(change_in_magnetic_flux, time, number_of_turns=1):
    """Return the induced emf: emf = -N dPhi / dt.

    The minus sign is Lenz's law: the emf opposes the change.

    Args:
        change_in_magnetic_flux: Change in flux (Wb).
        time: Time taken (s). Must not be zero.
        number_of_turns: Turns in the coil. Default 1.

    Returns:
        Induced emf (V).
    """
    return -number_of_turns * change_in_magnetic_flux / time


def self_induced_emf(inductance, current_rate_of_change):
    """Return the emf across an inductor: emf = L dI/dt.

    Args:
        inductance: L (H).
        current_rate_of_change: dI/dt (A/s).

    Returns:
        Emf (V).
    """
    return inductance * current_rate_of_change


# Old name. It returns an emf, not an inductance, hence the clearer name above.
self_inductance = self_induced_emf


def mutual_inductance(emf, current_rate_of_change):
    """Return the mutual inductance: M = emf / (dI/dt).

    Args:
        emf: Emf induced in the second coil (V).
        current_rate_of_change: dI/dt in the first coil (A/s). Not zero.

    Returns:
        Mutual inductance (H).
    """
    return emf / current_rate_of_change


def magnetic_field_inside_a_solenoid(number_of_turns, current, length,
                                     mu0=None):
    """Return the field inside a long solenoid: B = mu0 N I / L.

    Args:
        number_of_turns: Total turns.
        current: Current (A).
        length: Solenoid length (m).
        mu0: Vacuum permeability (N/A^2). Defaults to the SI value.

    Returns:
        Magnetic flux density (T).
    """
    mu = constant_or_default(mu0, const.mu0, "mu0", current, length)
    return mu * number_of_turns * current / length


def magnetic_field_around_a_wire(current, radius, mu0=None):
    """Return the field around a long straight wire: B = mu0 I / (2 pi r).

    Args:
        current: Current (A).
        radius: Distance from the wire (m). Must not be zero.
        mu0: Vacuum permeability (N/A^2). Defaults to the SI value.

    Returns:
        Magnetic flux density (T).
    """
    mu = constant_or_default(mu0, const.mu0, "mu0", current, radius)
    return mu * current / (2 * const.pi * radius)


# --- Optics ----------------------------------------------------------------

def snells_law(n1, angle_of_incidence, n2):
    """Return the refraction angle: sin(theta2) = n1 sin(theta1) / n2.

    (The old function returned sin(theta2); this returns the angle.)

    Args:
        n1: Refractive index of the first medium.
        angle_of_incidence: Angle of incidence from the normal. Plain number
            in degrees.
        n2: Refractive index of the second medium.

    Returns:
        Angle of refraction (degrees for plain input, radians if the input
        angle has units).

    Raises:
        ValueError: If the light is totally internally reflected.
    """
    s = n1 * math.sin(_radians(angle_of_incidence)) / n2
    if abs(s) > 1:
        raise ValueError("Total internal reflection: no refracted ray.")
    return _angle_out(math.asin(s), angle_of_incidence)


def critical_angle(n1, n2):
    """Return the critical angle for total internal reflection.

    theta_c = asin(n2 / n1), going from the denser medium n1 into n2.

    Args:
        n1: Refractive index of the denser medium.
        n2: Refractive index of the less dense medium (n2 <= n1).

    Returns:
        Critical angle in degrees.

    Raises:
        ValueError: If n2 > n1 (there is no critical angle).
    """
    ratio = n2 / n1
    if ratio > 1:
        raise ValueError("No critical angle: n2 must not exceed n1.")
    return math.degrees(math.asin(ratio))


# --- Atomic and quantum effects --------------------------------------------

def de_broglie_wavelength(momentum, plancks_constant=None):
    """Return the de Broglie wavelength: lambda = h / p.

    Args:
        momentum: Momentum (kg m/s).
        plancks_constant: h (J s). Defaults to the SI value.

    Returns:
        Wavelength (m).
    """
    return Subatomic.de_broglie_wavelength(momentum, plancks_constant)


def de_broglie_wavelength_matter_wave(mass, velocity, plancks_constant=None):
    """Return the de Broglie wavelength of a particle: lambda = h / (m v).

    Args:
        mass: Mass (kg).
        velocity: Speed (m/s).
        plancks_constant: h (J s). Defaults to the SI value.

    Returns:
        Wavelength (m).
    """
    return Subatomic.de_broglie_wavelength(mass * velocity, plancks_constant)


def compton_wavelength_change(scattering_angle, compton_wavelength=None):
    """Return the Compton wavelength shift: d_lambda = lambda_c (1 - cos theta).

    (The old function subtracted this from the starting wavelength and used
    radians. Use ``compton_scattered_wavelength`` for the final wavelength.)

    Args:
        scattering_angle: Photon scattering angle. Plain number in degrees.
        compton_wavelength: h / (m_e c) (m). Defaults to the SI value.

    Returns:
        Increase in wavelength (m).
    """
    lc = constant_or_default(compton_wavelength, const.compton_wavelength,
                             "compton_wavelength", scattering_angle)
    return lc * (1 - math.cos(_radians(scattering_angle)))


def compton_scattered_wavelength(initial_wavelength, scattering_angle,
                                 compton_wavelength=None):
    """Return the photon wavelength after Compton scattering.

    lambda' = lambda + lambda_c (1 - cos theta)

    Args:
        initial_wavelength: Wavelength before scattering (m).
        scattering_angle: Scattering angle. Plain number in degrees.
        compton_wavelength: h / (m_e c) (m). Defaults to the SI value.

    Returns:
        Wavelength after scattering (m).
    """
    lc = constant_or_default(compton_wavelength, const.compton_wavelength,
                             "compton_wavelength", initial_wavelength,
                             scattering_angle)
    return initial_wavelength + lc * (1 - math.cos(_radians(scattering_angle)))


def bohr_orbit_radius(principal_quantum_number):
    """Return the Bohr radius of hydrogen orbit n: r = n^2 a0.

    (The old formula was wrong.)

    Args:
        principal_quantum_number: n = 1, 2, 3, ...

    Returns:
        Orbit radius (m).
    """
    return Subatomic.bohr_radius(1, principal_quantum_number)


def fermi_energy(fermi_level, elementary_charge=None):
    """Convert a Fermi level given in electron-volts to joules: E = level * e.

    Args:
        fermi_level: Fermi level (eV), as a plain number.
        elementary_charge: e (C), i.e. joules per eV. Defaults to the SI value.

    Returns:
        Energy (J).
    """
    e = constant_or_default(elementary_charge, const.elementary_charge,
                            "elementary_charge", fermi_level)
    return fermi_level * e


def photoelectric_effect_work_function(frequency, max_kinetic_energy,
                                       plancks_constant=None):
    """Return the work function: phi = h f - K_max.

    (The old function subtracted a frequency from an energy.)

    Args:
        frequency: Light frequency (Hz).
        max_kinetic_energy: Maximum kinetic energy of emitted electrons (J).
        plancks_constant: h (J s). Defaults to the SI value.

    Returns:
        Work function (J).
    """
    h = constant_or_default(plancks_constant, const.plancks_constant,
                            "plancks_constant", frequency, max_kinetic_energy)
    return h * frequency - max_kinetic_energy


def photoelectric_effect_max_velocity(stopping_potential, elementary_charge=None,
                                      electron_mass=None):
    """Return the fastest emitted electron: v = sqrt(2 e V_stop / m).

    (The old function also subtracted the work function from the stopping
    potential, which is already the net result.)

    Args:
        stopping_potential: Stopping potential (V).
        elementary_charge: e (C). Defaults to the SI value.
        electron_mass: m_e (kg). Defaults to the SI value.

    Returns:
        Speed (m/s).
    """
    e = constant_or_default(elementary_charge, const.elementary_charge,
                            "elementary_charge", stopping_potential)
    m = constant_or_default(electron_mass, const.electron_mass,
                            "electron_mass", stopping_potential)
    return (2 * e * stopping_potential / m) ** 0.5


# --- Nuclear (same formulas as in Subatomic) --------------------------------

decay_law = Subatomic.radioactive_decay
half_life = Subatomic.half_life
nuclear_binding_energy = Subatomic.mass_energy_equivalence
einstein_mass_energy_equivalence = Subatomic.mass_energy_equivalence


def decay_constant_from_quantities(initial_quantity, final_quantity, time):
    """Return the decay constant from two measurements: lambda = ln(N0/N) / t.

    (The old ``radioactive_decay`` here had an extra factor of N0.)

    Args:
        initial_quantity: Amount at the start (any unit; same as final).
        final_quantity: Amount after the time (same unit). Must be > 0.
        time: Elapsed time (s). Must not be zero.

    Returns:
        Decay constant (1/s).
    """
    return math.log(initial_quantity / final_quantity) / time