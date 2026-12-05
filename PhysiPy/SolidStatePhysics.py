# SPDX-License-Identifier: MIT
"""Solid-state physics: semiconductors, metals, materials, superconductors.

Plain numbers must use SI units (named in each docstring). Quantities from a
unit library such as Pint or physipy can be passed instead.

Formulas that need a constant (hbar, k, e, ...) default to the SI values in
``constants.py`` for plain numbers. If your inputs have units, pass the
constant with units too, otherwise a TypeError is raised.

Energies are in joules. Divide by ``constants.elementary_charge`` for eV.
"""
import math

from . import constants as const
from ._units import constant_or_default


# --- Electrical -------------------------------------------------------------

def electrical_resistivity(resistance, cross_sectional_area, length):
    """Return resistivity: rho = R A / L.

    Args:
        resistance: Resistance (ohm).
        cross_sectional_area: Cross-section area (m^2).
        length: Length (m). Must not be zero.

    Returns:
        Resistivity (ohm m).
    """
    return resistance * cross_sectional_area / length


def hall_effect(hall_voltage, thickness, current, magnetic_field):
    """Return the Hall coefficient: R_H = V_H t / (I B).

    Args:
        hall_voltage: Hall voltage (V).
        thickness: Sample thickness along the field (m).
        current: Current (A).
        magnetic_field: Magnetic flux density (T). current * magnetic_field
            must not be zero.

    Returns:
        Hall coefficient (m^3/C).
    """
    return hall_voltage * thickness / (current * magnetic_field)


hall_coefficient = hall_effect


def electron_mobility(conductivity, carrier_density, charge=None):
    """Return carrier mobility: mu = sigma / (n e).

    (The old formula divided the Hall coefficient by n e, which is not a
    mobility. For the Hall mobility use ``hall_mobility``.)

    Args:
        conductivity: Electrical conductivity (S/m).
        carrier_density: Carrier density n (1/m^3). Must not be zero.
        charge: Charge of one carrier (C). Defaults to the elementary charge.

    Returns:
        Mobility (m^2 / (V s)).
    """
    e = constant_or_default(charge, const.elementary_charge, "charge",
                            conductivity, carrier_density)
    return conductivity / (carrier_density * e)


def hall_mobility(hall_coefficient, resistivity):
    """Return the Hall mobility: mu_H = R_H / rho.

    Args:
        hall_coefficient: Hall coefficient (m^3/C).
        resistivity: Resistivity (ohm m). Must not be zero.

    Returns:
        Mobility (m^2 / (V s)).
    """
    return hall_coefficient / resistivity


# --- Energy bands and semiconductors ---------------------------------------

def fermi_energy(electron_density, electron_mass=None,
                 reduced_plancks_constant=None):
    """Return the free-electron Fermi energy: E_F = hbar^2 (3 pi^2 n)^(2/3) / 2m.

    (The old formula was n h^2 / 2m plus a work function, which is not the
    Fermi energy.)

    Args:
        electron_density: Conduction electron density n (1/m^3).
        electron_mass: Electron mass (kg). Defaults to the SI value.
        reduced_plancks_constant: hbar (J s). Defaults to the SI value.

    Returns:
        Fermi energy (J). For copper (8.5e28 / m^3) about 1.1e-18 J = 7 eV.
    """
    m = constant_or_default(electron_mass, const.electron_mass,
                            "electron_mass", electron_density)
    hbar = constant_or_default(reduced_plancks_constant,
                               const.reduced_plancks_constant,
                               "reduced_plancks_constant", electron_density)
    return hbar ** 2 * (3 * const.pi ** 2 * electron_density) ** (2 / 3) / (2 * m)


def band_gap(conduction_band_minimum, valence_band_maximum):
    """Return the band gap: E_g = E_c - E_v.

    (The old formula mixed a thermal energy with the Fermi energy.)

    Args:
        conduction_band_minimum: E_c (J).
        valence_band_maximum: E_v (J).

    Returns:
        Band gap (J).

    Raises:
        ValueError: If the conduction band is below the valence band.
    """
    gap = conduction_band_minimum - valence_band_maximum
    if gap < gap * 0:
        raise ValueError("The conduction band minimum must not be below the "
                         "valence band maximum.")
    return gap


def energy_band(kinetic_energy, potential_energy):
    """Return the total energy of an electron: E = K + U.

    Args:
        kinetic_energy: Kinetic energy (J).
        potential_energy: Potential energy (J).

    Returns:
        Total energy (J).
    """
    return kinetic_energy + potential_energy


def energy_band_conduction(fermi_energy, intrinsic_fermi_level):
    """Return how far the Fermi level sits above the intrinsic level.

    E_F - E_i. Positive for n-type, negative for p-type material.

    Args:
        fermi_energy: Fermi level E_F (J).
        intrinsic_fermi_level: Intrinsic Fermi level E_i (J).

    Returns:
        Energy difference (J).
    """
    return fermi_energy - intrinsic_fermi_level


def intrinsic_carrier_concentration(effective_density_conduction,
                                    effective_density_valence, band_gap,
                                    temperature, boltzmann_constant=None):
    """Return n_i = sqrt(N_c N_v) exp(-E_g / (2 k T)).

    (The old formula used donor and acceptor densities, which belong to doped
    material, not to the intrinsic concentration.)

    Args:
        effective_density_conduction: N_c (1/m^3).
        effective_density_valence: N_v (1/m^3).
        band_gap: E_g (J).
        temperature: Temperature (K). Must be positive.
        boltzmann_constant: k (J/K). Defaults to the SI value.

    Returns:
        Intrinsic carrier concentration (1/m^3).
    """
    if not temperature > temperature * 0:
        raise ValueError("temperature must be positive.")
    k = constant_or_default(boltzmann_constant, const.boltzmann_constant,
                            "boltzmann_constant", band_gap, temperature)
    return (effective_density_conduction * effective_density_valence) ** 0.5 \
        * math.exp(-band_gap / (2 * k * temperature))


def electron_concentration(intrinsic_concentration, fermi_energy,
                           intrinsic_fermi_level, temperature,
                           boltzmann_constant=None):
    """Return the electron concentration: n = n_i exp((E_F - E_i) / k T).

    Args:
        intrinsic_concentration: n_i (1/m^3).
        fermi_energy: Fermi level E_F (J).
        intrinsic_fermi_level: Intrinsic Fermi level E_i (J).
        temperature: Temperature (K). Must be positive.
        boltzmann_constant: k (J/K). Defaults to the SI value.

    Returns:
        Electron concentration (1/m^3), in the same unit as n_i.
    """
    if not temperature > temperature * 0:
        raise ValueError("temperature must be positive.")
    k = constant_or_default(boltzmann_constant, const.boltzmann_constant,
                            "boltzmann_constant", fermi_energy,
                            intrinsic_fermi_level, temperature)
    return intrinsic_concentration * math.exp(
        (fermi_energy - intrinsic_fermi_level) / (k * temperature))


def depletion_layer_width(built_in_potential, donor_density, acceptor_density,
                          relative_permittivity, epsilon_0=None, charge=None):
    """Return the width of a p-n junction depletion layer.

    W = sqrt(2 eps_r eps_0 V_bi (N_a + N_d) / (q N_a N_d))

    (The old formula was not dimensionally consistent.)

    Args:
        built_in_potential: Built-in potential V_bi (V).
        donor_density: N_d (1/m^3). Must not be zero.
        acceptor_density: N_a (1/m^3). Must not be zero.
        relative_permittivity: eps_r of the material (11.7 for silicon).
        epsilon_0: Vacuum permittivity (F/m). Defaults to the SI value.
        charge: Elementary charge (C). Defaults to the SI value.

    Returns:
        Total depletion width (m).
    """
    eps0 = constant_or_default(epsilon_0, const.epsilon0, "epsilon_0",
                               built_in_potential, donor_density,
                               acceptor_density)
    q = constant_or_default(charge, const.elementary_charge, "charge",
                            built_in_potential, donor_density, acceptor_density)
    return (2 * relative_permittivity * eps0 * built_in_potential
            * (acceptor_density + donor_density)
            / (q * acceptor_density * donor_density)) ** 0.5


def solar_cell_efficiency(power_output, light_power_input):
    """Return solar cell efficiency as a percentage.

    Args:
        power_output: Electrical power out (W).
        light_power_input: Light power in (W). Must not be zero.

    Returns:
        Efficiency (percent, for example 20.0).
    """
    return power_output / light_power_input * 100


# --- Thermal and mechanical -------------------------------------------------

def energy_density(material_density, specific_heat_capacity, temperature_change):
    """Return the heat stored per volume: u = rho c dT.

    Args:
        material_density: Density (kg/m^3).
        specific_heat_capacity: Specific heat capacity (J/(kg K)).
        temperature_change: Temperature change (K).

    Returns:
        Energy per volume (J/m^3).
    """
    return material_density * specific_heat_capacity * temperature_change


def youngs_modulus(stress, strain):
    """Return Young's modulus: E = stress / strain.

    Args:
        stress: Stress (Pa).
        strain: Strain (dimensionless). Must not be zero.

    Returns:
        Young's modulus (Pa).
    """
    return stress / strain


def poisson_ratio(transverse_strain, longitudinal_strain):
    """Return Poisson's ratio: nu = -transverse strain / longitudinal strain.

    Args:
        transverse_strain: Strain across the load (dimensionless).
        longitudinal_strain: Strain along the load. Must not be zero.

    Returns:
        Poisson's ratio (dimensionless).
    """
    return -transverse_strain / longitudinal_strain


def thermal_conductivity(heat_flux, temperature_gradient):
    """Return thermal conductivity from Fourier's law: k = q / (dT/dx).

    (The old formula had extra thickness and area factors. For a slab of known
    power, thickness and area use ``thermal_conductivity_of_slab``.)

    Args:
        heat_flux: Heat flow per area, q (W/m^2).
        temperature_gradient: Size of dT/dx (K/m). Must not be zero.

    Returns:
        Thermal conductivity (W/(m K)).
    """
    return heat_flux / temperature_gradient


def thermal_conductivity_of_slab(power, thickness, area, temperature_difference):
    """Return conductivity from a slab: k = P L / (A dT).

    Args:
        power: Heat flow through the slab (W).
        thickness: Slab thickness L (m).
        area: Slab area A (m^2).
        temperature_difference: Temperature drop across the slab (K). Together
            with the area it must not be zero.

    Returns:
        Thermal conductivity (W/(m K)).
    """
    return power * thickness / (area * temperature_difference)


# --- Superconductors --------------------------------------------------------

def superconductivity_critical_temperature(debye_temperature, coupling_strength):
    """Return the BCS critical temperature: Tc = 1.13 theta_D exp(-1 / (N V)).

    This is the weak-coupling BCS estimate. (The old function multiplied a
    critical field by constants and did not give a temperature.)

    Args:
        debye_temperature: Debye temperature theta_D (K).
        coupling_strength: Dimensionless coupling N(0) V. Must be positive.

    Returns:
        Critical temperature (K).
    """
    if not coupling_strength > 0:
        raise ValueError("coupling_strength must be positive.")
    return 1.13 * debye_temperature * math.exp(-1 / coupling_strength)


def superconductivity_energy_gap(critical_temperature, boltzmann_constant=None):
    """Return the BCS zero-temperature gap: Delta = 1.764 k Tc.

    Args:
        critical_temperature: Tc (K).
        boltzmann_constant: k (J/K). Defaults to the SI value.

    Returns:
        Energy gap (J).
    """
    k = constant_or_default(boltzmann_constant, const.boltzmann_constant,
                            "boltzmann_constant", critical_temperature)
    return 1.764 * k * critical_temperature


def superconductivity_coherence_length(fermi_velocity, energy_gap,
                                       reduced_plancks_constant=None):
    """Return the BCS coherence length: xi = hbar v_F / (pi Delta).

    (The old formula was not the coherence length.)

    Args:
        fermi_velocity: Fermi velocity v_F (m/s).
        energy_gap: Superconducting gap Delta (J). Must not be zero.
        reduced_plancks_constant: hbar (J s). Defaults to the SI value.

    Returns:
        Coherence length (m).
    """
    hbar = constant_or_default(reduced_plancks_constant,
                               const.reduced_plancks_constant,
                               "reduced_plancks_constant", fermi_velocity,
                               energy_gap)
    return hbar * fermi_velocity / (const.pi * energy_gap)