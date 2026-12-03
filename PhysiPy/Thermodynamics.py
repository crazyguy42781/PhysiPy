# SPDX-License-Identifier: MIT
"""Thermodynamics formulas.

Plain numbers must use SI units (named in each docstring). Quantities from a
unit library such as Pint or physipy can be passed instead.

Conventions used throughout:

* Temperatures are absolute (kelvin), except in the two Celsius conversion
  functions. With Pint, use kelvin quantities, not degrees Celsius.
* Molar mass is in kg/mol (nitrogen is 0.028), not g/mol.
* In the first law, ``work_done`` is work done *on* the system (``dU = Q + W``).

Some formulas need the gas constant, Boltzmann's constant or the
Stefan-Boltzmann constant. For plain numbers these default to the SI values
in ``constants.py``. If your inputs have units, pass the constant with units
too, otherwise a TypeError is raised.
"""
from . import constants as const
from ._units import constant_or_default


def convert_celsius_to_kelvin(celsius):
    """Convert a temperature from degrees Celsius to kelvin.

    Args:
        celsius: Temperature (degrees Celsius), as a plain number.

    Returns:
        Temperature (K).
    """
    return celsius + 273.15


def convert_kelvin_to_celsius(kelvin):
    """Convert a temperature from kelvin to degrees Celsius.

    Args:
        kelvin: Temperature (K), as a plain number.

    Returns:
        Temperature (degrees Celsius).
    """
    return kelvin - 273.15


def number_of_molecules(pressure, volume, temperature, boltzmann_constant=None):
    """Return the number of molecules in an ideal gas: N = P V / (k T).

    Args:
        pressure: Absolute pressure (Pa).
        volume: Volume (m^3).
        temperature: Absolute temperature (K).
        boltzmann_constant: k (J/K). Defaults to the SI value.

    Returns:
        Number of molecules (dimensionless).
    """
    k = constant_or_default(boltzmann_constant, const.boltzmann_constant,
                            "boltzmann_constant", pressure, volume, temperature)
    return (pressure * volume) / (k * temperature)


def amount_of_gas(pressure, volume, temperature, gas_constant=None):
    """Return the amount of an ideal gas in moles: n = P V / (R T).

    Args:
        pressure: Absolute pressure (Pa).
        volume: Volume (m^3).
        temperature: Absolute temperature (K).
        gas_constant: R (J mol^-1 K^-1). Defaults to the SI value.

    Returns:
        Amount of gas (mol).
    """
    R = constant_or_default(gas_constant, const.gas_constant,
                            "gas_constant", pressure, volume, temperature)
    return (pressure * volume) / (R * temperature)


def thermal_expansion_coefficient(change_in_length, original_length,
                                  change_in_temperature):
    """Return the linear expansion coefficient: alpha = dL / (L0 dT).

    Args:
        change_in_length: Change in length (m).
        original_length: Original length (m).
        change_in_temperature: Change in temperature (K).

    Returns:
        Coefficient of linear thermal expansion (1/K).
    """
    return change_in_length / (original_length * change_in_temperature)


def heat_transfer_conduction(thermal_conductivity, area, temperature_difference,
                             thickness):
    """Return the rate of heat flow by conduction: P = k A dT / d.

    Args:
        thermal_conductivity: Thermal conductivity (W m^-1 K^-1).
        area: Cross-sectional area (m^2).
        temperature_difference: Temperature difference across the material (K).
        thickness: Thickness of the material (m).

    Returns:
        Heat flow rate (W).
    """
    return (thermal_conductivity * area * temperature_difference) / thickness


def heat_transfer_convection(heat_transfer_coefficient, area,
                             temperature_difference):
    """Return the rate of heat flow by convection: P = h A dT.

    Args:
        heat_transfer_coefficient: Convection coefficient (W m^-2 K^-1).
        area: Surface area (m^2).
        temperature_difference: Surface minus fluid temperature (K).

    Returns:
        Heat flow rate (W).
    """
    return heat_transfer_coefficient * area * temperature_difference


def heat_transfer_radiation(emissivity, area, temperature1, temperature2,
                            stefan_boltzmann_constant=None):
    """Return the net radiated power between two temperatures.

    P = e sigma A (T1^4 - T2^4)

    Args:
        emissivity: Emissivity of the surface (0 to 1, dimensionless).
        area: Radiating surface area (m^2).
        temperature1: Absolute temperature of the surface (K).
        temperature2: Absolute temperature of the surroundings (K).
        stefan_boltzmann_constant: sigma (W m^-2 K^-4). Defaults to the SI value.

    Returns:
        Net radiated power (W).
    """
    sigma = constant_or_default(stefan_boltzmann_constant,
                                const.stefan_boltzmann_constant,
                                "stefan_boltzmann_constant",
                                area, temperature1, temperature2)
    return emissivity * sigma * area * (temperature1 ** 4 - temperature2 ** 4)


def first_law_thermodynamics(heat_added, work_done):
    """Return the change in internal energy: dU = Q + W.

    Args:
        heat_added: Heat added to the system (J).
        work_done: Work done on the system (J). Negative when the system does
            work on its surroundings.

    Returns:
        Change in internal energy (J).
    """
    return heat_added + work_done


def is_first_law_satisfied(heat_added, work_done, change_in_internal_energy,
                           rel_tol=1e-9):
    """Return True if dU = Q + W holds, within a small relative tolerance.

    Args:
        heat_added: Heat added to the system (J).
        work_done: Work done on the system (J).
        change_in_internal_energy: Stated change in internal energy (J).
        rel_tol: Allowed relative difference, to absorb rounding error.

    Returns:
        True if the energy balance holds.
    """
    expected = first_law_thermodynamics(heat_added, work_done)
    difference = abs(expected - change_in_internal_energy)
    return bool(difference <= rel_tol * max(abs(expected),
                                            abs(change_in_internal_energy)))


def efficiency_carnot(temperature_cold, temperature_hot):
    """Return the maximum efficiency of a heat engine: 1 - Tc / Th.

    Args:
        temperature_cold: Absolute temperature of the cold reservoir (K).
        temperature_hot: Absolute temperature of the hot reservoir (K).

    Returns:
        Efficiency (0 to 1, dimensionless).
    """
    return 1 - temperature_cold / temperature_hot


def efficiency_heat_engine(heat_added, heat_rejected):
    """Return the efficiency of a heat engine: (Qh - Qc) / Qh.

    Args:
        heat_added: Heat taken from the hot reservoir (J).
        heat_rejected: Heat given to the cold reservoir (J).

    Returns:
        Efficiency (0 to 1, dimensionless).
    """
    return (heat_added - heat_rejected) / heat_added


def entropy_change(heat_transfer, temperature):
    """Return the entropy change for heat added reversibly: dS = Q / T.

    Args:
        heat_transfer: Heat added to the system (J).
        temperature: Absolute temperature at which it is added (K).

    Returns:
        Entropy change (J/K).
    """
    return heat_transfer / temperature


def entropy_change_phase(heat_transfer, temperature):
    """Return the entropy change during a phase change: dS = L / T.

    Phase changes happen at constant temperature, so this is the same
    calculation as ``entropy_change``.

    Args:
        heat_transfer: Heat absorbed by the phase change (J).
        temperature: Temperature of the phase change (K).

    Returns:
        Entropy change (J/K).
    """
    return entropy_change(heat_transfer, temperature)


def entropy_change_irreversible(heat_transfer, temperature_reservoir):
    """Return Q / T of the reservoir: the Clausius lower bound on dS.

    For an irreversible process, the entropy change of the system is at least
    this value (dS >= Q / T_reservoir).

    Args:
        heat_transfer: Heat added to the system (J).
        temperature_reservoir: Absolute temperature of the reservoir (K).

    Returns:
        Q / T_reservoir (J/K).
    """
    return heat_transfer / temperature_reservoir


def entropy_generation(entropy_change, heat_transfer, temperature_reservoir):
    """Return the entropy generated by irreversibility: S_gen = dS - Q / T.

    It is zero for a reversible process and positive for an irreversible one.

    Args:
        entropy_change: Entropy change of the system between the two states,
            found along any reversible path (J/K).
        heat_transfer: Heat added to the system (J).
        temperature_reservoir: Absolute temperature of the reservoir (K).

    Returns:
        Entropy generated (J/K).
    """
    return entropy_change - heat_transfer / temperature_reservoir


def work_done_by_ideal_gas(pressure, volume_final, volume_initial):
    """Return the work done by a gas at constant pressure: W = P (Vf - Vi).

    This is work done *by* the gas. In the first law, ``work_done`` means
    work done *on* the system, which has the opposite sign.

    Args:
        pressure: Constant pressure (Pa).
        volume_final: Final volume (m^3).
        volume_initial: Initial volume (m^3).

    Returns:
        Work done by the gas (J).
    """
    return pressure * (volume_final - volume_initial)


def root_mean_square_speed(temperature, molar_mass, gas_constant=None):
    """Return the RMS speed of gas molecules: v = sqrt(3 R T / M).

    Args:
        temperature: Absolute temperature (K).
        molar_mass: Molar mass (kg/mol, so 0.028 for nitrogen, not 28).
        gas_constant: R (J mol^-1 K^-1). Defaults to the SI value.

    Returns:
        RMS speed (m/s).
    """
    R = constant_or_default(gas_constant, const.gas_constant,
                            "gas_constant", temperature, molar_mass)
    return (3 * R * temperature / molar_mass) ** 0.5


def average_kinetic_energy(temperature, boltzmann_constant=None):
    """Return the mean translational kinetic energy per molecule: 3/2 k T.

    Args:
        temperature: Absolute temperature (K).
        boltzmann_constant: k (J/K). Defaults to the SI value.

    Returns:
        Kinetic energy per molecule (J).
    """
    k = constant_or_default(boltzmann_constant, const.boltzmann_constant,
                            "boltzmann_constant", temperature)
    return 1.5 * k * temperature


def average_kinetic_energy_per_mole(temperature, gas_constant=None):
    """Return the mean translational kinetic energy per mole: 3/2 R T.

    It does not depend on the gas, which is why this function has no
    molar-mass argument.

    Args:
        temperature: Absolute temperature (K).
        gas_constant: R (J mol^-1 K^-1). Defaults to the SI value.

    Returns:
        Kinetic energy per mole (J/mol).
    """
    R = constant_or_default(gas_constant, const.gas_constant,
                            "gas_constant", temperature)
    return 1.5 * R * temperature


def speed_of_sound(temperature, molar_mass, gamma, gas_constant=None):
    """Return the speed of sound in an ideal gas: v = sqrt(gamma R T / M).

    Args:
        temperature: Absolute temperature (K).
        molar_mass: Molar mass (kg/mol, so 0.029 for air, not 29).
        gamma: Heat capacity ratio Cp / Cv (dimensionless, 1.4 for air).
        gas_constant: R (J mol^-1 K^-1). Defaults to the SI value.

    Returns:
        Speed of sound (m/s).
    """
    R = constant_or_default(gas_constant, const.gas_constant,
                            "gas_constant", temperature, molar_mass, gamma)
    return (gamma * R * temperature / molar_mass) ** 0.5


def specific_heat_capacity(heat_transfer, mass, temperature_change):
    """Return the specific heat capacity: c = Q / (m dT).

    Args:
        heat_transfer: Heat added (J).
        mass: Mass (kg).
        temperature_change: Change in temperature (K).

    Returns:
        Specific heat capacity (J kg^-1 K^-1).
    """
    return heat_transfer / (mass * temperature_change)


def latent_heat(heat_transfer, mass):
    """Return the specific latent heat of a phase change: L = Q / m.

    Args:
        heat_transfer: Heat absorbed or released by the phase change (J).
        mass: Mass that changed phase (kg).

    Returns:
        Specific latent heat (J/kg).
    """
    return heat_transfer / mass


# Old names from earlier versions, kept so existing code keeps working.
ideal_gas_law = number_of_molecules      # returns molecules; use amount_of_gas for moles
entropy_change_adiabatic = entropy_generation   # misleading name; it returns entropy generated
