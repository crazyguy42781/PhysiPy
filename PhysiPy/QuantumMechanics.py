# SPDX-License-Identifier: MIT
"""Quantum mechanics: uncertainty, radiation laws, distributions, spectra.

Plain numbers must use SI units (named in each docstring). Quantities from a
unit library such as Pint or physipy can be passed instead.

Formulas that need h, k, c and so on default to the SI values in
``constants.py`` for plain numbers. If your inputs have units, pass the
constant with units too, otherwise a TypeError is raised.

Functions that test an equality (``follows_einstein_light_quanta`` and
friends) compare to a relative tolerance ``rel_tol`` instead of using ``==``,
because floating point results are almost never exactly equal.
"""
import math

from . import constants as const
from . import Subatomic
from ._units import constant_or_default, is_close


def _check_positive(value, name):
    if not value > value * 0:
        raise ValueError(f"{name} must be positive.")


# --- Uncertainty ------------------------------------------------------------

def uncertainty_principle(position_uncertainty, momentum_uncertainty,
                          reduced_plancks_constant=None):
    """Return True if dx dp >= hbar / 2 (the same as h / 4 pi).

    Args:
        position_uncertainty: dx (m).
        momentum_uncertainty: dp (kg m/s).
        reduced_plancks_constant: hbar (J s). Defaults to the SI value.

    Returns:
        True if the values are allowed by the uncertainty principle.
    """
    hbar = constant_or_default(reduced_plancks_constant,
                               const.reduced_plancks_constant,
                               "reduced_plancks_constant",
                               position_uncertainty, momentum_uncertainty)
    return position_uncertainty * momentum_uncertainty >= hbar / 2


# The old version of this check compared against h / 2, which is 2 pi times too
# large. It now gives the same answer as ``uncertainty_principle``.
satisfies_heisenberg_uncertainty_position_momentum = uncertainty_principle


def heisenberg_uncertainty_energy_lifetime(energy_uncertainty, lifetime,
                                           reduced_plancks_constant=None):
    """Return True if dE dt >= hbar / 2 (the same as h / 4 pi).

    Args:
        energy_uncertainty: dE (J).
        lifetime: dt (s).
        reduced_plancks_constant: hbar (J s). Defaults to the SI value.

    Returns:
        True if the values are allowed by the uncertainty principle.
    """
    hbar = constant_or_default(reduced_plancks_constant,
                               const.reduced_plancks_constant,
                               "reduced_plancks_constant",
                               energy_uncertainty, lifetime)
    return energy_uncertainty * lifetime >= hbar / 2


# --- Wave functions ---------------------------------------------------------

def satisfy_schrodingers_equation(hamiltonian_operator, wave_function, energy,
                                  rel_tol=1e-9):
    """Return True if H psi = E psi, with H acting as a plain multiplier.

    Args:
        hamiltonian_operator: H, as a number that multiplies psi.
        wave_function: psi.
        energy: E (J).
        rel_tol: Relative tolerance for the comparison.

    Returns:
        True if both sides agree within the tolerance.
    """
    return is_close(hamiltonian_operator * wave_function,
                    energy * wave_function, rel_tol)


def probability_density(wave_function):
    """Return the probability density: |psi|^2.

    Args:
        wave_function: psi, real or complex.

    Returns:
        |psi|^2 (1/m for a 1D wave function).
    """
    return abs(wave_function) ** 2


def tunneling_probability(particle_mass, energy_barrier, particle_energy,
                          barrier_width, reduced_plancks_constant=None):
    """Return the tunnelling probability through a barrier.

    T ~ exp(-2 kappa L) with kappa = sqrt(2 m (V0 - E)) / hbar. This is the
    usual thick-barrier approximation, for E < V0. (The old formula had no
    barrier width and used E - V0.)

    Args:
        particle_mass: Mass (kg).
        energy_barrier: Barrier height V0 (J).
        particle_energy: Particle energy E (J). Must be below the barrier.
        barrier_width: Barrier width L (m).
        reduced_plancks_constant: hbar (J s). Defaults to the SI value.

    Returns:
        Probability between 0 and 1.

    Raises:
        ValueError: If the particle energy is not below the barrier.
    """
    if particle_energy >= energy_barrier:
        raise ValueError("particle_energy must be below energy_barrier.")
    hbar = constant_or_default(reduced_plancks_constant,
                               const.reduced_plancks_constant,
                               "reduced_plancks_constant", particle_mass,
                               energy_barrier, particle_energy, barrier_width)
    kappa = (2 * particle_mass * (energy_barrier - particle_energy)) ** 0.5 / hbar
    return math.exp(-2 * kappa * barrier_width)


# --- Radiation --------------------------------------------------------------

def black_body_radiation_intensity(frequency, temperature, plancks_constant=None,
                                   speed_of_light=None, boltzmann_constant=None):
    """Return Planck's law, spectral radiance per unit frequency.

    B(f, T) = 2 h f^3 / (c^2 (exp(h f / k T) - 1))

    Args:
        frequency: Frequency (Hz).
        temperature: Temperature (K). Must be positive.
        plancks_constant: h (J s). Defaults to the SI value.
        speed_of_light: c (m/s). Defaults to the SI value.
        boltzmann_constant: k (J/K). Defaults to the SI value.

    Returns:
        Radiance (W sr^-1 m^-2 Hz^-1).
    """
    _check_positive(temperature, "temperature")
    h = constant_or_default(plancks_constant, const.plancks_constant,
                            "plancks_constant", frequency, temperature)
    c = constant_or_default(speed_of_light, const.speed_of_light,
                            "speed_of_light", frequency, temperature)
    k = constant_or_default(boltzmann_constant, const.boltzmann_constant,
                            "boltzmann_constant", frequency, temperature)
    return 2 * h * frequency ** 3 / (c ** 2 * math.expm1(h * frequency / (k * temperature)))


plank_law_intensity = black_body_radiation_intensity


def black_body_radiation_power(temperature, stefan_boltzmann_constant=None):
    """Return the power radiated per area by a black body: P / A = sigma T^4.

    Args:
        temperature: Temperature (K).
        stefan_boltzmann_constant: sigma (W m^-2 K^-4). Defaults to the SI value.

    Returns:
        Power per area (W/m^2).
    """
    sigma = constant_or_default(stefan_boltzmann_constant,
                                const.stefan_boltzmann_constant,
                                "stefan_boltzmann_constant", temperature)
    return sigma * temperature ** 4


# The old ``plank_law_power`` was missing a factor of pi^4 and gave a value
# far too small. It is now the same Stefan-Boltzmann result.
plank_law_power = black_body_radiation_power


def plank_distribution_radiation(energy, temperature, plancks_constant=None,
                                 speed_of_light=None, boltzmann_constant=None):
    """Return Planck's law per unit photon energy.

    B(E, T) = 2 E^3 / (h^3 c^2 (exp(E / k T) - 1))

    (The old version mixed the frequency and energy forms.)

    Args:
        energy: Photon energy (J). Must be positive.
        temperature: Temperature (K). Must be positive.
        plancks_constant: h (J s). Defaults to the SI value.
        speed_of_light: c (m/s). Defaults to the SI value.
        boltzmann_constant: k (J/K). Defaults to the SI value.

    Returns:
        Radiance (W sr^-1 m^-2 J^-1).
    """
    _check_positive(energy, "energy")
    _check_positive(temperature, "temperature")
    h = constant_or_default(plancks_constant, const.plancks_constant,
                            "plancks_constant", energy, temperature)
    c = constant_or_default(speed_of_light, const.speed_of_light,
                            "speed_of_light", energy, temperature)
    k = constant_or_default(boltzmann_constant, const.boltzmann_constant,
                            "boltzmann_constant", energy, temperature)
    return 2 * energy ** 3 / (h ** 3 * c ** 2 * math.expm1(energy / (k * temperature)))


def plank_distribution(energy, temperature, plancks_constant=None,
                       speed_of_light=None, boltzmann_constant=None):
    """Return the photon radiance per unit photon energy.

    N(E, T) = 2 E^2 / (h^3 c^2 (exp(E / k T) - 1))

    Args:
        energy: Photon energy (J). Must be positive.
        temperature: Temperature (K). Must be positive.
        plancks_constant: h (J s). Defaults to the SI value.
        speed_of_light: c (m/s). Defaults to the SI value.
        boltzmann_constant: k (J/K). Defaults to the SI value.

    Returns:
        Photons per second per m^2 per steradian per joule.
    """
    _check_positive(energy, "energy")
    _check_positive(temperature, "temperature")
    h = constant_or_default(plancks_constant, const.plancks_constant,
                            "plancks_constant", energy, temperature)
    c = constant_or_default(speed_of_light, const.speed_of_light,
                            "speed_of_light", energy, temperature)
    k = constant_or_default(boltzmann_constant, const.boltzmann_constant,
                            "boltzmann_constant", energy, temperature)
    return 2 * energy ** 2 / (h ** 3 * c ** 2 * math.expm1(energy / (k * temperature)))


# --- Statistics -------------------------------------------------------------

def fermi_dirac_distribution(energy, fermi_level, temperature,
                             boltzmann_constant=None):
    """Return the Fermi-Dirac occupation: f = 1 / (exp((E - E_F) / k T) + 1).

    Args:
        energy: State energy (J).
        fermi_level: Fermi level / chemical potential (J).
        temperature: Temperature (K). Must be positive.
        boltzmann_constant: k (J/K). Defaults to the SI value.

    Returns:
        Occupation probability between 0 and 1.
    """
    _check_positive(temperature, "temperature")
    k = constant_or_default(boltzmann_constant, const.boltzmann_constant,
                            "boltzmann_constant", energy, fermi_level,
                            temperature)
    try:
        return 1 / (math.exp((energy - fermi_level) / (k * temperature)) + 1)
    except OverflowError:
        return 0.0


def bose_einstein_distribution(energy, chemical_potential, temperature,
                               boltzmann_constant=None):
    """Return the Bose-Einstein occupation: n = 1 / (exp((E - mu) / k T) - 1).

    Args:
        energy: State energy (J). Must be above the chemical potential.
        chemical_potential: mu (J).
        temperature: Temperature (K). Must be positive.
        boltzmann_constant: k (J/K). Defaults to the SI value.

    Returns:
        Mean occupation number.
    """
    _check_positive(temperature, "temperature")
    if energy <= chemical_potential:
        raise ValueError("energy must be above the chemical potential.")
    k = constant_or_default(boltzmann_constant, const.boltzmann_constant,
                            "boltzmann_constant", energy, chemical_potential,
                            temperature)
    try:
        return 1 / math.expm1((energy - chemical_potential) / (k * temperature))
    except OverflowError:
        return 0.0


# --- Wave-particle duality and light quanta ---------------------------------

def exhibits_wave_particle_duality(wavelength, momentum, plancks_constant=None,
                                   rel_tol=1e-9):
    """Return True if wavelength * momentum equals h (de Broglie relation).

    Args:
        wavelength: Wavelength (m).
        momentum: Momentum (kg m/s).
        plancks_constant: h (J s). Defaults to the SI value.
        rel_tol: Relative tolerance for the comparison.

    Returns:
        True if the relation holds within the tolerance.
    """
    h = constant_or_default(plancks_constant, const.plancks_constant,
                            "plancks_constant", wavelength, momentum)
    return is_close(wavelength * momentum, h, rel_tol)


def de_broglie_wavelength_photon(frequency, speed_of_light=None):
    """Return the wavelength of light: lambda = c / f.

    Args:
        frequency: Frequency (Hz). Must not be zero.
        speed_of_light: c (m/s). Defaults to the SI value.

    Returns:
        Wavelength (m).
    """
    c = constant_or_default(speed_of_light, const.speed_of_light,
                            "speed_of_light", frequency)
    return c / frequency


def de_broglie_wavelength_particle(momentum, plancks_constant=None):
    """Return the de Broglie wavelength of a particle: lambda = h / p.

    Args:
        momentum: Momentum (kg m/s). Must not be zero.
        plancks_constant: h (J s). Defaults to the SI value.

    Returns:
        Wavelength (m).
    """
    return Subatomic.de_broglie_wavelength(momentum, plancks_constant)


def follows_einstein_light_quanta(energy, frequency, plancks_constant=None,
                                  rel_tol=1e-9):
    """Return True if E = h f.

    Args:
        energy: Photon energy (J).
        frequency: Frequency (Hz).
        plancks_constant: h (J s). Defaults to the SI value.
        rel_tol: Relative tolerance for the comparison.

    Returns:
        True if the relation holds within the tolerance.
    """
    h = constant_or_default(plancks_constant, const.plancks_constant,
                            "plancks_constant", energy, frequency)
    return is_close(energy, h * frequency, rel_tol)


def einstein_light_intensity(number_of_quanta, time):
    """Return the rate of light quanta arriving: N / t.

    (Despite the name this is a photon rate, not an energy intensity.)

    Args:
        number_of_quanta: Number of photons.
        time: Time (s). Must not be zero.

    Returns:
        Photons per second.
    """
    return number_of_quanta / time


# --- Atoms ------------------------------------------------------------------

def atomic_orbital_radius(principal_quantum_number, atomic_number=1):
    """Return the Bohr orbit radius: r = n^2 a0 / Z.

    (The old formula used h instead of hbar and 4 pi k instead of 4 pi eps0.)

    Args:
        principal_quantum_number: n = 1, 2, 3, ...
        atomic_number: Nuclear charge Z of a hydrogen-like atom. Default 1.

    Returns:
        Radius (m).
    """
    return Subatomic.bohr_radius(atomic_number, principal_quantum_number)


def fine_structure_constant():
    """Return alpha = k e^2 / (hbar c), about 1/137.

    (The old formula used h instead of hbar and was 2 pi too small.)

    Returns:
        The dimensionless fine-structure constant, from the SI constants.
    """
    return (const.Coulombs_constant * const.elementary_charge ** 2
            / (const.reduced_plancks_constant * const.speed_of_light))


def atomic_spectra(principal_quantum_number_initial,
                   principal_quantum_number_final, atomic_number=1,
                   rydberg_constant=None):
    """Return the Rydberg formula: 1 / lambda = R Z^2 (1/nf^2 - 1/ni^2).

    Positive when the electron drops to a lower level (emission).

    Args:
        principal_quantum_number_initial: Starting level ni.
        principal_quantum_number_final: Ending level nf.
        atomic_number: Z of a hydrogen-like atom. Default 1.
        rydberg_constant: R (1/m). Defaults to the SI value.

    Returns:
        Wavenumber 1 / lambda (1/m).
    """
    r = const.rydberg_constant if rydberg_constant is None else rydberg_constant
    return r * atomic_number ** 2 * (1 / principal_quantum_number_final ** 2
                                     - 1 / principal_quantum_number_initial ** 2)


def has_absorption_spectrum(frequency_absorbed, frequency_emitted, velocity,
                            speed_of_light=None, rel_tol=1e-9):
    """Return True if (f_abs - f_em) / f_em = v / c (Doppler shift check).

    Args:
        frequency_absorbed: Observed absorption frequency (Hz).
        frequency_emitted: Reference frequency (Hz). Must not be zero.
        velocity: Relative speed (m/s).
        speed_of_light: c (m/s). Defaults to the SI value.
        rel_tol: Relative tolerance for the comparison.

    Returns:
        True if the shift matches within the tolerance.
    """
    c = constant_or_default(speed_of_light, const.speed_of_light,
                            "speed_of_light", frequency_absorbed,
                            frequency_emitted, velocity)
    return is_close((frequency_absorbed - frequency_emitted) / frequency_emitted,
                    velocity / c, rel_tol)


def has_emission_spectrum(frequency_absorbed, frequency_emitted, velocity,
                          speed_of_light=None, rel_tol=1e-9):
    """Return True if (f_abs - f_em) / f_abs = v / c (Doppler shift check).

    Args:
        frequency_absorbed: Observed frequency (Hz). Must not be zero.
        frequency_emitted: Reference frequency (Hz).
        velocity: Relative speed (m/s).
        speed_of_light: c (m/s). Defaults to the SI value.
        rel_tol: Relative tolerance for the comparison.

    Returns:
        True if the shift matches within the tolerance.
    """
    c = constant_or_default(speed_of_light, const.speed_of_light,
                            "speed_of_light", frequency_absorbed,
                            frequency_emitted, velocity)
    return is_close((frequency_absorbed - frequency_emitted) / frequency_absorbed,
                    velocity / c, rel_tol)


# --- Magnetic moments -------------------------------------------------------

def electron_spin_magnetic_moment(spin_projection=0.5, g_factor=None,
                                  bohr_magneton=None):
    """Return the size of the electron spin magnetic moment: mu = g m_s mu_B.

    (This replaces ``electron_smath_pin_magnetic_moment``, a typo of
    "spin" with a formula that was not a magnetic moment.)

    Args:
        spin_projection: m_s, +0.5 or -0.5. Default 0.5.
        g_factor: Electron g factor. Defaults to 2.00231930436092.
        bohr_magneton: mu_B (J/T). Defaults to the SI value.

    Returns:
        Magnetic moment along the field (J/T), about 9.28e-24 for m_s = 0.5.
    """
    g = const.electron_g_factor if g_factor is None else g_factor
    mu_b = const.bohr_magneton if bohr_magneton is None else bohr_magneton
    return g * spin_projection * mu_b


def electron_g_factor(g_factor, bohr_magneton=None):
    """Return a magnetic moment: g * mu_B.

    Args:
        g_factor: g factor.
        bohr_magneton: mu_B (J/T). Defaults to the SI value.

    Returns:
        Magnetic moment (J/T).
    """
    mu_b = const.bohr_magneton if bohr_magneton is None else bohr_magneton
    return g_factor * mu_b


def atomic_nucleus_g_factor(g_factor, nuclear_magneton=None):
    """Return a nuclear magnetic moment: g * mu_N.

    Args:
        g_factor: Nuclear g factor.
        nuclear_magneton: mu_N (J/T). Defaults to the SI value.

    Returns:
        Magnetic moment (J/T).
    """
    mu_n = const.nuclear_magneton if nuclear_magneton is None else nuclear_magneton
    return g_factor * mu_n


# --- Nuclear decay ----------------------------------------------------------

def nuclear_decay_constant(half_life):
    """Return the decay constant: lambda = ln(2) / t_half.

    Args:
        half_life: Half-life (s). Must not be zero.

    Returns:
        Decay constant (1/s).
    """
    return math.log(2) / half_life


nuclear_decay = Subatomic.radioactive_decay