# SPDX-License-Identifier: MIT
"""Physical and mathematical constants.

Every value is a plain number in SI units (the unit is in the comment on each
line). To use one with a unit library, attach the unit yourself, for example
``const.G * u.m**3 / (u.kg * u.s**2)`` with Pint.

Comment format:  name = value  # symbol, unit, status

Status is one of:
    exact     defined exactly by the 2019 SI redefinition
    derived   computed from exact constants
    CODATA    measured value, CODATA 2022 recommended (has an uncertainty)
    standard  a conventional value, not measured
"""
import math

# ---------------------------------------------------------------------------
# Exact SI constants
# ---------------------------------------------------------------------------
speed_of_light = 299_792_458                 # c, m/s, exact
plancks_constant = 6.62607015e-34            # h, J s, exact
elementary_charge = 1.602176634e-19          # e, C, exact
boltzmann_constant = 1.380649e-23            # k_B, J/K, exact
avogadros_number = 6.02214076e23             # N_A, 1/mol, exact

# ---------------------------------------------------------------------------
# Derived from the exact constants
# ---------------------------------------------------------------------------
reduced_plancks_constant = plancks_constant / (2 * math.pi)       # hbar, J s, derived
gas_constant = boltzmann_constant * avogadros_number              # R, J/(mol K), derived
faraday_constant = elementary_charge * avogadros_number           # F, C/mol, derived
stefan_boltzmann_constant = (                                     # sigma, W/(m^2 K^4), derived
    2 * math.pi ** 5 * boltzmann_constant ** 4
    / (15 * plancks_constant ** 3 * speed_of_light ** 2))
vonklitzing_constant = plancks_constant / elementary_charge ** 2  # R_K, ohm, derived
magnetic_flux_quantum = plancks_constant / (2 * elementary_charge)  # Phi_0 = h/2e, Wb, derived

# ---------------------------------------------------------------------------
# Measured constants (CODATA 2022)
# ---------------------------------------------------------------------------
G = 6.67430e-11                              # gravitational constant, m^3/(kg s^2), CODATA
electron_mass = 9.1093837139e-31             # m_e, kg, CODATA
proton_mass = 1.67262192595e-27              # m_p, kg, CODATA
neutron_mass = 1.67492750056e-27             # m_n, kg, CODATA
epsilon0 = 8.8541878188e-12                  # vacuum permittivity, F/m, CODATA
mu0 = 1.25663706127e-6                       # vacuum permeability, N/A^2, CODATA
finestructure_constant = 7.2973525643e-3     # alpha, dimensionless, CODATA
bohr_radius = 5.29177210544e-11              # a_0, m, CODATA (was 0.0529, in nm)
compton_wavelength = 2.42631023538e-12       # h/(m_e c), m, CODATA
rydberg_constant = 10973731.568157           # R_inf, 1/m, CODATA
bohr_magneton = 9.2740100657e-24             # mu_B, J/T, CODATA
nuclear_magneton = 5.0507837393e-27          # mu_N, J/T, CODATA
electron_g_factor = 2.00231930436092         # g_e, dimensionless, CODATA (magnitude; the measured value is negative)
thomson_crosssection = 6.6524587051e-29      # m^2, CODATA
plank_length = 1.616255e-35                  # sqrt(hbar G / c^3), m, CODATA (old spelling kept)
planck_length = plank_length                 # same value, correct spelling

Coulombs_constant = 1 / (4 * math.pi * epsilon0)  # k_e, N m^2/C^2, derived

# ---------------------------------------------------------------------------
# Conventional and Earth values
# ---------------------------------------------------------------------------
g = 9.80665                                  # standard gravity, m/s^2, standard (was 9.8)
earth_radius = 6.371e6                       # mean radius, m, approximate
speed_of_sound_air = 343                     # dry air at 20 C, m/s, approximate
speed_of_sound = speed_of_sound_air          # old name, same value, m/s (was 330)

# ---------------------------------------------------------------------------
# Mathematical constants
# ---------------------------------------------------------------------------
pi = math.pi                                 # ratio of circumference to diameter
pi_squared = pi ** 2  # square of the constant above, dimensionless
e = math.e                                   # Euler's number, base of natural log
golden_ratio = (1 + math.sqrt(5)) / 2        # phi, root of x^2 = x + 1
golden_ratio_squared = golden_ratio ** 2  # square of the constant above, dimensionless
silver_ratio = 1 + math.sqrt(2)              # root of x^2 = 2x + 1 (was half this)
silver_ratio_squared = silver_ratio ** 2  # square of the constant above, dimensionless
bronze_ratio = (3 + math.sqrt(13)) / 2       # root of x^2 = 3x + 1 (was the golden ratio)
bronze_ratio_squared = bronze_ratio ** 2  # square of the constant above, dimensionless
plastic_constant = 1.324717957244746         # real root of x^3 = x + 1
plastic_constant_squared = plastic_constant ** 2  # square of the constant above, dimensionless
euler_mascheroni_constant = 0.5772156649015329   # gamma, limit of H_n - ln n
euler_mascheroni_squared = euler_mascheroni_constant ** 2  # square of the constant above, dimensionless
apery_constant = 1.2020569031595942          # zeta(3)
catalan_constant = 0.915965594177219         # G, alternating sum of 1/(2k+1)^2
khinchin_constant = 2.6854520010653064       # geometric mean of continued-fraction terms
khinchin_constant_squared = khinchin_constant ** 2  # square of the constant above, dimensionless
glaisher_constant = 1.2824271291006226       # A, hyperfactorial asymptotics
omega_constant = 0.5671432904097838          # W(1), solution of x e^x = 1
feigenbaum_constant_delta = 4.669201609102990   # period-doubling convergence rate
feigenbaum_constant_alpha = 2.502907875095893   # period-doubling scaling factor
twin_prime_constant = 0.6601618158468696     # C_2
meissel_mertens_constant = 0.2614972128476428   # M, prime reciprocal sum constant