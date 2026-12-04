import math

import pytest

from PhysiPy import QuantumMechanics as qm
from PhysiPy import Subatomic
from PhysiPy import constants as const

hbar = const.reduced_plancks_constant


def test_uncertainty_principle_uses_hbar_over_two():
    assert qm.uncertainty_principle(1e-10, hbar / 1e-10 * 0.5001) is True
    assert qm.uncertainty_principle(1e-10, hbar / 1e-10 * 0.4999) is False
    assert qm.uncertainty_principle(1e-10, hbar / 1e-10 * 2) is True
    assert qm.uncertainty_principle(1e-10, hbar / 1e-10 / 10) is False
    # The old position/momentum check used h/2, which is 2 pi too strict.
    just_allowed = hbar * 0.6 / 1e-10
    assert qm.satisfies_heisenberg_uncertainty_position_momentum(1e-10, just_allowed)
    assert qm.heisenberg_uncertainty_energy_lifetime(1e-20, 1) is True
    assert qm.heisenberg_uncertainty_energy_lifetime(1e-40, 1e-3) is False


def test_schrodinger_and_probability_density():
    assert qm.satisfy_schrodingers_equation(3.0, 0.5, 3.0) is True
    assert qm.satisfy_schrodingers_equation(3.0, 0.5, 3.1) is False
    assert qm.probability_density(3 + 4j) == pytest.approx(25)
    assert qm.probability_density(0.5) == pytest.approx(0.25)


def test_tunneling_probability():
    me = const.electron_mass
    ev = const.elementary_charge
    p = qm.tunneling_probability(me, 2 * ev, 1 * ev, 1e-9)
    assert p == pytest.approx(3.5487e-5, rel=1e-4)
    thinner = qm.tunneling_probability(me, 2 * ev, 1 * ev, 0.5e-9)
    assert thinner > p
    assert qm.tunneling_probability(me, 2 * ev, 1 * ev, 0) == pytest.approx(1)
    with pytest.raises(ValueError):
        qm.tunneling_probability(me, 1 * ev, 2 * ev, 1e-9)


def test_planck_law_and_stefan_boltzmann():
    # Solar surface temperature: sigma T^4 and the integral of Planck's law agree.
    t = 5778
    power = qm.black_body_radiation_power(t)
    assert power == pytest.approx(6.3201e7, rel=1e-4)
    assert qm.plank_law_power is qm.black_body_radiation_power
    assert qm.plank_law_intensity is qm.black_body_radiation_intensity

    # Numerically integrate B(f) over all frequencies; total flux is pi * integral.
    df = 1e11
    total = sum(qm.black_body_radiation_intensity(i * df, t) * df
                for i in range(1, 20000))
    assert math.pi * total == pytest.approx(power, rel=2e-3)


def test_planck_forms_per_energy_are_consistent():
    t, e = 3000, 1.0 * const.elementary_charge
    radiance = qm.plank_distribution_radiation(e, t)
    photons = qm.plank_distribution(e, t)
    # radiance per energy = photons per energy * energy
    assert radiance == pytest.approx(photons * e, rel=1e-9)
    # B_E dE = B_f df with E = h f
    f = e / const.plancks_constant
    assert radiance * const.plancks_constant == pytest.approx(
        qm.black_body_radiation_intensity(f, t), rel=1e-9)


@pytest.mark.parametrize("temperature", [0, -5])
def test_non_positive_temperature_is_an_error(temperature):
    with pytest.raises(ValueError):
        qm.black_body_radiation_intensity(1e14, temperature)
    with pytest.raises(ValueError):
        qm.fermi_dirac_distribution(1, 1, temperature)


def test_fermi_dirac_and_bose_einstein():
    k, t = const.boltzmann_constant, 300
    assert qm.fermi_dirac_distribution(1.0, 1.0, t) == pytest.approx(0.5)
    assert qm.fermi_dirac_distribution(0.0, 1.0, 1) == pytest.approx(1)
    assert qm.fermi_dirac_distribution(1e5 * k * t, 0.0, t) == 0.0  # overflow guarded
    assert qm.bose_einstein_distribution(2 * k * t, 0, t) == pytest.approx(
        1 / (math.e ** 2 - 1))
    with pytest.raises(ValueError):
        qm.bose_einstein_distribution(0, 0, t)


def test_duality_and_light_quanta_use_tolerance():
    h = const.plancks_constant
    assert qm.exhibits_wave_particle_duality(2e-9, h / 2e-9) is True
    assert qm.exhibits_wave_particle_duality(2e-9, 1.1 * h / 2e-9) is False
    f = 5e14
    assert qm.follows_einstein_light_quanta(0.1 * h * f * 10, f) is True
    assert qm.follows_einstein_light_quanta(h * f * 1.01, f) is False
    assert qm.de_broglie_wavelength_photon(5e14) == pytest.approx(5.9958e-7, rel=1e-4)
    assert qm.de_broglie_wavelength_particle(1e-24) == Subatomic.de_broglie_wavelength(1e-24)
    assert qm.einstein_light_intensity(1e6, 2) == pytest.approx(5e5)


def test_atom_formulas():
    assert qm.fine_structure_constant() == pytest.approx(const.finestructure_constant, rel=1e-8)
    assert qm.fine_structure_constant() == pytest.approx(1 / 137.036, rel=1e-5)
    assert qm.atomic_orbital_radius(1) == pytest.approx(const.bohr_radius)
    assert qm.atomic_orbital_radius(2, atomic_number=2) == pytest.approx(2 * const.bohr_radius)
    # Hydrogen Balmer alpha: 656.3 nm
    assert 1 / qm.atomic_spectra(3, 2) == pytest.approx(6.5611e-7, rel=1e-4)
    assert qm.atomic_spectra(2, 3) < 0  # absorption has the opposite sign


def test_doppler_checks():
    c = const.speed_of_light
    assert qm.has_absorption_spectrum(1.0001e15, 1e15, 1e-4 * c) is True
    assert qm.has_absorption_spectrum(1.01e15, 1e15, 1e-4 * c) is False
    assert qm.has_emission_spectrum(1.0001e15, 1e15, 1e-4 * c) is False
    assert qm.has_emission_spectrum(1.0001e15, 1e15, (0.0001 / 1.0001) * c) is True


def test_magnetic_moments():
    assert qm.electron_spin_magnetic_moment() == pytest.approx(9.2848e-24, rel=1e-4)
    assert qm.electron_spin_magnetic_moment(-0.5) == pytest.approx(-9.2848e-24, rel=1e-4)
    assert qm.electron_g_factor(2, const.bohr_magneton) == pytest.approx(2 * const.bohr_magneton)
    assert qm.atomic_nucleus_g_factor(5.585) == pytest.approx(5.585 * const.nuclear_magneton)
    assert not hasattr(qm, "electron_smath_pin_magnetic_moment")


def test_decay():
    lam = qm.nuclear_decay_constant(10)
    assert lam == pytest.approx(math.log(2) / 10)
    assert qm.nuclear_decay(80, lam, 30) == pytest.approx(10)


def test_new_constants_match_references():
    assert const.rydberg_constant == pytest.approx(1.0973731568157e7, rel=1e-12)
    assert const.bohr_magneton == pytest.approx(
        const.elementary_charge * const.reduced_plancks_constant
        / (2 * const.electron_mass), rel=1e-9)
    assert const.electron_g_factor == pytest.approx(2.00231930436092)


def test_pint_quantities():
    pint = pytest.importorskip("pint")
    u = pint.UnitRegistry()
    hb = hbar * u.J * u.s
    k = const.boltzmann_constant * u.J / u.K

    assert qm.uncertainty_principle(1 * u.angstrom, 1e-24 * u.kg * u.m / u.s,
                                    reduced_plancks_constant=hb) is True
    p = qm.tunneling_probability(
        const.electron_mass * u.kg, 2 * u.eV, 1 * u.eV, 1 * u.nm,
        reduced_plancks_constant=hb)
    assert float(p) == pytest.approx(3.5487e-5, rel=1e-4)
    f = qm.fermi_dirac_distribution(1 * u.eV, 1 * u.eV, 300 * u.K, boltzmann_constant=k)
    assert float(f) == pytest.approx(0.5)
    sigma = const.stefan_boltzmann_constant * u.W / (u.m ** 2 * u.K ** 4)
    assert qm.black_body_radiation_power(5778 * u.K, stefan_boltzmann_constant=sigma).to(
        u.W / u.m ** 2).magnitude == pytest.approx(6.3201e7, rel=1e-4)
    assert qm.nuclear_decay_constant(10 * u.s).to(1 / u.s).magnitude == pytest.approx(
        math.log(2) / 10)
    for call, name in [
        (lambda: qm.fermi_dirac_distribution(1 * u.eV, 1 * u.eV, 300 * u.K), "boltzmann_constant"),
        (lambda: qm.black_body_radiation_power(300 * u.K), "stefan_boltzmann_constant"),
        (lambda: qm.uncertainty_principle(1 * u.nm, 1 * u.kg * u.m / u.s), "reduced_plancks_constant"),
    ]:
        with pytest.raises(TypeError, match=name):
            call()


def test_physipy_quantities():
    physipy = pytest.importorskip("physipy")
    K, J, s, m, kg = physipy.units["K"], physipy.units["J"], physipy.s, physipy.m, physipy.kg
    k = const.boltzmann_constant * J / K

    f = qm.fermi_dirac_distribution(1.6e-19 * J, 1.6e-19 * J, 300 * K, boltzmann_constant=k)
    assert float(f) == pytest.approx(0.5)
    assert qm.nuclear_decay_constant(10 * s).dimension == (1 / s).dimension
    with pytest.raises(TypeError, match="boltzmann_constant"):
        qm.fermi_dirac_distribution(1.6e-19 * J, 1.6e-19 * J, 300 * K)