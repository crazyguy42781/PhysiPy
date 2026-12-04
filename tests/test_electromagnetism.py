import math

import pytest

from PhysiPy import Electromagnetism as em
from PhysiPy import Electrostatics, Subatomic
from PhysiPy import constants as const


def test_fields_and_energy():
    assert em.electric_field(12, 0.04) == pytest.approx(300)
    assert em.electric_potential_energy(2e-6, 100) == pytest.approx(2e-4)
    assert em.electric_flux_density(2e-6, 0.5) == pytest.approx(4e-6)
    assert em.number_of_ions(3.204e-19) == pytest.approx(2, rel=1e-3)


def test_shared_formulas_point_at_one_version():
    assert em.coulombs_law is Electrostatics.electric_force
    assert em.coulomb_law is em.coulombs_law
    assert em.hall_voltage is Electrostatics.hall_voltage
    assert em.decay_law is Subatomic.radioactive_decay
    assert em.nuclear_binding_energy is Subatomic.mass_energy_equivalence
    assert em.resistivity(2, 1e-6, 4) == pytest.approx(5e-7)


def test_magnetism_round_trips():
    b = em.magnetic_field_strength(0.6, 0.3, 4)
    assert b == pytest.approx(0.5)
    assert em.magnetic_force(b, 0.3, 4) == pytest.approx(0.6)
    flux = em.magnetic_flux(b, 0.02)
    assert flux == pytest.approx(0.01)
    assert em.magnetic_flux_density(flux, 0.02) == pytest.approx(b)


def test_solenoid_and_wire():
    assert em.magnetic_field_inside_a_solenoid(1000, 2, 0.5) == pytest.approx(5.0265e-3, rel=1e-4)
    assert em.magnetic_field_around_a_wire(10, 0.05) == pytest.approx(4e-5, rel=1e-6)


def test_induction():
    assert em.induced_emf(0.02, 0.1) == pytest.approx(-0.2)
    assert em.induced_emf(0.02, 0.1, number_of_turns=50) == pytest.approx(-10)
    assert em.faradays_law(10, 0.1, 50) == pytest.approx(0.02)
    assert em.self_induced_emf(0.5, 4) == pytest.approx(2)
    assert em.self_inductance is em.self_induced_emf
    assert em.mutual_inductance(2, 4) == pytest.approx(0.5)


def test_flux_quantum_is_h_over_2e():
    assert em.number_of_flux_quanta(const.magnetic_flux_quantum) == pytest.approx(1)
    assert const.magnetic_flux_quantum == pytest.approx(2.067833848e-15, rel=1e-8)


def test_snells_law_and_critical_angle():
    assert em.snells_law(1, 30, 1.5) == pytest.approx(19.4712, rel=1e-5)
    assert em.snells_law(1.5, 0, 1) == pytest.approx(0)
    assert em.critical_angle(1.5, 1) == pytest.approx(41.8103, rel=1e-5)
    with pytest.raises(ValueError):
        em.snells_law(1.5, 60, 1)
    with pytest.raises(ValueError):
        em.critical_angle(1, 1.5)


def test_bohr_and_compton():
    assert em.bohr_orbit_radius(1) == pytest.approx(const.bohr_radius)
    assert em.bohr_orbit_radius(3) == pytest.approx(9 * const.bohr_radius)
    assert em.compton_wavelength_change(90) == pytest.approx(const.compton_wavelength)
    assert em.compton_wavelength_change(0) == pytest.approx(0)
    assert em.compton_wavelength_change(180) == pytest.approx(2 * const.compton_wavelength)
    assert em.compton_scattered_wavelength(1e-10, 90) == \
        pytest.approx(1e-10 + const.compton_wavelength)


def test_de_broglie():
    assert em.de_broglie_wavelength(1e-24) == pytest.approx(6.62607e-10, rel=1e-6)
    assert em.de_broglie_wavelength_matter_wave(1e-3, 1e-3) == \
        pytest.approx(const.plancks_constant / 1e-6)


def test_photoelectric_effect():
    h = const.plancks_constant
    f = 1.2e15
    ke = 2 * const.elementary_charge
    phi = em.photoelectric_effect_work_function(f, ke)
    assert phi == pytest.approx(h * f - ke)
    v = em.photoelectric_effect_max_velocity(2)
    assert 0.5 * const.electron_mass * v ** 2 == pytest.approx(ke)
    assert em.fermi_energy(5) == pytest.approx(5 * const.elementary_charge)


def test_decay_constant_from_measurements():
    lam = em.decay_constant_from_quantities(100, 25, 10)
    assert lam == pytest.approx(math.log(4) / 10)
    assert em.decay_law(100, lam, 10) == pytest.approx(25)
    assert em.half_life(lam) == pytest.approx(5)


def test_pint_quantities():
    pint = pytest.importorskip("pint")
    u = pint.UnitRegistry()
    mu0 = const.mu0 * u.N / u.A ** 2

    b = em.magnetic_field_inside_a_solenoid(1000, 2 * u.A, 50 * u.cm, mu0=mu0)
    assert b.to(u.T).magnitude == pytest.approx(5.0265e-3, rel=1e-4)
    assert em.induced_emf(20 * u.mWb, 100 * u.ms).to(u.V).magnitude == pytest.approx(-0.2)
    assert em.electric_field(12 * u.V, 4 * u.cm).to(u.V / u.m).magnitude == pytest.approx(300)
    # An angle with units gives a plain number in radians.
    assert em.snells_law(1, 30 * u.deg, 1.5) == pytest.approx(math.radians(19.4712), rel=1e-5)
    lam = em.compton_wavelength_change(90 * u.deg,
                                       compton_wavelength=const.compton_wavelength * u.m)
    assert lam.to(u.m).magnitude == pytest.approx(const.compton_wavelength)
    v = em.photoelectric_effect_max_velocity(
        2 * u.V, elementary_charge=const.elementary_charge * u.C,
        electron_mass=const.electron_mass * u.kg)
    assert v.to(u.m / u.s).magnitude == pytest.approx(
        em.photoelectric_effect_max_velocity(2))
    with pytest.raises(TypeError, match="mu0"):
        em.magnetic_field_inside_a_solenoid(1000, 2 * u.A, 50 * u.cm)


def test_physipy_quantities():
    physipy = pytest.importorskip("physipy")
    A, m, T, V = physipy.units["A"], physipy.m, physipy.units["T"], physipy.units["V"]
    N = physipy.units["N"]
    mu0 = const.mu0 * N / A ** 2

    b = em.magnetic_field_inside_a_solenoid(1000, 2 * A, 0.5 * m, mu0=mu0)
    assert b.dimension == T.dimension
    assert b.value == pytest.approx(5.0265e-3, rel=1e-4)
    with pytest.raises(TypeError, match="mu0"):
        em.magnetic_field_inside_a_solenoid(1000, 2 * A, 0.5 * m)