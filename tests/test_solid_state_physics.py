import math

import pytest

from PhysiPy import SolidStatePhysics as ss
from PhysiPy import constants as const


def test_electrical_and_hall():
    assert ss.electrical_resistivity(2, 1e-6, 4) == pytest.approx(5e-7)
    rh = ss.hall_effect(1e-5, 1e-3, 2, 0.5)
    assert rh == pytest.approx(1e-8)
    assert ss.hall_coefficient is ss.hall_effect
    # R_H = 1 / (n e) for one carrier type
    n = 1 / (rh * const.elementary_charge)
    assert n == pytest.approx(6.2415e26, rel=1e-4)


def test_mobility():
    # Copper: sigma 5.96e7 S/m, n 8.5e28 / m^3 -> about 4.4e-3 m^2/Vs
    mu = ss.electron_mobility(5.96e7, 8.5e28)
    assert mu == pytest.approx(4.376e-3, rel=1e-3)
    assert ss.hall_mobility(1e-8, 5e-7) == pytest.approx(0.02)
    with pytest.raises(ZeroDivisionError):
        ss.electron_mobility(5.96e7, 0)


def test_free_electron_fermi_energy_of_copper_is_about_7_ev():
    ef = ss.fermi_energy(8.5e28) / const.elementary_charge
    assert ef == pytest.approx(7.05, rel=1e-2)
    assert ss.fermi_energy(1e29) > ss.fermi_energy(1e28)


def test_band_gap_and_energies():
    assert ss.band_gap(1.6e-19, 0.5e-19) == pytest.approx(1.1e-19)
    with pytest.raises(ValueError):
        ss.band_gap(0.5e-19, 1.6e-19)
    assert ss.energy_band(3, 4) == 7
    assert ss.energy_band_conduction(5, 3) == 2


def test_silicon_intrinsic_concentration():
    eg = 1.12 * const.elementary_charge
    ni = ss.intrinsic_carrier_concentration(2.8e25, 1.04e25, eg, 300)
    assert 1e15 < ni < 1e17  # order 1e16 per m^3 (1e10 per cm^3)
    assert ss.intrinsic_carrier_concentration(2.8e25, 1.04e25, eg, 400) > ni
    with pytest.raises(ValueError):
        ss.intrinsic_carrier_concentration(2.8e25, 1.04e25, eg, 0)


def test_electron_concentration_follows_fermi_level():
    ei = 0.0
    k, t = const.boltzmann_constant, 300
    assert ss.electron_concentration(1e16, ei, ei, t) == pytest.approx(1e16)
    assert ss.electron_concentration(1e16, k * t, ei, t) == pytest.approx(1e16 * math.e)
    assert ss.electron_concentration(1e16, -k * t, ei, t) < 1e16


def test_depletion_layer_width():
    w = ss.depletion_layer_width(0.7, 1e22, 1e22, 11.7)
    assert w == pytest.approx(4.2549e-7, rel=1e-4)
    # Heavier doping gives a narrower layer.
    assert ss.depletion_layer_width(0.7, 1e23, 1e23, 11.7) < w
    # Asymmetric junction is limited by the lighter side.
    assert ss.depletion_layer_width(0.7, 1e22, 1e26, 11.7) == pytest.approx(
        math.sqrt(2 * 11.7 * const.epsilon0 * 0.7 / (const.elementary_charge * 1e22)),
        rel=1e-3)


def test_efficiency_and_materials():
    assert ss.solar_cell_efficiency(200, 1000) == pytest.approx(20)
    assert ss.energy_density(2700, 900, 10) == pytest.approx(2.43e7)
    assert ss.youngs_modulus(2e8, 1e-3) == pytest.approx(2e11)
    assert ss.poisson_ratio(-0.0003, 0.001) == pytest.approx(0.3)


def test_thermal_conductivity_two_ways_agree():
    k = ss.thermal_conductivity(5000, 100)
    assert k == pytest.approx(50)
    # Slab: 0.01 m thick, 0.02 m^2, 50 K drop, 100 W
    # flux = 100/0.02 = 5000 W/m^2, gradient = 50/0.01 = 5000 K/m -> k = 1
    assert ss.thermal_conductivity_of_slab(100, 0.01, 0.02, 50) == pytest.approx(1)
    assert ss.thermal_conductivity(100 / 0.02, 50 / 0.01) == pytest.approx(1)


def test_superconductor_formulas():
    delta = ss.superconductivity_energy_gap(9.2) / const.elementary_charge * 1e3
    assert delta == pytest.approx(1.398, rel=1e-3)  # niobium, meV
    assert ss.superconductivity_critical_temperature(275, 0.3) == pytest.approx(
        1.13 * 275 * math.exp(-1 / 0.3))
    with pytest.raises(ValueError):
        ss.superconductivity_critical_temperature(275, 0)
    gap = ss.superconductivity_energy_gap(9.2)
    xi = ss.superconductivity_coherence_length(1.37e6, gap)
    assert xi == pytest.approx(
        const.reduced_plancks_constant * 1.37e6 / (math.pi * gap))
    assert xi == pytest.approx(2.05e-7, rel=1e-2)  # weak-coupling BCS estimate


def test_pint_quantities():
    pint = pytest.importorskip("pint")
    u = pint.UnitRegistry()
    m_e = const.electron_mass * u.kg
    hbar = const.reduced_plancks_constant * u.J * u.s

    ef = ss.fermi_energy(8.5e28 / u.m ** 3, electron_mass=m_e,
                         reduced_plancks_constant=hbar)
    assert ef.to(u.eV).magnitude == pytest.approx(7.05, rel=1e-2)
    assert ss.hall_effect(10 * u.uV, 1 * u.mm, 2 * u.A, 0.5 * u.T).to(
        u.m ** 3 / u.C).magnitude == pytest.approx(1e-8)
    assert ss.youngs_modulus(200 * u.MPa, 1e-3).to(u.GPa).magnitude == pytest.approx(200)
    k = ss.thermal_conductivity(5 * u.kW / u.m ** 2, 100 * u.K / u.m)
    assert k.to(u.W / (u.m * u.K)).magnitude == pytest.approx(50)
    w = ss.depletion_layer_width(
        0.7 * u.V, 1e22 / u.m ** 3, 1e22 / u.m ** 3, 11.7,
        epsilon_0=const.epsilon0 * u.F / u.m, charge=const.elementary_charge * u.C)
    assert w.to(u.m).magnitude == pytest.approx(4.2549e-7, rel=1e-4)
    for call, name in [
        (lambda: ss.fermi_energy(8.5e28 / u.m ** 3), "electron_mass"),
        (lambda: ss.electron_mobility(5.96e7 * u.S / u.m, 8.5e28 / u.m ** 3), "charge"),
        (lambda: ss.superconductivity_energy_gap(9.2 * u.K), "boltzmann_constant"),
    ]:
        with pytest.raises(TypeError, match=name):
            call()


def test_physipy_quantities():
    physipy = pytest.importorskip("physipy")
    m, kg, s = physipy.m, physipy.kg, physipy.s
    J = physipy.units["J"]
    K, Pa = physipy.units["K"], physipy.units["Pa"]

    ef = ss.fermi_energy(8.5e28 / m ** 3, electron_mass=const.electron_mass * kg,
                         reduced_plancks_constant=const.reduced_plancks_constant * J * s)
    assert ef.dimension == J.dimension
    assert ef.value == pytest.approx(const.elementary_charge * 7.05, rel=1e-2)
    assert ss.youngs_modulus(2e8 * Pa, 1e-3).dimension == Pa.dimension
    with pytest.raises(TypeError, match="electron_mass"):
        ss.fermi_energy(8.5e28 / m ** 3)