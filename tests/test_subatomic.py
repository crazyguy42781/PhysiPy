import math

import pytest

from PhysiPy import Subatomic as sub
from PhysiPy import constants as const

MEV = 1e6 * const.elementary_charge   # joules per MeV


def test_electron_rest_energy():
    assert sub.mass_energy_equivalence(const.electron_mass) / const.elementary_charge == \
        pytest.approx(510998.95, rel=1e-6)
    assert sub.mass_energy_equivalence(1) == pytest.approx(8.98755e16, rel=1e-5)


def test_neutron_decay_energy():
    q = sub.decay_energy(const.neutron_mass, [const.proton_mass, const.electron_mass])
    assert q / MEV == pytest.approx(0.7823, rel=5e-4)


def test_forbidden_decay_is_negative():
    assert sub.decay_energy(const.electron_mass, [const.proton_mass]) < 0


def test_old_binding_energy_name_still_works():
    masses = [const.proton_mass, const.electron_mass]
    assert sub.binding_energy(const.neutron_mass, masses) == sub.decay_energy(const.neutron_mass, masses)


def test_decay_needs_a_daughter():
    with pytest.raises(ValueError):
        sub.decay_energy(1e-27, [])


def test_de_broglie_wavelength_of_an_electron():
    p = const.electron_mass * 1e6
    assert sub.de_broglie_wavelength(p) == pytest.approx(7.2737e-10, rel=1e-3)
    assert sub.de_broglie_wavelength(2 * p) == pytest.approx(sub.de_broglie_wavelength(p) / 2)


def test_bohr_radius():
    assert sub.bohr_radius(1) == pytest.approx(5.29177e-11, rel=1e-5)
    assert sub.bohr_radius(2) == pytest.approx(sub.bohr_radius(1) / 2)
    assert sub.bohr_radius(1, n=2) == pytest.approx(4 * sub.bohr_radius(1))


def test_hydrogen_energy_levels():
    ev = lambda joules: joules / const.elementary_charge
    assert ev(sub.energy_level_hydrogen(1)) == pytest.approx(-13.6057, rel=1e-4)
    assert ev(sub.energy_level_hydrogen(2)) == pytest.approx(-13.6057 / 4, rel=1e-4)
    assert ev(sub.energy_level_hydrogen(1, atomic_number=2)) == pytest.approx(-54.4228, rel=1e-4)


def test_lyman_alpha_photon_energy():
    # 10.2 eV, the n = 2 to n = 1 transition in hydrogen
    jump = sub.energy_level_hydrogen(2) - sub.energy_level_hydrogen(1)
    assert jump / const.elementary_charge == pytest.approx(10.2043, rel=1e-4)


def test_radioactive_decay_and_half_life():
    lam = math.log(2) / 10
    assert sub.radioactive_decay(1000, lam, 10) == pytest.approx(500)
    assert sub.radioactive_decay(1000, lam, 20) == pytest.approx(250)
    assert sub.radioactive_decay(1000, lam, 0) == pytest.approx(1000)
    assert sub.half_life(lam) == pytest.approx(10)


def test_zero_decay_constant_raises():
    with pytest.raises(ZeroDivisionError):
        sub.half_life(0)


def test_missing_input_is_an_error():
    with pytest.raises(TypeError):
        sub.radioactive_decay(1000, 0.1)


def test_pint_quantities():
    pint = pytest.importorskip("pint")
    u = pint.UnitRegistry()
    c = const.speed_of_light * u.m / u.s
    h = const.plancks_constant * u.J * u.s

    e = sub.mass_energy_equivalence(const.electron_mass * u.kg, speed_of_light=c)
    assert e.to(u.keV).magnitude == pytest.approx(510.99895, rel=1e-6)

    q = sub.decay_energy(const.neutron_mass * u.kg,
                         [const.proton_mass * u.kg, const.electron_mass * u.kg],
                         speed_of_light=c)
    assert q.to(u.MeV).magnitude == pytest.approx(0.7823, rel=5e-4)

    wl = sub.de_broglie_wavelength(const.electron_mass * 1e6 * u.kg * u.m / u.s, plancks_constant=h)
    assert wl.to(u.nm).magnitude == pytest.approx(0.72737, rel=1e-3)

    assert sub.radioactive_decay(1000, 0.1 / u.s, 5 * u.s) == pytest.approx(606.53, rel=1e-4)
    assert sub.half_life(0.1 / u.s).to(u.s).magnitude == pytest.approx(6.9315, rel=1e-4)

    with pytest.raises(TypeError, match="speed_of_light"):
        sub.mass_energy_equivalence(const.electron_mass * u.kg)
    with pytest.raises(TypeError, match="plancks_constant"):
        sub.de_broglie_wavelength(1e-24 * u.kg * u.m / u.s)


def test_physipy_quantities():
    physipy = pytest.importorskip("physipy")
    units = physipy.units
    kg, m, s, J = physipy.kg, physipy.m, physipy.s, units["J"]
    c = const.speed_of_light * m / s

    e = sub.mass_energy_equivalence(const.electron_mass * kg, speed_of_light=c)
    assert e.dimension == J.dimension
    assert e.value == pytest.approx(const.electron_mass * const.speed_of_light ** 2)

    q = sub.decay_energy(const.neutron_mass * kg,
                         [const.proton_mass * kg, const.electron_mass * kg],
                         speed_of_light=c)
    assert q.dimension == J.dimension
    assert q.value / MEV == pytest.approx(0.7823, rel=5e-4)

    with pytest.raises(TypeError, match="speed_of_light"):
        sub.mass_energy_equivalence(const.electron_mass * kg)