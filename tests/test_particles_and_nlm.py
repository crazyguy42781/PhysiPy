import pytest

from PhysiPy import Charge, Mass, Mechanics, Nlm
from PhysiPy import constants as const


def test_mass_and_charge_match_constants():
    assert Mass.electron == const.electron_mass
    assert Mass.proton == const.proton_mass
    assert Mass.neutron == const.neutron_mass
    assert Charge.electron == const.elementary_charge
    assert Charge.electron > 0


def test_neutron_is_not_a_copy_of_proton():
    assert Mass.neutron != Mass.proton
    assert Mass.neutron / Mass.proton == pytest.approx(1.00138, rel=1e-4)
    assert Mass.proton / Mass.electron == pytest.approx(1836.15, rel=1e-5)


def test_nlm_shares_mechanics_formulas():
    assert Nlm.force is Mechanics.force
    assert Nlm.momentum is Mechanics.momentum
    assert Nlm.force(2, 3) == 6
    assert Nlm.momentum(2, 3) == 6


def test_recoil_velocity_conserves_momentum():
    v = Nlm.recoil_velocity(0.01, 400, 3)
    assert v == pytest.approx(4 / 3)
    assert 3 * v == pytest.approx(0.01 * 400)
    with pytest.raises(ZeroDivisionError):
        Nlm.recoil_velocity(0.01, 400, 0)


def test_unit_libraries():
    pint = pytest.importorskip("pint")
    u = pint.UnitRegistry()
    v = Nlm.recoil_velocity(10 * u.g, 400 * u.m / u.s, 3 * u.kg)
    assert v.to(u.m / u.s).magnitude == pytest.approx(4 / 3)
    physipy = pytest.importorskip("physipy")
    m, kg, s = physipy.m, physipy.kg, physipy.s
    v = Nlm.recoil_velocity(0.01 * kg, 400 * m / s, 3 * kg)
    assert v.dimension == (m / s).dimension
    assert v.value == pytest.approx(4 / 3)