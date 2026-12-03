import pytest

from PhysiPy import Electricity as elec
from PhysiPy import constants as const


@pytest.mark.parametrize("function, args, expected", [
    (elec.resistance, (12, 3), 4),
    (elec.resistance, (25, 10), 2.5),
    (elec.current, (230, 20), 11.5),
    (elec.ohms_law, (230, 20), 11.5),
    (elec.voltage, (2, 5), 10),
    (elec.power, (230, 11.5), 2645),
])
def test_ohms_law_and_power(function, args, expected):
    assert function(*args) == pytest.approx(expected)


def test_ohms_law_round_trip():
    v = elec.voltage(elec.current(230, 20), 20)
    assert v == pytest.approx(230)


def test_coulomb_force_two_microcoulombs():
    assert elec.force_electrostatics(1e-6, 1e-6, 0.1) == pytest.approx(0.8988, rel=1e-3)


def test_coulomb_sign_shows_attraction_or_repulsion():
    assert elec.force_electrostatics(1e-6, 1e-6, 1) > 0
    assert elec.force_electrostatics(1e-6, -1e-6, 1) < 0


def test_coulomb_inverse_square():
    near = elec.force_electrostatics(1e-6, 2e-6, 1)
    far = elec.force_electrostatics(1e-6, 2e-6, 2)
    assert near == pytest.approx(4 * far)


def test_coulomb_in_a_medium():
    k = const.Coulombs_constant / 80  # about the permittivity of water
    assert elec.force_electrostatics(1e-6, 1e-6, 1, coulombs_constant=k) == \
        pytest.approx(elec.force_electrostatics(1e-6, 1e-6, 1) / 80)


@pytest.mark.parametrize("call", [
    lambda: elec.resistance(12, 0),
    lambda: elec.current(12, 0),
    lambda: elec.ohms_law(12, 0),
])
def test_zero_divisor_raises_value_error(call):
    with pytest.raises(ValueError, match="zero"):
        call()


def test_missing_input_is_an_error():
    with pytest.raises(TypeError):
        elec.resistance(12)


def test_pint_quantities():
    pint = pytest.importorskip("pint")
    u = pint.UnitRegistry()

    assert elec.resistance(12 * u.V, 3 * u.A).to(u.ohm).magnitude == pytest.approx(4)
    assert elec.current(230 * u.V, 20 * u.ohm).to(u.A).magnitude == pytest.approx(11.5)
    assert elec.voltage(2 * u.A, 5 * u.ohm).to(u.V).magnitude == pytest.approx(10)
    assert elec.power(230 * u.V, 11.5 * u.A).to(u.W).magnitude == pytest.approx(2645)
    assert elec.current(5 * u.kV, 2 * u.kohm).to(u.A).magnitude == pytest.approx(2.5)

    k = const.Coulombs_constant * u.N * u.m ** 2 / u.C ** 2
    force = elec.force_electrostatics(1 * u.uC, 1 * u.uC, 10 * u.cm, coulombs_constant=k)
    assert force.to(u.N).magnitude == pytest.approx(0.8988, rel=1e-3)

    with pytest.raises(TypeError, match="coulombs_constant"):
        elec.force_electrostatics(1 * u.uC, 1 * u.uC, 10 * u.cm)
    with pytest.raises(ValueError, match="zero"):
        elec.resistance(12 * u.V, 0 * u.A)


def test_physipy_quantities():
    physipy = pytest.importorskip("physipy")
    units = physipy.units
    volt, amp, ohm, watt = units["V"], units["A"], units["ohm"], units["W"]

    r = elec.resistance(12 * volt, 3 * amp)
    assert r.dimension == ohm.dimension
    assert r.value == pytest.approx(4)

    p = elec.power(230 * volt, 11.5 * amp)
    assert p.dimension == watt.dimension
    assert p.value == pytest.approx(2645)

    coulomb, newton, metre = units["C"], units["N"], physipy.m
    k = const.Coulombs_constant * newton * metre ** 2 / coulomb ** 2
    force = elec.force_electrostatics(1e-6 * coulomb, 1e-6 * coulomb, 0.1 * metre,
                                      coulombs_constant=k)
    assert force.dimension == newton.dimension
    assert force.value == pytest.approx(0.8988, rel=1e-3)

    with pytest.raises(TypeError, match="coulombs_constant"):
        elec.force_electrostatics(1e-6 * coulomb, 1e-6 * coulomb, 0.1 * metre)