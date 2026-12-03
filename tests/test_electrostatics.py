import pytest

from PhysiPy import Electrostatics as estat
from PhysiPy import Electricity
from PhysiPy import constants as const


def test_point_charge_force_field_and_potential():
    assert estat.electric_force(1e-6, 2e-6, 0.5) == pytest.approx(0.07190, rel=1e-3)
    assert estat.electric_force(1e-6, 2e-6, 0.5) == Electricity.force_electrostatics(1e-6, 2e-6, 0.5)
    assert estat.electric_field(1e-6, 0.1) == pytest.approx(8.98755e5, rel=1e-5)
    assert estat.electric_potential(1e-6, 0.1) == pytest.approx(8.98755e4, rel=1e-5)


def test_field_force_and_potential_are_consistent():
    q, r = 3e-6, 0.2
    assert estat.coulombs_law(estat.electric_field(q, r), 5e-6) == \
        pytest.approx(estat.electric_force(q, 5e-6, r))
    assert estat.electric_potential(q, r) == pytest.approx(estat.electric_field(q, r) * r)


def test_circuit_basics():
    assert estat.capacitance(2e-6, 12) == pytest.approx(1.66667e-7, rel=1e-5)
    assert estat.electric_current(0.6, 2) == pytest.approx(0.3)
    assert estat.resistance(12, 3) == pytest.approx(4)
    assert estat.ohms_law(12, 3) == pytest.approx(4)


def test_gauss_law_in_vacuum_and_in_a_medium():
    assert estat.gauss_law(1e-6) == pytest.approx(1.12941e5, rel=1e-5)
    assert estat.gauss_law(1e-6, epsilon_0=2 * const.epsilon0) == pytest.approx(estat.gauss_law(1e-6) / 2)


def test_faraday_flux_change():
    assert estat.faradays_law(2, 3) == pytest.approx(6)


def test_magnetic_force_and_field_are_inverses():
    e = const.elementary_charge
    force = estat.lorentz_force(e, 1e6, 0.5)
    assert force == pytest.approx(8.01088e-14, rel=1e-5)
    assert estat.magnetic_field(force, e, 1e6) == pytest.approx(0.5)


def test_hall_voltage_includes_the_carrier_charge():
    assert estat.hall_voltage(3, 2, 1e28, 1e-3) == pytest.approx(3.74491e-6, rel=1e-5)
    # a carrier with twice the charge gives half the voltage
    assert estat.hall_voltage(3, 2, 1e28, 1e-3, charge=2 * const.elementary_charge) == \
        pytest.approx(1.872455e-6, rel=1e-5)


def test_drift_velocity_in_copper():
    # 1 A in a 1 mm^2 copper wire: about 0.07 mm/s
    assert estat.drift_velocity(1, 8.5e28, 1e-6) == pytest.approx(7.343e-5, rel=1e-3)


def test_resistivity_of_copper_wire():
    assert estat.resistivity(1.68, 1e-6, 100) == pytest.approx(1.68e-8)


def test_series_and_parallel():
    assert estat.series_resistance(10, 20, 30) == pytest.approx(60)
    assert estat.series_resistance(7) == 7
    assert estat.parallel_resistance(10, 10) == pytest.approx(5)
    assert estat.parallel_resistance(6, 3) == pytest.approx(2)
    assert estat.parallel_resistance(8) == pytest.approx(8)


@pytest.mark.parametrize("function", [estat.series_resistance, estat.parallel_resistance])
def test_no_resistances_is_an_error(function):
    with pytest.raises(ValueError):
        function()


def test_missing_input_is_an_error():
    with pytest.raises(TypeError):
        estat.capacitance(1e-6)


def test_pint_quantities():
    pint = pytest.importorskip("pint")
    u = pint.UnitRegistry()
    k = const.Coulombs_constant * u.N * u.m ** 2 / u.C ** 2
    e = const.elementary_charge * u.C

    field = estat.electric_field(1 * u.uC, 10 * u.cm, coulombs_constant=k)
    assert field.to(u.N / u.C).magnitude == pytest.approx(8.98755e5, rel=1e-5)

    volts = estat.electric_potential(1 * u.uC, 10 * u.cm, coulombs_constant=k)
    assert volts.to(u.V).magnitude == pytest.approx(8.98755e4, rel=1e-5)

    vh = estat.hall_voltage(3 * u.T, 2 * u.A, 1e28 / u.m ** 3, 1 * u.mm, charge=e)
    assert vh.to(u.V).magnitude == pytest.approx(3.74491e-6, rel=1e-5)

    vd = estat.drift_velocity(1 * u.A, 8.5e28 / u.m ** 3, 1 * u.mm ** 2, charge=e)
    assert vd.to(u.mm / u.s).magnitude == pytest.approx(0.07343, rel=1e-3)

    assert estat.capacitance(2 * u.uC, 12 * u.V).to(u.uF).magnitude == pytest.approx(0.166667, rel=1e-5)
    assert estat.series_resistance(10 * u.ohm, 20 * u.ohm, 0.03 * u.kohm).to(u.ohm).magnitude == pytest.approx(60)
    assert estat.parallel_resistance(6 * u.ohm, 3 * u.ohm).to(u.ohm).magnitude == pytest.approx(2)
    assert estat.gauss_law(1 * u.uC, epsilon_0=const.epsilon0 * u.F / u.m).to(u.N * u.m ** 2 / u.C).magnitude == \
        pytest.approx(1.12941e5, rel=1e-5)

    for call, name in [
        (lambda: estat.electric_field(1 * u.uC, 10 * u.cm), "coulombs_constant"),
        (lambda: estat.hall_voltage(3 * u.T, 2 * u.A, 1e28 / u.m ** 3, 1 * u.mm), "charge"),
        (lambda: estat.gauss_law(1 * u.uC), "epsilon_0"),
    ]:
        with pytest.raises(TypeError, match=name):
            call()


def test_physipy_quantities():
    physipy = pytest.importorskip("physipy")
    units = physipy.units
    C, V, ohm, T, A, m = units["C"], units["V"], units["ohm"], units["T"], units["A"], physipy.m
    e = const.elementary_charge * C

    vh = estat.hall_voltage(3 * T, 2 * A, 1e28 / m ** 3, 1e-3 * m, charge=e)
    assert vh.dimension == V.dimension
    assert vh.value == pytest.approx(3.74491e-6, rel=1e-5)

    r = estat.series_resistance(10 * ohm, 20 * ohm)
    assert r.dimension == ohm.dimension
    assert r.value == pytest.approx(30)

    with pytest.raises(TypeError, match="charge"):
        estat.hall_voltage(3 * T, 2 * A, 1e28 / m ** 3, 1e-3 * m)