import math

import pytest

from PhysiPy import Mechanics as mech


@pytest.mark.parametrize("function, args, expected", [
    (mech.velocity, (5, 2, 3), 11),
    (mech.displacement, (5, 2, 3), 24),
    (mech.acceleration, (11, 5, 3), 2),
    (mech.force, (10, 9.81), 98.1),
    (mech.work, (10, 5), 50),
    (mech.work, (10, 5, 60), 25),
    (mech.work, (10, 5, 180), -50),
    (mech.kinetic_energy, (2, 3), 9),
    (mech.potential_energy, (2, 10, 9.81), 196.2),
    (mech.power, (100, 4), 25),
    (mech.momentum, (2, 3), 6),
    (mech.impulse, (10, 0.5), 5),
    (mech.circular_velocity, (1, 2), math.pi),
    (mech.centripetal_acceleration, (2, 4), 8),
    (mech.torque, (10, 0.5), 5),
    (mech.angular_velocity, (math.pi, 2), math.pi / 2),
    (mech.angular_acceleration, (10, 4), 2.5),
])
def test_plain_si_numbers(function, args, expected):
    assert function(*args) == pytest.approx(expected)


def test_uniform_accelerated_motion():
    assert mech.uniform_accelerated_motion(5, 3, 2) == pytest.approx((24, 11))


def test_missing_input_is_an_error():
    with pytest.raises(TypeError):
        mech.kinetic_energy(2)


def test_pint_quantities():
    pint = pytest.importorskip("pint")
    u = pint.UnitRegistry()

    energy = mech.kinetic_energy(150 * u.lb, 60 * u.mph).to(u.J)
    assert energy.magnitude == pytest.approx(24474.976)

    distance = mech.displacement(36 * u.km / u.hour, 2 * u.m / u.s ** 2, 3 * u.s)
    assert distance.to(u.m).magnitude == pytest.approx(39)

    for angle in (60 * u.deg, math.pi / 3 * u.rad):
        result = mech.work(10 * u.N, 5 * u.m, angle).to(u.J)
        assert result.magnitude == pytest.approx(25)


def test_physipy_quantities():
    physipy = pytest.importorskip("physipy")
    kg, m, s, rad = physipy.kg, physipy.m, physipy.s, physipy.rad
    newton, joule = physipy.units["N"], physipy.units["J"]

    energy = mech.kinetic_energy(2 * kg, 3 * m / s)
    assert energy.dimension == joule.dimension
    assert energy.value == pytest.approx(9)

    for angle in (60 * physipy.units["deg"], math.pi / 3 * rad):
        result = mech.work(10 * newton, 5 * m, angle)
        assert result.dimension == joule.dimension
        assert result.value == pytest.approx(25)