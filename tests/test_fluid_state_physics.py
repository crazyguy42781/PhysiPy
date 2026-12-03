import math

import pytest

from PhysiPy import FluidStatePhysics as fluid
from PhysiPy import Thermodynamics as thermo


def test_hydrostatic_pressure_at_10_m_depth():
    assert fluid.hydrostatic_pressure(1000, 10, 9.81) == pytest.approx(98100)


def test_capillary_pressure():
    assert fluid.capillary_pressure(0.0728, 1e-3) == pytest.approx(145.6)
    assert fluid.capillary_pressure(0.0728, 1e-3, contact_angle=60) == pytest.approx(72.8)
    assert fluid.capillary_pressure(0.0728, 1e-3, contact_angle=90) == pytest.approx(0, abs=1e-9)


def test_bernoulli_total():
    q = 0.5 * 1.2 * 20 ** 2
    assert fluid.bernoullis_equation(101325, q, 1.2, 0, 9.81) == pytest.approx(101565)
    assert fluid.bernoullis_equation(101325, q, 1.2, 10, 9.81) == pytest.approx(101565 + 117.72)


def test_poiseuille_flow_rate():
    q = fluid.poiseuilles_law(1e-3, 1000, 1e-3, 1)
    assert q == pytest.approx(math.pi * (1e-3) ** 4 * 1000 / (8 * 1e-3 * 1), rel=1e-9)
    assert q == pytest.approx(3.92699e-7, rel=1e-5)
    # flow rate scales as radius^4
    assert fluid.poiseuilles_law(2e-3, 1000, 1e-3, 1) == pytest.approx(16 * q)


def test_reynolds_number_of_water_in_a_pipe():
    assert fluid.reynolds_number(1000, 1, 0.05, 1e-3) == pytest.approx(50000)


def test_stokes_drag():
    assert fluid.stokes_law(1e-3, 1e-3, 2) == pytest.approx(3.76991e-5, rel=1e-5)
    assert fluid.stokes_law(1e-3, 1e-3, 4) == pytest.approx(2 * fluid.stokes_law(1e-3, 1e-3, 2))


def test_mach_number():
    assert fluid.mach_number(686) == pytest.approx(2)
    assert fluid.mach_number(3000, speed_of_sound=1500) == pytest.approx(2)


def test_compressibility_is_positive():
    assert fluid.compressibility(-1e-3, 1, 1e5) == pytest.approx(1e-8)


@pytest.mark.parametrize("call, expected", [
    (lambda: fluid.boyles_law(100000, 2, 200000, 1), 1),
    (lambda: fluid.boyles_law(100000, 2, 100000, 1), 2),
    (lambda: fluid.charles_law(1, 300, 2, 600), 1),
    (lambda: fluid.gaylussacs_law(100000, 300, 200000, 600), 1),
    (lambda: fluid.avogadros_law(2, 1, 4, 2), 1),
])
def test_gas_law_ratios(call, expected):
    assert call() == pytest.approx(expected)


def test_ideal_gas_law_returns_moles():
    assert fluid.ideal_gas_law(101325, 0.022414, 273.15) == pytest.approx(1.0, rel=1e-3)
    assert fluid.ideal_gas_law is thermo.amount_of_gas


def test_removed_names_are_gone():
    assert not hasattr(fluid, "surface_tension")
    assert not hasattr(fluid, "compressibility_factor")


def test_missing_input_is_an_error():
    with pytest.raises(TypeError):
        fluid.hydrostatic_pressure(1000, 10)


def test_pint_quantities():
    pint = pytest.importorskip("pint")
    u = pint.UnitRegistry()

    p = fluid.hydrostatic_pressure(1 * u.g / u.cm ** 3, 10 * u.m, 9.81 * u.m / u.s ** 2)
    assert p.to(u.Pa).magnitude == pytest.approx(98100)

    q = fluid.poiseuilles_law(1 * u.mm, 1 * u.kPa, 1 * u.mPa * u.s, 1 * u.m)
    assert q.to(u.m ** 3 / u.s).magnitude == pytest.approx(3.92699e-7, rel=1e-5)

    re = fluid.reynolds_number(1000 * u.kg / u.m ** 3, 1 * u.m / u.s, 5 * u.cm, 1 * u.mPa * u.s)
    assert float(re) == pytest.approx(50000)

    f = fluid.stokes_law(1 * u.mPa * u.s, 1 * u.mm, 2 * u.m / u.s)
    assert f.to(u.N).magnitude == pytest.approx(3.76991e-5, rel=1e-5)

    assert fluid.capillary_pressure(0.0728 * u.N / u.m, 1 * u.mm, 60 * u.deg).to(u.Pa).magnitude == \
        pytest.approx(72.8)

    assert float(fluid.mach_number(686 * u.m / u.s, speed_of_sound=343 * u.m / u.s)) == pytest.approx(2)
    with pytest.raises(TypeError, match="speed_of_sound"):
        fluid.mach_number(686 * u.m / u.s)


def test_physipy_quantities():
    physipy = pytest.importorskip("physipy")
    units = physipy.units
    kg, m, s, Pa = physipy.kg, physipy.m, physipy.s, units["Pa"]

    p = fluid.hydrostatic_pressure(1000 * kg / m ** 3, 10 * m, 9.81 * m / s ** 2)
    assert p.dimension == Pa.dimension
    assert p.value == pytest.approx(98100)

    assert float(fluid.mach_number(686 * m / s, speed_of_sound=343 * m / s)) == pytest.approx(2)
    with pytest.raises(TypeError, match="speed_of_sound"):
        fluid.mach_number(686 * m / s)