import math

import pytest

from PhysiPy import Gravitation as grav
from PhysiPy import constants as const

EARTH_MASS = 5.972e24      # kg
EARTH_RADIUS = 6.371e6     # m
MOON_MASS = 7.348e22       # kg
EARTH_MOON = 3.844e8       # m
SUN_MASS = 1.989e30        # kg
ORBIT_RADIUS = 6.771e6     # m, about 400 km above Earth


def test_force_earth_moon():
    assert grav.gravitational_force(EARTH_MASS, MOON_MASS, EARTH_MOON) == pytest.approx(1.98e20, rel=5e-3)


def test_force_is_attractive_and_energy_negative():
    assert grav.gravitational_force(1, 1, 1) == pytest.approx(const.G)
    assert grav.gravitational_potential_energy(1, 1, 1) == pytest.approx(-const.G)


def test_field_strength_at_earth_surface():
    assert grav.gravitational_field_strength(EARTH_MASS, EARTH_RADIUS) == pytest.approx(9.82, rel=5e-3)
    assert grav.gravitational_acceleration(EARTH_MASS, EARTH_RADIUS) == \
        grav.gravitational_field_strength(EARTH_MASS, EARTH_RADIUS)


def test_potential():
    assert grav.gravitational_potential(EARTH_MASS, EARTH_RADIUS) == pytest.approx(-6.26e7, rel=5e-3)


def test_escape_velocity_earth():
    assert grav.escape_velocity(EARTH_MASS, EARTH_RADIUS) == pytest.approx(11186, rel=1e-3)


def test_escape_is_root_two_times_orbital():
    assert grav.escape_velocity(EARTH_MASS, ORBIT_RADIUS) == \
        pytest.approx(math.sqrt(2) * grav.orbital_velocity(EARTH_MASS, ORBIT_RADIUS))


def test_low_earth_orbit():
    assert grav.orbital_velocity(EARTH_MASS, ORBIT_RADIUS) == pytest.approx(7670, rel=3e-3)
    assert grav.period_of_orbit(EARTH_MASS, ORBIT_RADIUS) == pytest.approx(5544, rel=3e-3)


def test_kepler_ratio_matches_theory():
    period, axis = 365.25 * 86400, 1.496e11
    expected = 4 * math.pi ** 2 / (const.G * SUN_MASS)
    assert grav.keplers_third_law(period, axis) == pytest.approx(expected, rel=5e-3)


def test_weight():
    assert grav.weight(2, 9.81) == pytest.approx(19.62)
    assert grav.weight(2, 1.62) == pytest.approx(3.24)


def test_weight_requires_gravity():
    with pytest.raises(TypeError):
        grav.weight(2)


def test_g_in_depth():
    assert grav.g_in_depth(0) == pytest.approx(const.g)
    assert grav.g_in_depth(const.earth_radius) == pytest.approx(0, abs=1e-12)
    assert grav.g_in_depth(1000, surface_gravity=10, radius=10000) == pytest.approx(9)


def test_areal_velocity():
    assert grav.areal_velocity(100, 4) == pytest.approx(25)


def test_old_names_still_work():
    assert grav.gravity(2, 3, 4) == grav.gravitational_force(2, 3, 4)
    assert grav.G_Potential(2, 4) == grav.gravitational_potential(2, 4)
    assert grav.axial_velocity(8, 2) == grav.areal_velocity(8, 2)


def test_custom_constant():
    assert grav.gravitational_force(1, 1, 1, gravitational_constant=2) == 2


def test_pint_quantities():
    pint = pytest.importorskip("pint")
    u = pint.UnitRegistry()
    G = const.G * u.m ** 3 / (u.kg * u.s ** 2)

    v = grav.escape_velocity(EARTH_MASS * u.kg, 6371 * u.km, gravitational_constant=G)
    assert v.to(u.m / u.s).magnitude == pytest.approx(11186, rel=1e-3)

    f = grav.gravitational_force(EARTH_MASS * u.kg, MOON_MASS * u.kg, EARTH_MOON * u.m,
                                 gravitational_constant=G)
    assert f.to(u.N).magnitude == pytest.approx(1.98e20, rel=5e-3)

    t = grav.period_of_orbit(EARTH_MASS * u.kg, ORBIT_RADIUS * u.m, gravitational_constant=G)
    assert t.to(u.minute).magnitude == pytest.approx(92.4, rel=3e-3)

    depth = grav.g_in_depth(1000 * u.m, 9.81 * u.m / u.s ** 2, 6371 * u.km)
    assert depth.to(u.m / u.s ** 2).magnitude == pytest.approx(9.81 * (1 - 1000 / 6.371e6))


def test_pint_without_constant_with_units_raises():
    pint = pytest.importorskip("pint")
    u = pint.UnitRegistry()
    with pytest.raises(TypeError, match="gravitational_constant"):
        grav.escape_velocity(EARTH_MASS * u.kg, EARTH_RADIUS * u.m)
    with pytest.raises(TypeError, match="surface_gravity"):
        grav.g_in_depth(1000 * u.m)


def test_physipy_quantities():
    physipy = pytest.importorskip("physipy")
    kg, m, s = physipy.kg, physipy.m, physipy.s
    G = const.G * m ** 3 / (kg * s ** 2)

    v = grav.escape_velocity(EARTH_MASS * kg, EARTH_RADIUS * m, gravitational_constant=G)
    assert v.dimension == (m / s).dimension
    assert v.value == pytest.approx(11186, rel=1e-3)

    with pytest.raises(TypeError, match="gravitational_constant"):
        grav.escape_velocity(EARTH_MASS * kg, EARTH_RADIUS * m)