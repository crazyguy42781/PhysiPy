import importlib
import inspect

import pytest

import PhysiPy
from PhysiPy import equations
from PhysiPy import constants as const


def test_every_name_in_all_is_importable_from_the_package():
    for name in PhysiPy.__all__:
        assert hasattr(PhysiPy, name), name
        if inspect.ismodule(getattr(PhysiPy, name)):
            importlib.import_module(f"PhysiPy.{name}")


def test_attribute_access_works_after_a_plain_import():
    assert PhysiPy.Mechanics.force(2, 3) == 6
    assert PhysiPy.constants.speed_of_light == 299792458
    assert isinstance(PhysiPy.__version__, str)


def test_no_leftover_empty_derivations_module():
    assert "derivations" not in PhysiPy.__all__


def test_equations():
    assert equations.weight(10) == pytest.approx(10 * const.g)
    assert equations.weight(10, 1.62) == pytest.approx(16.2)
    assert equations.density(2700, 2) == pytest.approx(1350)
    assert equations.volume(2, 3, 4) == 24
    assert equations.area(2, 3) == 6


def test_equations_with_unit_libraries():
    pint = pytest.importorskip("pint")
    u = pint.UnitRegistry()
    assert equations.density(2 * u.kg, 4 * u.m ** 3).to(u.kg / u.m ** 3).magnitude == \
        pytest.approx(0.5)
    w = equations.weight(10 * u.kg, 9.80665 * u.m / u.s ** 2)
    assert w.to(u.N).magnitude == pytest.approx(98.0665)
    with pytest.raises(TypeError, match="gravitational_field_strength"):
        equations.weight(10 * u.kg)