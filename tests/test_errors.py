import pytest

from PhysiPy import Errors


def test_percentage_error():
    assert Errors.percentage_error(9.5, 10) == pytest.approx(5)
    assert Errors.percentage_error(10.5, 10) == pytest.approx(5)
    assert Errors.percentage_error(10, 10) == 0
    with pytest.raises(ValueError):
        Errors.percentage_error(1, 0)


def test_error_propagation():
    assert Errors.error_muldiv(0.1, 0.2, 10, 20) == pytest.approx(0.02)
    assert Errors.error_muldiv(-0.1, 0.2, -10, 20) == pytest.approx(0.02)
    assert Errors.error_addsub(0.1, 0.2) == pytest.approx(0.3)
    assert Errors.error_addsub(0.1, -0.2) == pytest.approx(0.3)
    with pytest.raises(ZeroDivisionError):
        Errors.error_muldiv(0.1, 0.2, 0, 20)


def test_absolute_error_and_means():
    assert Errors.absolute_error(9.5, 10) == pytest.approx(0.5)
    assert Errors.mean_value([1, 2, 3, 6]) == pytest.approx(3)
    assert Errors.meanabsolute_error([-1, 2, -3]) == pytest.approx(2)
    assert Errors.mean_absolute_error is Errors.meanabsolute_error


@pytest.mark.parametrize("function", [Errors.mean_value, Errors.meanabsolute_error])
def test_empty_input_is_an_error(function):
    with pytest.raises(ValueError):
        function([])


def test_works_with_tuples_and_generators():
    assert Errors.mean_value((2, 4)) == 3
    assert Errors.meanabsolute_error(x for x in (-2, 2)) == 2


def test_pint_and_physipy_quantities():
    pint = pytest.importorskip("pint")
    u = pint.UnitRegistry()
    assert Errors.absolute_error(9.5 * u.m, 10 * u.m).to(u.m).magnitude == pytest.approx(0.5)
    assert Errors.percentage_error(9.5 * u.m, 10 * u.m).to("dimensionless").magnitude == \
        pytest.approx(5)
    assert Errors.mean_value([1 * u.m, 3 * u.m]).to(u.m).magnitude == pytest.approx(2)
    physipy = pytest.importorskip("physipy")
    m = physipy.m
    assert Errors.absolute_error(9.5 * m, 10 * m).value == pytest.approx(0.5)