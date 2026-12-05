import inspect

import pytest

import PhysiPy
from PhysiPy import Electricity, Explain, Mechanics, Gravitation

MODULES = [
    "Charge", "Conversions", "Electricity", "Electromagnetism",
    "Electrostatics", "Errors", "FluidStatePhysics", "Gravitation", "Mass",
    "Mechanics", "Nlm", "QuantumMechanics", "SolidStatePhysics", "Subatomic",
    "Thermodynamics", "Waves", "equations",
]


def test_explain_prints_and_returns_the_result(capsys):
    result = PhysiPy.explain(Mechanics.kinetic_energy, 2, 3)
    out = capsys.readouterr().out
    assert result == 9.0
    assert "Mechanics.kinetic_energy" in out
    assert "mass" in out and "= 2" in out
    assert "Mass (kg)" in out
    assert "result" in out and "9.0" in out
    assert "Kinetic energy (J)" in out


def test_describe_returns_the_same_text_without_printing(capsys):
    text = PhysiPy.describe(Mechanics.kinetic_energy, 2, 3)
    assert capsys.readouterr().out == ""
    assert "velocity = 3" in text


def test_keyword_arguments_and_defaults_are_shown(capsys):
    PhysiPy.explain(Mechanics.work, 10, 5, angle=60)
    out = capsys.readouterr().out
    assert "angle" in out and "60" in out
    assert "25.0" in out


def test_default_constants_are_labelled(capsys):
    PhysiPy.explain(Gravitation.gravitational_acceleration, 5.972e24, 6.371e6)
    out = capsys.readouterr().out
    assert "gravitational_constant" in out and "default" in out
    assert "9.81997" in out


def test_without_values_it_only_shows_the_documentation(capsys):
    result = PhysiPy.explain(Electricity.resistance)
    out = capsys.readouterr().out
    assert result is None
    assert "voltage" in out and "Potential difference (V)" in out
    assert "Resistance (ohm)" in out


def test_errors_from_the_function_still_propagate():
    with pytest.raises(ValueError):
        PhysiPy.explain(Electricity.resistance, 12, 0)
    with pytest.raises(TypeError):
        PhysiPy.explain(Mechanics.kinetic_energy, 2)   # missing velocity
    with pytest.raises(TypeError):
        PhysiPy.explain("kinetic_energy", 2, 3)


def test_works_with_unit_libraries(capsys):
    pint = pytest.importorskip("pint")
    u = pint.UnitRegistry()
    result = PhysiPy.explain(Mechanics.kinetic_energy, 2 * u.kg, 3 * u.m / u.s)
    out = capsys.readouterr().out
    assert result.to(u.J).magnitude == pytest.approx(9)
    assert "kilogram" in out


def _public_functions(module):
    return [(name, obj) for name, obj in vars(module).items()
            if inspect.isfunction(obj) and not name.startswith("_")
            and obj.__module__ == module.__name__]


@pytest.mark.parametrize("module_name", MODULES)
def test_docstrings_match_signatures(module_name):
    """Every documented argument exists, and every required one is documented."""
    module = getattr(PhysiPy, module_name)
    problems = []
    for name, func in _public_functions(module):
        summary, arg_docs, returns = Explain._split_docstring(inspect.getdoc(func))
        parameters = inspect.signature(func).parameters
        if not summary:
            problems.append(f"{name}: no summary line")
        for documented in arg_docs:
            if documented not in parameters:
                problems.append(f"{name}: documents '{documented}', not in signature")
        for parameter in parameters:
            if parameter not in arg_docs:
                problems.append(f"{name}: '{parameter}' is not documented")
        if not returns:
            problems.append(f"{name}: no Returns section")
    assert not problems, "\n".join(problems)