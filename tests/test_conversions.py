import math

import pytest

from PhysiPy import Conversions as conv

# Pint's name for each unit in the table. A unit added to Conversions without
# an entry here fails test_every_unit_is_checked_against_pint.
PINT_NAMES = {
    "m": "meter", "in": "inch", "ft": "foot", "yd": "yard", "mi": "mile",
    "nmi": "nautical_mile", "angstrom": "angstrom", "au": "astronomical_unit",
    "ly": "light_year", "pc": "parsec",
    "m2": "meter**2", "cm2": "centimeter**2", "mm2": "millimeter**2",
    "km2": "kilometer**2", "ha": "hectare", "in2": "inch**2", "ft2": "foot**2",
    "yd2": "yard**2", "mi2": "mile**2", "acre": "acre",
    "m3": "meter**3", "cm3": "centimeter**3", "mm3": "millimeter**3",
    "km3": "kilometer**3", "L": "liter", "in3": "inch**3", "ft3": "foot**3",
    "gal_us": "gallon", "qt_us": "quart", "pt_us": "pint", "cup_us": "cup",
    "fl_oz_us": "fluid_ounce", "tbsp_us": "tablespoon", "tsp_us": "teaspoon",
    "gal_imperial": "imperial_gallon",
    "g": "gram", "tonne": "metric_ton", "lb": "pound", "oz": "ounce",
    "stone": "stone", "short_ton": "short_ton", "long_ton": "long_ton",
    "s": "second", "min": "minute", "h": "hour", "day": "day", "week": "week",
    "julian_year": "julian_year",
    "m/s": "meter/second", "cm/s": "centimeter/second", "km/s": "kilometer/second",
    "km/h": "kilometer/hour", "mph": "mile/hour", "ft/s": "foot/second",
    "kn": "knot",
    "N": "newton", "dyn": "dyne", "lbf": "pound_force", "kgf": "kilogram_force",
    "Pa": "pascal", "bar": "bar", "atm": "atmosphere", "psi": "psi",
    "mmHg": "mmHg", "torr": "torr",
    "J": "joule", "cal": "thermochemical_calorie", "cal_IT": "international_calorie",
    "eV": "electron_volt", "Wh": "watt_hour", "erg": "erg",
    "ft_lbf": "foot_pound", "BTU_IT": "international_british_thermal_unit",
    "W": "watt", "hp": "horsepower", "hp_metric": "metric_horsepower",
    "BTU/h": "international_british_thermal_unit/hour",
    "rad": "radian", "deg": "degree", "grad": "gradian", "rev": "revolution",
    "arcmin": "arcminute", "arcsec": "arcsecond",
    "Hz": "hertz", "rpm": "1/minute",
    "K": "kelvin", "degC": "degree_Celsius", "degF": "degree_Fahrenheit",
    "degR": "degree_Rankine",
}

SI_BASE = {"length": "meter", "area": "meter**2", "volume": "meter**3",
           "mass": "kilogram", "time": "second", "speed": "meter/second",
           "force": "newton", "pressure": "pascal", "energy": "joule",
           "power": "watt", "angle": "radian", "frequency": "hertz",
           "temperature": "kelvin"}


def test_every_unit_is_checked_against_pint():
    listed = {sym for symbols in conv.units().values() for sym in symbols}
    assert listed == set(PINT_NAMES)


@pytest.fixture(scope="module")
def ureg():
    pint = pytest.importorskip("pint")
    return pint.UnitRegistry()


@pytest.mark.parametrize("symbol", sorted(PINT_NAMES))
def test_each_unit_matches_pint(symbol, ureg):
    u = ureg
    cat = conv.category(symbol)
    value = 25.0
    expected = u.Quantity(value, PINT_NAMES[symbol]).to(SI_BASE[cat]).magnitude
    assert conv.to_si(value, symbol) == pytest.approx(expected, rel=1e-9)
    assert conv.from_si(expected, symbol) == pytest.approx(value, rel=1e-9)


def test_basic_conversions():
    assert conv.convert(26.2, "mi", "km") == pytest.approx(42.1648128)
    assert conv.convert(1, "ft", "in") == 12
    assert conv.convert(1, "kg", "lb") == pytest.approx(2.2046226218)
    assert conv.convert(60, "mph", "km/h") == pytest.approx(96.56064)
    assert conv.convert(1, "atm", "kPa") == pytest.approx(101.325)
    assert conv.convert(1, "kWh", "MJ") == pytest.approx(3.6)
    assert conv.convert(180, "deg", "rad") == pytest.approx(math.pi)
    assert conv.convert(1, "eV", "J") == pytest.approx(1.602176634e-19)
    assert conv.convert(5, "m", "m") == 5


def test_round_trip():
    for symbol in sorted(PINT_NAMES):
        there = conv.to_si(37.5, symbol)
        assert conv.from_si(there, symbol) == pytest.approx(37.5, rel=1e-12)


def test_float_noise_is_tidied():
    assert conv.convert(100, "degC", "degF") == 212.0
    assert conv.convert(212, "degF", "degC") == 100.0
    assert conv.convert(1, "ft", "in") == 12.0
    assert conv.convert(1, "L", "mL") == 1000.0


def test_temperature_readings_and_differences():
    assert conv.convert(0, "degC", "K") == pytest.approx(273.15)
    assert conv.convert(-40, "degC", "degF") == -40
    assert conv.convert(32, "degF", "degC") == 0
    assert conv.convert(0, "K", "degF") == pytest.approx(-459.67)
    assert conv.convert(300, "K", "degR") == pytest.approx(540)
    assert conv.celsius_to_kelvin(25) == pytest.approx(298.15)
    assert conv.kelvin_to_celsius(298.15) == pytest.approx(25)
    assert conv.celsius_to_fahrenheit(37) == pytest.approx(98.6)
    assert conv.fahrenheit_to_celsius(98.6) == pytest.approx(37)
    # A rise of 10 degC is a rise of 18 degF, not 50 degF.
    assert conv.convert(10, "degC", "degF", delta=True) == pytest.approx(18)
    assert conv.convert(18, "degF", "K", delta=True) == pytest.approx(10)


@pytest.mark.parametrize("name,factor_to_base", [
    ("km", 1e3), ("cm", 1e-2), ("mm", 1e-3), ("um", 1e-6), ("µm", 1e-6),
    ("nm", 1e-9), ("pm", 1e-12), ("Mm", 1e6),
])
def test_si_prefixes_on_length(name, factor_to_base):
    assert conv.to_si(1, name) == pytest.approx(factor_to_base)


def test_si_prefixes_on_other_units():
    assert conv.convert(1, "kg", "g") == 1000
    assert conv.convert(1, "mg", "g") == pytest.approx(1e-3)
    assert conv.convert(1, "ms", "s") == pytest.approx(1e-3)
    assert conv.convert(2, "kPa", "Pa") == 2000
    assert conv.convert(1, "mbar", "Pa") == pytest.approx(100)
    assert conv.convert(1, "MPa", "bar") == pytest.approx(10)
    assert conv.convert(1, "kcal", "J") == pytest.approx(4184)
    assert conv.convert(1, "keV", "J") == pytest.approx(1.602176634e-16)
    assert conv.convert(1, "MWh", "kWh") == pytest.approx(1000)
    assert conv.convert(1, "mL", "L") == pytest.approx(1e-3)
    assert conv.convert(1, "ml", "L") == pytest.approx(1e-3)
    assert conv.convert(3, "GHz", "Hz") == pytest.approx(3e9)
    assert conv.convert(1, "kN", "N") == 1000
    # "ms" is milliseconds, not the plural of "m".
    assert conv.convert(1, "ms", "s") == pytest.approx(1e-3)


def test_area_and_volume_prefixes_are_not_guessed():
    # km2 is 1e6 m^2, not 1e3 m^2, so these are listed explicitly.
    assert conv.convert(1, "km2", "m2") == 1e6
    assert conv.convert(1, "cm3", "mL") == pytest.approx(1)
    with pytest.raises(ValueError):
        conv.convert(1, "dam2", "m2")


def test_long_names_and_plurals():
    assert conv.convert(1, "kilometer", "meters") == 1000
    assert conv.convert(3, "feet", "yards") == pytest.approx(1)
    assert conv.convert(1, "miles", "kilometers") == pytest.approx(1.609344)
    assert conv.convert(1, "pounds", "ounces") == pytest.approx(16)
    assert conv.convert(1, "hours", "minutes") == 60
    assert conv.convert(1, "millilitres", "litres") == pytest.approx(1e-3)
    assert conv.convert(1, "kilograms", "grams") == 1000


@pytest.mark.parametrize("name", ["ton", "tons", "gal", "gallon", "pint",
                                  "quart", "cup", "year", "BTU"])
def test_ambiguous_names_are_refused_with_advice(name):
    with pytest.raises(ValueError, match="ambiguous"):
        conv.convert(1, name, "kg")


def test_ton_advice_names_the_options():
    with pytest.raises(ValueError, match="short_ton.*long_ton.*tonne"):
        conv.convert(1, "ton", "kg")
    assert conv.convert(1, "short_ton", "lb") == pytest.approx(2000)
    assert conv.convert(1, "long_ton", "lb") == pytest.approx(2240)
    assert conv.convert(1, "tonne", "kg") == 1000
    assert conv.convert(1, "gal_us", "L") == pytest.approx(3.785411784)
    assert conv.convert(1, "gal_imperial", "L") == pytest.approx(4.54609)
    assert conv.convert(1, "julian_year", "day") == pytest.approx(365.25)


def test_wrong_category_and_unknown_unit():
    with pytest.raises(ValueError, match="length.*mass"):
        conv.convert(1, "m", "kg")
    with pytest.raises(ValueError, match="Did you mean"):
        conv.convert(1, "mii", "m")
    with pytest.raises(ValueError):
        conv.convert(1, "furlongs", "m")
    with pytest.raises(TypeError):
        conv.convert(1, 5, "m")


def test_case_matters():
    assert conv.convert(1, "Pa", "Pa") == 1
    assert conv.convert(1, "MPa", "kPa") == 1000
    assert conv.convert(1, "mm", "m") == pytest.approx(1e-3)
    assert conv.convert(1, "Mm", "m") == 1e6


def test_units_listing():
    assert "km/h" in conv.units("speed")
    assert "degC" in conv.units("temperature")
    assert conv.category("kPa") == "pressure"
    with pytest.raises(ValueError):
        conv.units("flavour")


def test_unit_library_quantities_are_refused_with_advice():
    pint = pytest.importorskip("pint")
    u = pint.UnitRegistry()
    with pytest.raises(TypeError, match="value.to"):
        conv.convert(5 * u.m, "m", "km")