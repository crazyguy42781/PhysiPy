# SPDX-License-Identifier: MIT
"""Unit conversion for plain numbers.

    >>> from PhysiPy import Conversions as conv
    >>> conv.convert(26.2, "mi", "km")
    42.164...
    >>> conv.convert(100, "degC", "degF")
    212.0
    >>> conv.to_si(5, "kWh")          # joules
    18000000.0

Every unit belongs to a category (length, mass, time, ...) and every category
has one SI base unit. Converting between categories (``"m"`` to ``"kg"``)
raises ``ValueError``.

Units are case sensitive, and the name tells you exactly which unit it is:

* SI prefixes work on the units marked "prefixable": ``km``, ``mg``, ``ms``,
  ``kPa``, ``MJ``, ``mL``, ``keV``, ``kWh`` and so on. Area and volume
  units are listed one by one, because ``km2`` is not 1000 m^2.
* Names that mean different things in different places are NOT guessed.
  Use ``short_ton`` / ``long_ton`` / ``tonne``, ``gal_us`` / ``gal_imperial``,
  ``cal`` (thermochemical) / ``cal_IT``, ``hp`` (mechanical) / ``hp_metric``.
  Bare ``ton``, ``gal``, ``pint``, ``quart``, ``cup`` and ``year`` raise a
  ``ValueError`` that says which names to use.
* Long names and plurals work for the common units (``"miles"``, ``"feet"``,
  ``"kilometers"``).

Temperatures convert as *readings* (``0 degC`` is ``273.15 K``). For a
temperature *difference* pass ``delta=True`` (a change of 10 degC is a change
of 18 degF).

Values must be plain numbers. If you use Pint or physipy, convert with the
library itself (``quantity.to("km")``).

Conversion factors are exact where the unit is defined exactly (inch, pound,
US gallon, ...) and are checked against Pint in the tests. Results are rounded
to 15 significant digits so that 1 ft is 12 in, not 12.000000000000002.
"""
import difflib
import math

# Each row: category, symbol, factor to the SI base unit, offset, aliases,
# can take an SI prefix. For temperatures, SI value = (value + offset) * factor.
_LBF = 4.4482216152605            # pound-force in newtons, exact
_FT = 0.3048                      # foot in meters, exact

_ROWS = [
    # --- length (m) ---
    ("length", "m", 1.0, 0.0, ["meter", "metre", "meters", "metres"], True),
    ("length", "in", 0.0254, 0.0, ["inch", "inches"], False),
    ("length", "ft", _FT, 0.0, ["foot", "feet"], False),
    ("length", "yd", 0.9144, 0.0, ["yard", "yards"], False),
    ("length", "mi", 1609.344, 0.0, ["mile", "miles"], False),
    ("length", "nmi", 1852.0, 0.0, ["nautical_mile", "nautical_miles"], False),
    ("length", "angstrom", 1e-10, 0.0, ["Å"], False),
    ("length", "au", 149597870700.0, 0.0, ["astronomical_unit"], False),
    ("length", "ly", 9460730472580800.0, 0.0, ["light_year", "light_years"], False),
    ("length", "pc", 149597870700.0 * 648000 / math.pi, 0.0, ["parsec", "parsecs"], False),
    # --- area (m^2) ---
    ("area", "m2", 1.0, 0.0, ["square_meter", "square_meters"], False),
    ("area", "cm2", 1e-4, 0.0, [], False),
    ("area", "mm2", 1e-6, 0.0, [], False),
    ("area", "km2", 1e6, 0.0, [], False),
    ("area", "ha", 1e4, 0.0, ["hectare", "hectares"], False),
    ("area", "in2", 0.0254 ** 2, 0.0, [], False),
    ("area", "ft2", _FT ** 2, 0.0, [], False),
    ("area", "yd2", 0.9144 ** 2, 0.0, [], False),
    ("area", "mi2", 1609.344 ** 2, 0.0, [], False),
    ("area", "acre", 4046.8564224, 0.0, ["acres"], False),
    # --- volume (m^3) ---
    ("volume", "m3", 1.0, 0.0, ["cubic_meter", "cubic_meters"], False),
    ("volume", "cm3", 1e-6, 0.0, ["cc"], False),
    ("volume", "mm3", 1e-9, 0.0, [], False),
    ("volume", "km3", 1e9, 0.0, [], False),
    ("volume", "L", 1e-3, 0.0, ["l", "liter", "litre", "liters", "litres"], True),
    ("volume", "in3", 0.0254 ** 3, 0.0, [], False),
    ("volume", "ft3", _FT ** 3, 0.0, [], False),
    ("volume", "gal_us", 3.785411784e-3, 0.0, [], False),
    ("volume", "qt_us", 3.785411784e-3 / 4, 0.0, [], False),
    ("volume", "pt_us", 3.785411784e-3 / 8, 0.0, [], False),
    ("volume", "cup_us", 3.785411784e-3 / 16, 0.0, [], False),
    ("volume", "fl_oz_us", 3.785411784e-3 / 128, 0.0, [], False),
    ("volume", "tbsp_us", 3.785411784e-3 / 256, 0.0, [], False),
    ("volume", "tsp_us", 3.785411784e-3 / 768, 0.0, [], False),
    ("volume", "gal_imperial", 4.54609e-3, 0.0, [], False),
    # --- mass (kg) ---
    ("mass", "g", 1e-3, 0.0, ["gram", "grams"], True),
    ("mass", "tonne", 1000.0, 0.0, ["metric_ton", "tonnes"], False),
    ("mass", "lb", 0.45359237, 0.0, ["lbs", "pound", "pounds"], False),
    ("mass", "oz", 0.45359237 / 16, 0.0, ["ounce", "ounces"], False),
    ("mass", "stone", 0.45359237 * 14, 0.0, [], False),
    ("mass", "short_ton", 0.45359237 * 2000, 0.0, ["us_ton"], False),
    ("mass", "long_ton", 0.45359237 * 2240, 0.0, ["uk_ton", "imperial_ton"], False),
    # --- time (s) ---
    ("time", "s", 1.0, 0.0, ["sec", "second", "seconds"], True),
    ("time", "min", 60.0, 0.0, ["minute", "minutes"], False),
    ("time", "h", 3600.0, 0.0, ["hr", "hour", "hours"], False),
    ("time", "day", 86400.0, 0.0, ["days"], False),
    ("time", "week", 604800.0, 0.0, ["weeks"], False),
    ("time", "julian_year", 31557600.0, 0.0, [], False),
    # --- speed (m/s) ---
    ("speed", "m/s", 1.0, 0.0, [], False),
    ("speed", "cm/s", 0.01, 0.0, [], False),
    ("speed", "km/s", 1000.0, 0.0, [], False),
    ("speed", "km/h", 1 / 3.6, 0.0, ["kph"], False),
    ("speed", "mph", 0.44704, 0.0, [], False),
    ("speed", "ft/s", _FT, 0.0, ["fps"], False),
    ("speed", "kn", 1852.0 / 3600, 0.0, ["knot", "knots"], False),
    # --- force (N) ---
    ("force", "N", 1.0, 0.0, ["newton", "newtons"], True),
    ("force", "dyn", 1e-5, 0.0, ["dyne"], False),
    ("force", "lbf", _LBF, 0.0, [], False),
    ("force", "kgf", 9.80665, 0.0, [], False),
    # --- pressure (Pa) ---
    ("pressure", "Pa", 1.0, 0.0, ["pascal", "pascals"], True),
    ("pressure", "bar", 1e5, 0.0, [], True),
    ("pressure", "atm", 101325.0, 0.0, ["atmosphere", "atmospheres"], False),
    ("pressure", "psi", _LBF / 0.0254 ** 2, 0.0, [], False),
    ("pressure", "mmHg", 133.322387415, 0.0, [], False),
    ("pressure", "torr", 101325.0 / 760, 0.0, [], False),
    # --- energy (J) ---
    ("energy", "J", 1.0, 0.0, ["joule", "joules"], True),
    ("energy", "cal", 4.184, 0.0, ["calorie", "calories"], True),
    ("energy", "cal_IT", 4.1868, 0.0, [], False),
    ("energy", "eV", 1.602176634e-19, 0.0, ["electronvolt"], True),
    ("energy", "Wh", 3600.0, 0.0, [], True),
    ("energy", "erg", 1e-7, 0.0, [], False),
    ("energy", "ft_lbf", _FT * _LBF, 0.0, [], False),
    ("energy", "BTU_IT", 1055.05585262, 0.0, [], False),
    # --- power (W) ---
    ("power", "W", 1.0, 0.0, ["watt", "watts"], True),
    ("power", "hp", 550 * _FT * _LBF, 0.0, ["horsepower"], False),
    ("power", "hp_metric", 735.49875, 0.0, [], False),
    ("power", "BTU/h", 1055.05585262 / 3600, 0.0, [], False),
    # --- angle (rad) ---
    ("angle", "rad", 1.0, 0.0, ["radian", "radians"], False),
    ("angle", "deg", math.pi / 180, 0.0, ["degree", "degrees", "°"], False),
    ("angle", "grad", math.pi / 200, 0.0, ["gon", "gradian", "gradians"], False),
    ("angle", "rev", 2 * math.pi, 0.0, ["turn", "turns", "revolution"], False),
    ("angle", "arcmin", math.pi / 10800, 0.0, [], False),
    ("angle", "arcsec", math.pi / 648000, 0.0, [], False),
    # --- frequency (Hz) ---
    ("frequency", "Hz", 1.0, 0.0, ["hertz"], True),
    ("frequency", "rpm", 1 / 60, 0.0, [], False),
    # --- temperature (K) ---
    ("temperature", "K", 1.0, 0.0, ["kelvin"], False),
    ("temperature", "degC", 1.0, 273.15, ["C", "°C", "celsius"], False),
    ("temperature", "degF", 5 / 9, 459.67, ["F", "°F", "fahrenheit"], False),
    ("temperature", "degR", 5 / 9, 0.0, ["R", "rankine"], False),
]

_PREFIXES = {
    "y": -24, "z": -21, "a": -18, "f": -15, "p": -12, "n": -9, "u": -6,
    "µ": -6, "m": -3, "c": -2, "d": -1, "k": 3, "M": 6, "G": 9, "T": 12,
    "P": 15, "E": 18, "Z": 21, "Y": 24,
}

# Names that would be a guess. Each maps to the advice shown in the error.
_AMBIGUOUS = {
    "ton": "short_ton (2000 lb), long_ton (2240 lb) or tonne (1000 kg)",
    "tons": "short_ton (2000 lb), long_ton (2240 lb) or tonne (1000 kg)",
    "gal": "gal_us or gal_imperial",
    "gallon": "gal_us or gal_imperial",
    "pint": "pt_us",
    "quart": "qt_us",
    "cup": "cup_us",
    "year": "julian_year (365.25 days)",
    "BTU": "BTU_IT",
    "Btu": "BTU_IT",
    "oz_fl": "fl_oz_us",
    "floz": "fl_oz_us",
}

_TABLE = {}      # symbol -> (category, factor, offset, prefixable)
_NAMES = {}      # any accepted spelling -> symbol
for _cat, _sym, _factor, _offset, _aliases, _prefixable in _ROWS:
    _TABLE[_sym] = (_cat, _factor, _offset, _prefixable)
    _NAMES[_sym] = _sym
    for _a in _aliases:
        _NAMES[_a] = _sym
# Long names with a prefix, such as "kilometer" (plurals work through _lookup).
_LONG_PREFIXES = {"kilo": "k", "milli": "m", "centi": "c", "micro": "u",
                  "nano": "n", "mega": "M", "giga": "G"}
for _cat, _sym, _factor, _offset, _aliases, _prefixable in _ROWS:
    if _prefixable:
        for _long in _aliases:
            if _long.isalpha() and _long.islower() and len(_long) > 3 \
                    and not _long.endswith("s"):
                for _word, _letter in _LONG_PREFIXES.items():
                    _NAMES[_word + _long] = _letter + _sym


def _tidy(x):
    """Round away floating point noise (15 significant digits)."""
    return float(f"{x:.15g}")


def _lookup(unit):
    """Return (category, factor, offset, symbol) for a unit name."""
    if not isinstance(unit, str):
        raise TypeError(f"Unit must be a string like 'km', not {unit!r}.")
    name = unit.strip()
    if name in _AMBIGUOUS:
        raise ValueError(f"'{name}' is ambiguous. Use {_AMBIGUOUS[name]}.")
    symbol = _NAMES.get(name)
    if symbol is None and name.endswith("s") and len(name) > 3 \
            and name[:-1] in _NAMES:
        symbol = _NAMES[name[:-1]]
    if symbol in _TABLE:
        category, factor, offset, _ = _TABLE[symbol]
        return category, factor, offset, symbol
    # SI prefix + prefixable unit, for example "km" or "mL".
    target = symbol or name
    if len(target) > 1 and target[0] in _PREFIXES:
        base = _NAMES.get(target[1:])
        if base in _TABLE and _TABLE[base][3]:
            category, factor, offset, _ = _TABLE[base]
            return category, factor * 10.0 ** _PREFIXES[target[0]], offset, target
    close = difflib.get_close_matches(name, list(_NAMES), n=3)
    hint = f" Did you mean {', '.join(repr(c) for c in close)}?" if close else ""
    raise ValueError(f"Unknown unit '{name}'.{hint}")


def category(unit):
    """Return the category of a unit, for example ``"length"``.

    Args:
        unit: Unit name such as ``"km"``.

    Returns:
        The category name, such as ``"length"`` or ``"pressure"``.
    """
    return _lookup(unit)[0]


def units(category_name=None):
    """Return the unit symbols that are written out in the table.

    Prefixed units (``km``, ``mg``, ...) are not listed one by one; they work
    on any unit marked as prefixable.

    Args:
        category_name: Only list this category, for example ``"pressure"``.
            None lists every category as a dictionary.

    Returns:
        A list of symbols, or a dictionary of category -> list.
    """
    result = {}
    for cat, sym, *_ in _ROWS:
        result.setdefault(cat, []).append(sym)
    if category_name is None:
        return result
    if category_name not in result:
        raise ValueError(f"Unknown category '{category_name}'. "
                         f"Choose from {', '.join(result)}.")
    return result[category_name]


def _check_plain(value):
    if hasattr(value, "to"):
        raise TypeError("Conversions works on plain numbers. For a unit-library "
                        "quantity use value.to('unit') instead.")


def to_si(value, unit, delta=False):
    """Convert a value to the SI base unit of its category.

    Base units: m, m2, m3, kg, s, m/s, N, Pa, J, W, rad, Hz and K.

    Args:
        value: Plain number.
        unit: Unit it is in, for example ``"mi"``.
        delta: True for a temperature difference (no offset).

    Returns:
        The value in the SI base unit.
    """
    _check_plain(value)
    _, factor, offset, _ = _lookup(unit)
    return _tidy((value + (0.0 if delta else offset)) * factor)


def from_si(value, unit, delta=False):
    """Convert a value in the SI base unit to another unit.

    Args:
        value: Plain number in the SI base unit of the category.
        unit: Unit to convert to, for example ``"mi"``.
        delta: True for a temperature difference (no offset).

    Returns:
        The value in ``unit``.
    """
    _check_plain(value)
    _, factor, offset, _ = _lookup(unit)
    return _tidy(value / factor - (0.0 if delta else offset))


def convert(value, from_unit, to_unit, delta=False):
    """Convert a number from one unit to another.

    Args:
        value: Plain number.
        from_unit: Unit the value is in, for example ``"mi"``.
        to_unit: Unit to convert to, for example ``"km"``.
        delta: True for a temperature difference, such as "a rise of 10 degC".

    Returns:
        The converted number.

    Raises:
        ValueError: If a unit is unknown or ambiguous, or the two units
            measure different things.
    """
    _check_plain(value)
    cat_from, factor_from, offset_from, _ = _lookup(from_unit)
    cat_to, factor_to, offset_to, _ = _lookup(to_unit)
    if cat_from != cat_to:
        raise ValueError(f"Cannot convert {from_unit!r} ({cat_from}) to "
                         f"{to_unit!r} ({cat_to}).")
    if delta:
        offset_from = offset_to = 0.0
    if factor_from == factor_to and offset_from == offset_to:
        return value
    if not delta and (cat_from == "temperature"):
        # Celsius and Fahrenheit directly, so 100 degC is exactly 212 degF.
        pair = (_lookup(from_unit)[3], _lookup(to_unit)[3])
        if pair == ("degC", "degF"):
            return _tidy(value * 9 / 5 + 32)
        if pair == ("degF", "degC"):
            return _tidy((value - 32) * 5 / 9)
    return _tidy((value + offset_from) * factor_from / factor_to - offset_to)


def celsius_to_kelvin(value):
    """Return a Celsius reading in kelvin.

    Args:
        value: Temperature (degC).

    Returns:
        Temperature (K).
    """
    return convert(value, "degC", "K")


def kelvin_to_celsius(value):
    """Return a kelvin reading in degrees Celsius.

    Args:
        value: Temperature (K).

    Returns:
        Temperature (degC).
    """
    return convert(value, "K", "degC")


def celsius_to_fahrenheit(value):
    """Return a Celsius reading in degrees Fahrenheit.

    Args:
        value: Temperature (degC).

    Returns:
        Temperature (degF).
    """
    return convert(value, "degC", "degF")


def fahrenheit_to_celsius(value):
    """Return a Fahrenheit reading in degrees Celsius.

    Args:
        value: Temperature (degF).

    Returns:
        Temperature (degC).
    """
    return convert(value, "degF", "degC")