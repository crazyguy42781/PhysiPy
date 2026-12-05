<h1 align="center">PhysiPy</h1>

<h3 align="center">Physics Equation Solver and Constants for Python</h3>

<div align="center">

  <a href="https://pypi.org/project/PhysiPy-Python/#history">![License](https://img.shields.io/badge/Install-PyPI-blue)</a>
  <a href="https://opensource.org/licenses/MIT">![License](https://img.shields.io/badge/License-MIT-yellow)</a>
  <a href="https://www.fiverr.com/rohancodespy/">![Demo](https://img.shields.io/badge/Fiverr-Hire-green)</a>
</div>

PhysiPy is a Python library of physics formulas and physical constants. You give a function plain numbers in SI units and get the answer back. It covers mechanics, gravitation, electricity and magnetism, thermodynamics, waves, fluids, quantum and nuclear physics, and a few measurement-error helpers.

- Every function is a plain function with the SI unit of each argument and of the result written in its docstring.
- The constants in `PhysiPy.constants` are CODATA 2022 values, with a comment on each line giving the symbol, unit and whether the value is exact, derived or measured.
- Unit libraries such as [Pint](https://pint.readthedocs.io) and [physipy](https://github.com/mocquin/physipy) work too (see below).

<br>

<div align="center">

PhysiPy API is currently in development by [Vikram Samak](https://github.com/vikramsamak) and can be found [here](https://github.com/vikramsamak/PhsiPy-Api)
</div>

<br>

<h1 align="center">⬇️ Installation</h1>

<div align="center">

```bash
pip install PhysiPy-Python
```

</div>

To work on the code, clone the repository and install it in a virtual environment:

```bash
pip install -e ".[test]"
pytest
```

<br>

<h1 align="center">⭐ Features in a Glance</h1>

- About 150 physics functions with documented SI units (just pass in the values)
- About 50 constants, each commented with its unit and source
- No dependencies for normal use
- Works with plain numbers, Pint quantities and physipy quantities
- Tested with `pytest`

<br>

<h1 align="center">🧑🏻‍💻 Demo Snippets</h1>

<br>

```python
# resistance from voltage (V) and current (A)

from PhysiPy import Electricity

a = Electricity.resistance(25, 10)
print(a)

>> 2.5
```

<br>

```python
# acceleration toward a mass (kg) at a distance (m)

from PhysiPy import Gravitation

a = Gravitation.gravitational_acceleration(25, 1200)
print(a)

>> 1.1587326388888887e-15
```

<br>

```python
# constants

from PhysiPy import constants as const

print(const.speed_of_light)

>> 299792458
```

<br>

```python
# with Pint: pass constants that have units too

import pint
from PhysiPy import Gravitation, constants as const

u = pint.UnitRegistry()
G = const.G * u.m**3 / (u.kg * u.s**2)

g = Gravitation.gravitational_acceleration(5.972e24 * u.kg, 6371 * u.km,
                                           gravitational_constant=G)
print(g.to(u.m / u.s**2))

>> 9.819973426224685 meter / second ** 2
```

If your inputs have units and you forget to pass the constant with units, PhysiPy raises a `TypeError` rather than giving an answer in the wrong units.

<br>

<h1 align="center">📏 Conventions</h1>

- Plain numbers are SI: meters, kilograms, seconds, kelvin, joules, coulombs.
- Angles given as plain numbers are in degrees.
- Molar mass is in kg/mol and temperature in K.
- Functions raise `ValueError` for impossible input (for example a zero divisor) instead of returning a wrong number.

<br>

<h1 align="center">❣️ Used by: </h1>

- [Out-of-the-Box-Astronautics-LLC](https://github.com/Out-of-the-Box-Astronautics-LLC/) for their [Lunar Lander project](https://github.com/Out-of-the-Box-Astronautics-LLC/StrongBox)

<br>

<h1 align="center">🙏 Acknowledgements</h1>

PhysiPy was created by [Rohan Kishore](https://github.com/rohankishore/PhysiPy). This fork, maintained by Adam Smith, converted the classes into plain functions with documented SI units, corrected several formulas and constants (CODATA 2022), and added a test suite that also runs with Pint and physipy quantities.

That refactoring was done with the help of Claude, an AI assistant made by Anthropic. Claude helped review the code, rewrite the modules, verify the formulas and constants against reference sources, write the tests, and set up the packaging. All changes were reviewed, tested and committed by the maintainer.