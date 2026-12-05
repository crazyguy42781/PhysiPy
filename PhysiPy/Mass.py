# SPDX-License-Identifier: MIT
"""Particle masses in kilograms (plain SI numbers).

These are the CODATA 2022 values from ``constants.py``, kept here under the
short names used by earlier versions: ``Mass.electron``, ``Mass.proton`` and
``Mass.neutron``.

Earlier versions rounded these to 3 digits, and the neutron mass was a copy of
the proton mass. They are now the full values.
"""
from . import constants as _const

electron = _const.electron_mass   # kg
proton = _const.proton_mass       # kg
neutron = _const.neutron_mass     # kg