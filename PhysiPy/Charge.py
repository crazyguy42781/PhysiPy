# SPDX-License-Identifier: MIT
"""Particle charge in coulombs (plain SI number).

``Charge.electron`` is the elementary charge from ``constants.py`` (exact in
the SI). It is the *size* of the charge, positive. An electron's own charge is
``-Charge.electron``.

Earlier versions rounded this to 1.602e-19 C.
"""
from . import constants as _const

electron = _const.elementary_charge   # C, magnitude