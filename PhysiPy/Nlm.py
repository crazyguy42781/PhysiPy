# SPDX-License-Identifier: MIT
"""Newton's laws of motion.

``force`` and ``momentum`` are the same formulas as in ``Mechanics`` and just
point at them. ``recoil_velocity`` is specific to this module.

Plain numbers must use SI units. Quantities from Pint or physipy also work.
"""
from . import Mechanics

force = Mechanics.force
momentum = Mechanics.momentum


def recoil_velocity(mass_of_bullet, bullet_velocity, mass_of_gun):
    """Return the recoil speed of a gun from conservation of momentum.

    m_gun * v_gun = m_bullet * v_bullet, starting from rest. The gun moves in
    the opposite direction to the bullet; this returns the speed only.

    Args:
        mass_of_bullet: Mass of the bullet (kg).
        bullet_velocity: Speed of the bullet leaving the gun (m/s).
        mass_of_gun: Mass of the gun (kg). Must not be zero.

    Returns:
        Recoil speed of the gun (m/s).
    """
    return mass_of_bullet * bullet_velocity / mass_of_gun