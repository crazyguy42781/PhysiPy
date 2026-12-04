# SPDX-License-Identifier: MIT
"""Private helper for functions that need a physical constant with units."""


def constant_or_default(value, default, name, *inputs):
    """Return ``value``, or ``default`` when it is safe to use the default.

    The defaults in ``constants.py`` are plain SI numbers. If any input is a
    unit-library quantity (Pint, physipy), a plain default would silently
    produce a result with the wrong units, so the caller must pass the
    constant with units instead.

    Args:
        value: What the caller passed for the constant, or None.
        default: The plain SI default from ``constants.py``.
        name: Parameter name, used in the error message.
        *inputs: The function's other inputs, checked for units.

    Returns:
        The constant to use.

    Raises:
        TypeError: If an input has units and no constant was passed.
    """
    if value is not None:
        return value
    if any(hasattr(x, "to") for x in inputs):
        raise TypeError(
            f"Inputs have units, so pass '{name}' with units too "
            f"(the default {default!r} is a plain SI number)."
        )
    return default


def is_close(a, b, rel_tol=1e-9):
    """Return True if ``a`` and ``b`` agree to a relative tolerance.

    Works for plain numbers and for unit-library quantities of the same
    dimension (a unit-less ``rel_tol`` scales the larger magnitude).
    """
    if a == b:
        return True
    return abs(a - b) <= rel_tol * max(abs(a), abs(b))