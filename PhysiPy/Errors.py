# SPDX-License-Identifier: MIT
"""Measurement error helpers.

These work on plain numbers and on lists of numbers. No NumPy needed.
"""


def error_muldiv(error_x, error_y, value_x, value_y):
    """Return the fractional error of a product or quotient.

    For q = x * y or q = x / y: dq/q = dx/|x| + dy/|y|.

    Args:
        error_x: Absolute error in x.
        error_y: Absolute error in y.
        value_x: Measured value of x. Must not be zero.
        value_y: Measured value of y. Must not be zero.

    Returns:
        Fractional error of the result (multiply by 100 for percent).
    """
    return abs(error_x / value_x) + abs(error_y / value_y)


def error_addsub(error_a, error_b):
    """Return the absolute error of a sum or difference: da + db.

    Args:
        error_a: Absolute error in a.
        error_b: Absolute error in b.

    Returns:
        Absolute error of a + b or a - b (same unit as the inputs).
    """
    return abs(error_a) + abs(error_b)


def percentage_error(measured, expected):
    """Return the percentage error: |measured - expected| / |expected| * 100.

    (The old function printed measured / expected * 100, which is 100 for a
    perfect measurement, and returned nothing.)

    Args:
        measured: Measured value.
        expected: Accepted value. Must not be zero.

    Returns:
        Percentage error (a plain number, always >= 0).
    """
    if expected == 0:
        raise ValueError("expected must not be zero.")
    return abs(measured - expected) / abs(expected) * 100


def absolute_error(measured, expected):
    """Return the absolute error: |measured - expected|.

    (The old function averaged a list. Use ``mean_value`` for that.)

    Args:
        measured: Measured value.
        expected: Accepted value (same unit).

    Returns:
        Absolute error (same unit as the inputs).
    """
    return abs(measured - expected)


def mean_value(values):
    """Return the mean of a list of values.

    Args:
        values: A non-empty sequence of numbers.

    Returns:
        The arithmetic mean.

    Raises:
        ValueError: If the sequence is empty.
    """
    values = list(values)
    if not values:
        raise ValueError("values must not be empty.")
    return sum(values) / len(values)


def meanabsolute_error(errors):
    """Return the mean of the absolute values of a list of errors.

    (The old function also took the list length ``n``, and printed a message
    instead of raising when it did not match.)

    Args:
        errors: A non-empty sequence of numbers.

    Returns:
        Mean absolute error.

    Raises:
        ValueError: If the sequence is empty.
    """
    errors = list(errors)
    if not errors:
        raise ValueError("errors must not be empty.")
    return sum(abs(e) for e in errors) / len(errors)


mean_absolute_error = meanabsolute_error