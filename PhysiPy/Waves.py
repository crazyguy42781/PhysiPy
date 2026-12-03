# SPDX-License-Identifier: MIT
"""Wave formulas: wave speed, intensity, sound level, beats and the Doppler effect.

Plain numbers must use SI units (named in each docstring). Quantities from a
unit library such as Pint or physipy can be passed instead.

``sound_level`` compares an intensity with a reference intensity. For plain
numbers the reference defaults to the threshold of hearing, 1e-12 W/m^2. If
your inputs have units, pass ``reference_intensity`` with units too,
otherwise a TypeError is raised.

Doppler formulas use these sign conventions: ``velocity_observer`` is
positive when the observer moves toward the source, and ``velocity_source``
is positive when the source moves toward the observer.
"""
import math

from ._units import constant_or_default

_THRESHOLD_OF_HEARING = 1e-12   # W/m^2, the usual 0 dB reference for sound


def wave_velocity(frequency, wavelength):
    """Return the speed of a wave: v = f * wavelength.

    Args:
        frequency: Frequency (Hz).
        wavelength: Wavelength (m).

    Returns:
        Wave speed (m/s).
    """
    return frequency * wavelength


def wave_speed(wavelength, period):
    """Return the speed of a wave from its period: v = wavelength / T.

    Args:
        wavelength: Wavelength (m).
        period: Period (s).

    Returns:
        Wave speed (m/s).
    """
    return wavelength / period


def angular_frequency(frequency):
    """Return angular frequency: omega = 2 pi f.

    Args:
        frequency: Frequency (Hz).

    Returns:
        Angular frequency (rad/s).
    """
    return 2 * math.pi * frequency


def wave_period(frequency):
    """Return the period of a wave: T = 1 / f.

    Args:
        frequency: Frequency (Hz). Must not be zero.

    Returns:
        Period (s).
    """
    return 1 / frequency


def wave_number(wavelength):
    """Return the angular wave number: k = 2 pi / wavelength.

    Args:
        wavelength: Wavelength (m). Must not be zero.

    Returns:
        Wave number (rad/m).
    """
    return 2 * math.pi / wavelength


def intensity(power, area):
    """Return wave intensity: I = P / A.

    Args:
        power: Power passing through the surface (W).
        area: Area of the surface, perpendicular to the wave (m^2).

    Returns:
        Intensity (W/m^2).
    """
    return power / area


def sound_intensity(sound_power, area):
    """Return sound intensity: I = P / A.

    Args:
        sound_power: Acoustic power passing through the surface (W).
        area: Area of the surface, perpendicular to the sound (m^2).

    Returns:
        Sound intensity (W/m^2).
    """
    return sound_power / area


def sound_level(intensity, reference_intensity=None):
    """Return sound level in decibels: L = 10 log10(I / I0).

    Args:
        intensity: Sound intensity (W/m^2).
        reference_intensity: I0 (W/m^2). Defaults to the threshold of
            hearing, 1e-12 W/m^2.

    Returns:
        Sound level (dB).
    """
    i0 = constant_or_default(reference_intensity, _THRESHOLD_OF_HEARING,
                             "reference_intensity", intensity)
    return 10 * math.log10(intensity / i0)


def beats_frequency(frequency1, frequency2):
    """Return the beat frequency of two close tones: |f1 - f2|.

    Args:
        frequency1: First frequency (Hz).
        frequency2: Second frequency (Hz).

    Returns:
        Beat frequency (Hz).
    """
    return abs(frequency1 - frequency2)


def beats_period(frequency1, frequency2):
    """Return the time between beats: 1 / |f1 - f2|.

    Args:
        frequency1: First frequency (Hz).
        frequency2: Second frequency (Hz). Must differ from the first.

    Returns:
        Time between beats (s).
    """
    return 1 / abs(frequency1 - frequency2)


def doppler_frequency(frequency, velocity_wave, velocity_observer, velocity_source):
    """Return the observed frequency: f' = f (v + v_obs) / (v - v_src).

    Args:
        frequency: Frequency emitted by the source (Hz).
        velocity_wave: Speed of the wave in the medium (m/s), such as
            about 343 for sound in air.
        velocity_observer: Observer's speed, positive toward the source (m/s).
        velocity_source: Source's speed, positive toward the observer (m/s).

    Returns:
        Observed frequency (Hz).
    """
    return frequency * (velocity_wave + velocity_observer) / \
        (velocity_wave - velocity_source)


def doppler_wavelength(wavelength, velocity_wave, velocity_source):
    """Return the wavelength in the medium for a moving source.

    wavelength' = wavelength (v - v_src) / v

    Only the source's motion changes the wavelength in the medium. The
    observer's motion changes the observed frequency, not the wavelength,
    so it is not an argument here.

    Args:
        wavelength: Wavelength emitted by a stationary source (m).
        velocity_wave: Speed of the wave in the medium (m/s).
        velocity_source: Source's speed, positive toward the observer (m/s).

    Returns:
        Wavelength in the medium (m).
    """
    return wavelength * (velocity_wave - velocity_source) / velocity_wave


def refractive_index(real_depth, apparent_depth):
    """Return the refractive index from apparent depth: n = real / apparent.

    This holds when looking nearly straight down into the medium.

    Args:
        real_depth: Actual depth of the object (m).
        apparent_depth: Depth it appears to have (m).

    Returns:
        Refractive index (dimensionless).
    """
    return real_depth / apparent_depth


# Old name from earlier versions, kept so existing code keeps working.
longitudinal_wave_speed = wave_velocity   # same calculation: f * wavelength