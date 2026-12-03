import math

import pytest

from PhysiPy import Waves as waves


def test_wave_speed_relations():
    assert waves.wave_velocity(440, 343 / 440) == pytest.approx(343)
    assert waves.wave_speed(2, 4) == pytest.approx(0.5)
    assert waves.longitudinal_wave_speed(440, 0.78) == waves.wave_velocity(440, 0.78)


def test_frequency_period_and_wave_number():
    assert waves.angular_frequency(50) == pytest.approx(314.159, rel=1e-5)
    assert waves.wave_period(50) == pytest.approx(0.02)
    assert waves.wave_number(0.5) == pytest.approx(4 * math.pi)
    assert waves.wave_period(waves.angular_frequency(1) / (2 * math.pi)) == pytest.approx(1)


def test_intensity():
    assert waves.intensity(100, 4) == pytest.approx(25)
    assert waves.sound_intensity(2e-3, 2) == pytest.approx(1e-3)


def test_sound_level_decibels():
    assert waves.sound_level(1e-12) == pytest.approx(0, abs=1e-9)
    assert waves.sound_level(1e-6) == pytest.approx(60)
    assert waves.sound_level(1) == pytest.approx(120)
    # doubling the intensity adds about 3 dB
    assert waves.sound_level(2e-6) - waves.sound_level(1e-6) == pytest.approx(3.0103, rel=1e-4)


def test_beats():
    assert waves.beats_frequency(440, 444) == pytest.approx(4)
    assert waves.beats_frequency(444, 440) == pytest.approx(4)
    assert waves.beats_period(440, 444) == pytest.approx(0.25)


def test_doppler_frequency():
    assert waves.doppler_frequency(440, 343, 0, 30) == pytest.approx(482.1725, rel=1e-5)
    assert waves.doppler_frequency(440, 343, 20, 30) == pytest.approx(510.2875, rel=1e-5)
    assert waves.doppler_frequency(440, 343, 0, -30) == pytest.approx(404.6113, rel=1e-5)
    assert waves.doppler_frequency(440, 343, 0, 0) == pytest.approx(440)


def test_doppler_wavelength_matches_speed_over_observed_frequency():
    f, v, v_src = 440, 343, 30
    expected = v / waves.doppler_frequency(f, v, 0, v_src)
    assert waves.doppler_wavelength(v / f, v, v_src) == pytest.approx(expected)
    assert waves.doppler_wavelength(v / f, v, v_src) == pytest.approx(0.71136, rel=1e-4)
    assert waves.doppler_wavelength(0.78, 343, 0) == pytest.approx(0.78)


def test_refractive_index_of_water():
    assert waves.refractive_index(10, 7.5) == pytest.approx(1.3333, rel=1e-4)


def test_zero_divisors_raise():
    with pytest.raises(ZeroDivisionError):
        waves.wave_period(0)
    with pytest.raises(ZeroDivisionError):
        waves.beats_period(440, 440)


def test_missing_input_is_an_error():
    with pytest.raises(TypeError):
        waves.intensity(100)


def test_custom_reference_intensity():
    assert waves.sound_level(1e-6, reference_intensity=1e-6) == pytest.approx(0, abs=1e-9)


def test_pint_quantities():
    pint = pytest.importorskip("pint")
    u = pint.UnitRegistry()

    assert waves.wave_velocity(440 * u.Hz, 0.7795 * u.m).to(u.m / u.s).magnitude == \
        pytest.approx(343, rel=1e-3)
    assert waves.angular_frequency(50 * u.Hz).to(u.rad / u.s).magnitude == \
        pytest.approx(314.159, rel=1e-5)
    assert waves.wave_period(50 * u.Hz).to(u.ms).magnitude == pytest.approx(20)
    assert waves.intensity(100 * u.W, 4 * u.m ** 2).to(u.W / u.m ** 2).magnitude == pytest.approx(25)
    assert waves.beats_frequency(440 * u.Hz, 0.444 * u.kHz).to(u.Hz).magnitude == pytest.approx(4)
    assert waves.doppler_frequency(440 * u.Hz, 343 * u.m / u.s, 0 * u.m / u.s,
                                   108 * u.km / u.hour).to(u.Hz).magnitude == \
        pytest.approx(482.1725, rel=1e-5)

    i0 = 1e-12 * u.W / u.m ** 2
    assert waves.sound_level(1 * u.uW / u.m ** 2, reference_intensity=i0) == pytest.approx(60)
    with pytest.raises(TypeError, match="reference_intensity"):
        waves.sound_level(1 * u.uW / u.m ** 2)


def test_physipy_quantities():
    physipy = pytest.importorskip("physipy")
    units = physipy.units
    Hz, m, s, W = units["Hz"], physipy.m, physipy.s, units["W"]

    v = waves.wave_velocity(440 * Hz, 0.7795 * m)
    assert v.dimension == (m / s).dimension
    assert v.value == pytest.approx(343, rel=1e-3)

    i0 = 1e-12 * W / m ** 2
    assert waves.sound_level(1e-6 * W / m ** 2, reference_intensity=i0) == pytest.approx(60)
    with pytest.raises(TypeError, match="reference_intensity"):
        waves.sound_level(1e-6 * W / m ** 2)