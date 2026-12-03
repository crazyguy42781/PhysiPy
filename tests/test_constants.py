import math

import pytest

from PhysiPy import constants as c

sc = pytest.importorskip("scipy.constants")
mp = pytest.importorskip("mpmath")


@pytest.mark.parametrize("name, ref", [
    ("speed_of_light", sc.c), ("plancks_constant", sc.h),
    ("elementary_charge", sc.e), ("boltzmann_constant", sc.k),
    ("avogadros_number", sc.N_A), ("reduced_plancks_constant", sc.hbar),
    ("gas_constant", sc.R), ("faraday_constant", sc.physical_constants["Faraday constant"][0]),
    ("stefan_boltzmann_constant", sc.sigma), ("G", sc.G),
    ("electron_mass", sc.m_e), ("proton_mass", sc.m_p), ("neutron_mass", sc.m_n),
    ("epsilon0", sc.epsilon_0), ("mu0", sc.mu_0),
    ("finestructure_constant", sc.alpha), ("bohr_radius", sc.physical_constants["Bohr radius"][0]),
    ("compton_wavelength", sc.physical_constants["Compton wavelength"][0]),
    ("thomson_crosssection", sc.physical_constants["Thomson cross section"][0]),
    ("vonklitzing_constant", sc.physical_constants["von Klitzing constant"][0]),
    ("Coulombs_constant", 1 / (4 * math.pi * sc.epsilon_0)), ("g", sc.g),
])
def test_physical_constants_match_scipy(name, ref):
    assert getattr(c, name) == pytest.approx(ref, rel=1e-9)


def test_planck_length():
    assert c.planck_length == pytest.approx(math.sqrt(sc.hbar * sc.G / sc.c ** 3), rel=1e-5)


@pytest.mark.parametrize("name, ref", [
    ("golden_ratio", mp.phi), ("silver_ratio", 1 + mp.sqrt(2)),
    ("bronze_ratio", (3 + mp.sqrt(13)) / 2), ("euler_mascheroni_constant", mp.euler),
    ("apery_constant", mp.apery), ("catalan_constant", mp.catalan),
    ("khinchin_constant", mp.khinchin), ("glaisher_constant", mp.glaisher),
    ("omega_constant", mp.lambertw(1)), ("twin_prime_constant", mp.twinprime),
    ("meissel_mertens_constant", mp.mertens),
    ("feigenbaum_constant_delta", mp.mpf("4.66920160910299067185320382")),
    ("feigenbaum_constant_alpha", mp.mpf("2.50290787509589282228390287")),
])
def test_math_constants(name, ref):
    assert getattr(c, name) == pytest.approx(float(ref), rel=1e-14)


def test_plastic_constant_solves_its_equation():
    x = c.plastic_constant
    assert x ** 3 - x - 1 == pytest.approx(0, abs=1e-14)


def test_every_constant_line_has_a_comment():
    import pathlib
    lines = pathlib.Path(c.__file__).read_text(encoding="utf-8").splitlines()
    missing = [ln for ln in lines
               if ln and ln[0].isalpha() and "=" in ln and "#" not in ln
               and not ln.rstrip().endswith("(")]
    assert missing == []