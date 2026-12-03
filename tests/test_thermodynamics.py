import pytest

from PhysiPy import Thermodynamics as thermo
from PhysiPy import constants as const


def test_celsius_kelvin_conversion():
    assert thermo.convert_celsius_to_kelvin(0) == pytest.approx(273.15)
    assert thermo.convert_celsius_to_kelvin(100) == pytest.approx(373.15)
    assert thermo.convert_kelvin_to_celsius(273.15) == pytest.approx(0, abs=1e-12)
    assert thermo.convert_kelvin_to_celsius(thermo.convert_celsius_to_kelvin(37)) == pytest.approx(37)


def test_one_mole_at_stp():
    # 22.414 litres of ideal gas at 273.15 K and 101.325 kPa is one mole
    assert thermo.amount_of_gas(101325, 0.022414, 273.15) == pytest.approx(1.0, rel=1e-3)
    assert thermo.number_of_molecules(101325, 0.022414, 273.15) == \
        pytest.approx(const.avogadros_number, rel=1e-3)
    assert thermo.ideal_gas_law(101325, 0.022414, 273.15) == \
        thermo.number_of_molecules(101325, 0.022414, 273.15)


def test_thermal_expansion_of_steel():
    assert thermo.thermal_expansion_coefficient(1.2e-3, 10, 10) == pytest.approx(1.2e-5)


def test_heat_transfer():
    assert thermo.heat_transfer_conduction(0.8, 2, 20, 0.01) == pytest.approx(3200)
    assert thermo.heat_transfer_convection(10, 2, 15) == pytest.approx(300)
    # 0.9 * sigma * 1 m^2 * (400^4 - 300^4)
    assert thermo.heat_transfer_radiation(0.9, 1, 400, 300) == pytest.approx(893.08, rel=1e-4)
    assert thermo.heat_transfer_radiation(1, 1, 300, 300) == pytest.approx(0)


def test_first_law():
    assert thermo.first_law_thermodynamics(500, -200) == pytest.approx(300)
    assert thermo.is_first_law_satisfied(500, -200, 300) is True
    assert thermo.is_first_law_satisfied(500, -200, 301) is False
    assert thermo.is_first_law_satisfied(0.1, 0.2, 0.3) is True   # float rounding
    assert thermo.is_first_law_satisfied(5, -5, 0) is True


def test_efficiencies():
    assert thermo.efficiency_carnot(300, 600) == pytest.approx(0.5)
    assert thermo.efficiency_heat_engine(1000, 600) == pytest.approx(0.4)


def test_entropy():
    assert thermo.entropy_change(1000, 300) == pytest.approx(10 / 3)
    # melting 1 kg of ice at 273.15 K
    assert thermo.entropy_change_phase(3.34e5, 273.15) == pytest.approx(1222.8, rel=1e-3)
    assert thermo.entropy_change_irreversible(1000, 500) == pytest.approx(2)


def test_entropy_generation_is_zero_when_reversible_and_positive_otherwise():
    assert thermo.entropy_generation(2, 1000, 500) == pytest.approx(0)
    assert thermo.entropy_generation(10, 1000, 500) == pytest.approx(8)
    assert thermo.entropy_change_adiabatic(10, 1000, 500) == thermo.entropy_generation(10, 1000, 500)


def test_work_done_by_gas_at_constant_pressure():
    assert thermo.work_done_by_ideal_gas(101325, 0.003, 0.001) == pytest.approx(202.65)
    assert thermo.work_done_by_ideal_gas(101325, 0.001, 0.003) == pytest.approx(-202.65)


def test_rms_speed_of_nitrogen():
    assert thermo.root_mean_square_speed(300, 0.028) == pytest.approx(517, rel=1e-3)


def test_rms_speed_scales_with_temperature_and_mass():
    base = thermo.root_mean_square_speed(300, 0.028)
    assert thermo.root_mean_square_speed(1200, 0.028) == pytest.approx(2 * base)
    assert thermo.root_mean_square_speed(300, 0.007) == pytest.approx(2 * base)


def test_average_kinetic_energy():
    assert thermo.average_kinetic_energy(300) == pytest.approx(6.213e-21, rel=1e-3)
    assert thermo.average_kinetic_energy_per_mole(300) == pytest.approx(3741.5, rel=1e-3)
    # per mole is per molecule times Avogadro's number
    assert thermo.average_kinetic_energy_per_mole(300) == \
        pytest.approx(thermo.average_kinetic_energy(300) * const.avogadros_number)


def test_speed_of_sound_in_air():
    assert thermo.speed_of_sound(293, 0.029, 1.4) == pytest.approx(343, rel=2e-3)


def test_specific_and_latent_heat():
    assert thermo.specific_heat_capacity(4184, 1, 1) == pytest.approx(4184)
    assert thermo.latent_heat(3.34e5, 1) == pytest.approx(3.34e5)


def test_missing_input_is_an_error():
    with pytest.raises(TypeError):
        thermo.root_mean_square_speed(300)


def test_custom_constant():
    assert thermo.root_mean_square_speed(300, 0.028, gas_constant=8) == \
        pytest.approx((3 * 8 * 300 / 0.028) ** 0.5)


def test_pint_quantities():
    pint = pytest.importorskip("pint")
    u = pint.UnitRegistry()
    R = const.gas_constant * u.J / (u.mol * u.K)
    k = const.boltzmann_constant * u.J / u.K
    sigma = const.stefan_boltzmann_constant * u.W / (u.m ** 2 * u.K ** 4)

    v = thermo.root_mean_square_speed(300 * u.K, 0.028 * u.kg / u.mol, gas_constant=R)
    assert v.to(u.m / u.s).magnitude == pytest.approx(517, rel=1e-3)

    v = thermo.speed_of_sound(293 * u.K, 29 * u.g / u.mol, 1.4, gas_constant=R)
    assert v.to(u.m / u.s).magnitude == pytest.approx(343, rel=2e-3)

    n = thermo.amount_of_gas(1 * u.atm, 22.414 * u.L, 273.15 * u.K, gas_constant=R)
    assert n.to(u.mol).magnitude == pytest.approx(1.0, rel=1e-3)

    ke = thermo.average_kinetic_energy(300 * u.K, boltzmann_constant=k)
    assert ke.to(u.J).magnitude == pytest.approx(6.213e-21, rel=1e-3)

    power = thermo.heat_transfer_radiation(0.9, 1 * u.m ** 2, 400 * u.K, 300 * u.K,
                                           stefan_boltzmann_constant=sigma)
    assert power.to(u.W).magnitude == pytest.approx(893.08, rel=1e-4)

    assert float(thermo.efficiency_carnot(300 * u.K, 600 * u.K)) == pytest.approx(0.5)
    assert thermo.is_first_law_satisfied(500 * u.J, -200 * u.J, 300 * u.J) is True
    assert thermo.is_first_law_satisfied(500 * u.J, -200 * u.J, 0.3 * u.kJ) is True
    assert thermo.entropy_change(1 * u.kJ, 300 * u.K).to(u.J / u.K).magnitude == pytest.approx(10 / 3)


def test_pint_without_constant_with_units_raises():
    pint = pytest.importorskip("pint")
    u = pint.UnitRegistry()
    with pytest.raises(TypeError, match="gas_constant"):
        thermo.root_mean_square_speed(300 * u.K, 0.028 * u.kg / u.mol)
    with pytest.raises(TypeError, match="boltzmann_constant"):
        thermo.average_kinetic_energy(300 * u.K)
    with pytest.raises(TypeError, match="stefan_boltzmann_constant"):
        thermo.heat_transfer_radiation(0.9, 1 * u.m ** 2, 400 * u.K, 300 * u.K)


def test_physipy_quantities():
    physipy = pytest.importorskip("physipy")
    units = physipy.units
    K, mol, kg, J, m, s = units["K"], units["mol"], physipy.kg, units["J"], physipy.m, physipy.s
    R = const.gas_constant * J / (mol * K)

    v = thermo.root_mean_square_speed(300 * K, 0.028 * kg / mol, gas_constant=R)
    assert v.dimension == (m / s).dimension
    assert v.value == pytest.approx(517, rel=1e-3)

    assert float(thermo.efficiency_carnot(300 * K, 600 * K)) == pytest.approx(0.5)
    assert thermo.is_first_law_satisfied(500 * J, -200 * J, 300 * J) is True

    with pytest.raises(TypeError, match="gas_constant"):
        thermo.root_mean_square_speed(300 * K, 0.028 * kg / mol)