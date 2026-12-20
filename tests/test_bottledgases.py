import numpy as np
import pytest

import pantera as pt


def test_SanDiego():
    """SanDiego() returns a Solution populated from the SanDiego mechanism."""
    sd = pt.SanDiego()
    assert sd.n_species > 0
    # Sanity check: the SanDiego mechanism includes the core combustion species.
    for sp in ('O2', 'H2', 'H2O', 'CH4', 'CO', 'CO2'):
        assert sp in sd.species_names


def test_MethaneAir_default_is_stoichiometric():
    """Default MethaneAir() is a stoichiometric CH4/air mixture at 1 atm, 298.15 K."""
    ma = pt.MethaneAir()
    assert np.isclose(ma.T, 298.15)
    assert np.isclose(ma.P, pt.one_atm)
    # Stoichiometric: CH4/O2 mole ratio = 1/2.
    ch4 = ma.mole_fraction('CH4')
    o2 = ma.mole_fraction('O2')
    assert np.isclose(ch4 / o2, 0.5, rtol=1e-6)


def test_MethaneAir_phi_scales_fuel():
    """Doubling phi doubles the CH4/O2 ratio (fuel-rich)."""
    ma1 = pt.MethaneAir(phi=1.0)
    ma3 = pt.MethaneAir(phi=3.0)
    ratio1 = ma1.mole_fraction('CH4') / ma1.mole_fraction('O2')
    ratio3 = ma3.mole_fraction('CH4') / ma3.mole_fraction('O2')
    assert np.isclose(ratio3 / ratio1, 3.0, rtol=1e-6)


def test_FuelAir_matches_MethaneAir_and_handles_blends():
    assert np.allclose(pt.FuelAir('CH4', phi=0.8).X, pt.MethaneAir(phi=0.8).X)

    propane = pt.FuelAir('C3H8', phi=1.0)
    # Stoichiometric propane: C3H8 + 5 O2
    assert np.isclose(propane.mole_fraction('O2') / propane.mole_fraction('C3H8'), 5.0)

    blend = pt.FuelAir('CH4:0.9, H2:0.1', phi=0.8, T=400.0, P=2 * pt.one_atm)
    assert np.isclose(blend.mole_fraction('CH4') / blend.mole_fraction('H2'), 9.0)
    assert np.isclose(blend.T, 400.0) and np.isclose(blend.P, 2 * pt.one_atm)


def test_HumidAir_water_fraction():
    """At 300 K, water's saturation pressure is about 3.54 kPa."""
    h = pt.HumidAir(rel_humidity=0.6, T=300.0)
    assert np.isclose(h.mole_fraction('H2O'), 0.6 * 3536.0 / pt.one_atm, rtol=0.01)
    assert np.isclose(h.mole_fraction('N2') / h.mole_fraction('O2'), 0.79 / 0.21)
    assert pt.HumidAir(rel_humidity=0.0).mole_fraction('H2O') == 0.0
    with pytest.raises(ValueError):
        pt.HumidAir(rel_humidity=1.5)
