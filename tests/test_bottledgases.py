import numpy as np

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
