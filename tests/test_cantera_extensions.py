import numpy as np
import pytest

import pantera as pt


def test_adiabatic_flame_temperature_leaves_gas_unchanged():
    """Stoichiometric methane-air burns near 2225 K; the unburned state stays put."""
    g = pt.MethaneAir(phi=1.0)
    X0 = g.X.copy()
    T_ad = g.adiabatic_flame_temperature()
    assert 2200.0 < T_ad < 2250.0
    assert np.isclose(g.T, 298.15)
    assert np.allclose(g.X, X0)


def test_set_state_converts_engineering_units():
    g = pt.GRI30()
    g.set_state(T_C=625.0, P_atm=9.0, X="C2H6:1.0, O2:4.0")
    assert np.isclose(g.T, 898.15)
    assert np.isclose(g.P, 9.0 * pt.one_atm)
    assert np.isclose(g.mole_fraction('C2H6'), 0.2)

    g.set_state(P_bar=2.0)
    assert np.isclose(g.T, 898.15)
    assert np.isclose(g.P, 2.0e5)

    g.set_state(P_psi=14.6959488)
    assert np.isclose(g.P, pt.one_atm)


def test_set_state_rejects_two_pressures():
    g = pt.GRI30()
    with pytest.raises(ValueError):
        g.set_state(P_atm=1.0, P_bar=1.0)


def test_repr_is_one_line_summary():
    g = pt.MethaneAir(phi=1.0)
    g.TP = 1200.0, pt.one_atm
    assert repr(g) == "<Solution gri30: 1200 K, 1.00 atm, N2 0.71, O2 0.19, CH4 0.10>"
