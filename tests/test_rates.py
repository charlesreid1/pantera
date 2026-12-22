import numpy as np

import pantera as pt


def xu_froment_eqs_3(gas):
    """Rates [kmol/(kg_cat h)] of the paper's Eqs. 3, written out with Table 6 and Table 5 parameters."""
    T, R = gas.T, 8.314462618e-3
    p = dict(zip(gas.species_names, gas.X * gas.P / 1e5))
    k1 = 4.225e15 * np.exp(-240.1 / (R * T))
    k2 = 1.955e6 * np.exp(-67.13 / (R * T))
    k3 = 1.020e15 * np.exp(-243.9 / (R * T))
    K = lambda A, dH: A * np.exp(-dH / (R * T))
    den = (1 + K(8.23e-5, -70.65) * p["CO"] + K(6.12e-9, -82.90) * p["H2"] + K(6.65e-4, -38.28) * p["CH4"]
           + K(1.77e5, 88.68) * p["H2O"] / p["H2"])
    # equilibrium constants from the mechanism's thermo at its 1 atm reference pressure, in bar units
    mu0 = {s: (gas.species(s).thermo.h(T) - T * gas.species(s).thermo.s(T)) / (8314.462618 * T)
           for s in gas.species_names}
    atm = 1.01325
    K1 = np.exp(mu0["CH4"] + mu0["H2O"] - mu0["CO"] - 3 * mu0["H2"]) * atm**2
    K2 = np.exp(mu0["CO"] + mu0["H2O"] - mu0["CO2"] - mu0["H2"])
    K3 = K1 * K2
    r1 = k1 / p["H2"] ** 2.5 * (p["CH4"] * p["H2O"] - p["H2"] ** 3 * p["CO"] / K1) / den**2
    r2 = k2 / p["H2"] * (p["CO"] * p["H2O"] - p["H2"] * p["CO2"] / K2) / den**2
    r3 = k3 / p["H2"] ** 3.5 * (p["CH4"] * p["H2O"] ** 2 - p["H2"] ** 4 * p["CO2"] / K3) / den**2
    return np.array([r1, r2, r3])


def test_hougen_watson_matches_xu_froment():
    """The Hougen-Watson rate type in xu_froment_1989.yaml reproduces Eqs. 3 of Xu and Froment (1989)."""
    gas = pt.Solution("xu_froment_1989.yaml")
    for T, X in ((823.0, "CH4:1, H2O:3, H2:1.25, CO:0.05, CO2:0.1"), (600.0, "CO2:1, H2:1, CH4:0.01, H2O:0.02, CO:0.003")):
        gas.TPX = T, 10e5, X
        model = gas.net_rates_of_progress * 3600.0
        np.testing.assert_allclose(model, xu_froment_eqs_3(gas), rtol=2e-3)


def test_hougen_watson_equilibrium_and_absent_species():
    """Rates vanish at equilibrium, write back to YAML, and stay finite when the reactants of a reaction are absent."""
    gas = pt.Solution("xu_froment_1989.yaml")
    gas.TPX = 800.0, 10e5, "CH4:1, H2O:3, H2:1"
    gas.equilibrate("TP")
    assert np.all(np.abs(gas.net_rates_of_progress) < 1e-12)
    assert gas.reaction(0).input_data["kinetic-orders"] == {"CH4": 1, "H2O": 1, "H2": -2.5}
    gas.TPX = 600.0, 10e5, "CO2:1, H2:1"
    r = gas.net_rates_of_progress
    assert np.all(np.isfinite(r))
    # CO2 and H2 alone: reactions II and III run in reverse, and reaction I, whose reverse needs CO, stands still
    assert abs(r[0]) < 1e-30 and r[1] < 0.0 and r[2] < 0.0
