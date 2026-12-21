import importlib.util
import os
import sys

TUTORIALS = os.path.join(os.path.dirname(__file__), "..", "docs", "tutorials")


def load_tutorial(name):
    """Import a tutorial script from docs/tutorials as a module."""
    path = os.path.join(TUTORIALS, name + ".py")
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    # Cantera finds @ct.extension rate classes by module name
    sys.modules[name] = module
    # Keep __pycache__ out of docs/tutorials, which the docs build copies to the site
    dont_write, sys.dont_write_bytecode = sys.dont_write_bytecode, True
    try:
        spec.loader.exec_module(module)
    finally:
        sys.dont_write_bytecode = dont_write
    return module


def test_stirred_reactor_blowout():
    """Stoichiometric methane-air blows out between 30 us and 200 us."""
    tutorial = load_tutorial("stirred_reactor_blowout")
    results, tau_blowout = tutorial.main(n_points=5)
    assert results[0][1] > 2100.0
    assert tau_blowout is not None
    assert 3.0e-5 < tau_blowout < 2.0e-4


def test_adiabatic_flame_temperature():
    """CEA example 3 at 100 bar within 1 K of CEA, and stoichiometric methane-air between 2200 K and 2250 K."""
    tutorial = load_tutorial("adiabatic_flame_temperature")
    assert abs(tutorial.cea_example3(100.0).T - 2419.33) < 1.0
    assert 2200.0 < tutorial.flame_temperature("CH4", 1.0) < 2250.0


def test_hydrogen_ignition_delay():
    """Hydrogen-air at 1 atm and 1250 K ignites within 10% of the paper's Fig. 3, and crossover sits near 950 K."""
    tutorial = load_tutorial("hydrogen_ignition_delay")
    gas = tutorial.mechanism()
    tau = tutorial.ignition_delay(gas, 1250.0, 1.0)
    assert abs(tau / 3.37e-5 - 1.0) < 0.1
    assert 900.0 < tutorial.crossover_temperature(gas, 1.0) < 1000.0


def test_ethylene_skeletal_mechanism(tmp_path):
    """The patched Qin et al. files convert to 70 species and 463 reactions, and the reduction keeps fewer species."""
    import pytest

    tutorial = load_tutorial("ethylene_skeletal_mechanism")
    try:
        original = tutorial.download(tmp_path)
    except OSError as err:
        pytest.skip(f"mechanism download failed: {err}")
    path = tutorial.convert(tutorial.patch(original, tmp_path), tmp_path)
    gas = tutorial.pt.Solution(str(path))
    assert (gas.n_species, gas.n_reactions) == (70, 463)
    states = tutorial.sample_states(gas, 1400.0, 1.0, 1.0, n=10)
    relations = [tutorial.relation_matrix(gas, s) for s in states]
    species = tutorial.skeletal_species(gas, relations, 0.16)
    assert "C2H4" in species and len(species) < 70


def test_rapid_compression_machine():
    """Core temperature within 5 K of the paper's Tc, and the 640 Torr run ignites 3 to 5 ms after TDC."""
    tutorial = load_tutorial("rapid_compression_machine")
    gas = tutorial.mechanism()
    assert abs(tutorial.core_temperature(gas, 640.0, 29.8) - 1010.5) < 5.0
    times, pressures = tutorial.pressure_trace(gas, 640.0)
    assert 3.0e-3 < tutorial.ignition_delay(times, pressures) < 5.0e-3


def test_hcci_engine():
    """The compression reaches the paper's 1030 K and 159 bar at 5 deg before TDC, and the 10 zones share one pressure."""
    tutorial = load_tutorial("hcci_engine")
    gas, _, woschni = tutorial.compression(359.8, 2.801e5)
    assert abs(gas.T - 1030.4) < 2.0 and abs(gas.P / 1e5 - 159.3) < 1.0
    shares = [w * m for w, m in zip(tutorial.ZONE_WALL, tutorial.ZONE_MASS)]
    _, net = tutorial.run(tutorial.zones_at_split(gas), shares, -5.0, -2.0, woschni)
    P = [z.P for z in net.zones]
    assert max(P) / min(P) - 1.0 < 1e-4


def test_oxidative_coupling_of_methane():
    """A 50 kg s/m^3 bed with an 830 C hot spot sits 120-170 K above its bath and converts 14-20% of the methane."""
    tutorial = load_tutorial("oxidative_coupling_of_methane")
    gas = tutorial.mechanism()
    T_bath = tutorial.bath_for_hot_spot(gas, 1103.15, 50.0)
    W, F, T = tutorial.packed_bed(gas, T_bath, 50.0)
    assert abs(T.max() - 1103.15) < 1.0
    assert 120.0 < T.max() - T_bath < 170.0
    perf = tutorial.performance(F)
    assert 14.0 < perf["X_CH4"] < 20.0 and perf["X_O2"] > 90.0


def test_oxidative_coupling_detailed():
    """Karakaya's mechanisms load with 24 gas species, 39 gas reactions, and 26 surface steps, and a one-after-another bed at 700 C uses up the oxygen."""
    tutorial = load_tutorial("oxidative_coupling_detailed")
    gas = tutorial.gas_phase()
    surf = tutorial.surface_phase(gas)
    assert (gas.n_species, gas.n_reactions, surf.n_reactions) == (24, 39, 26)
    dz = tutorial.cell_lengths(n_inlet=10, n_rest=10)
    states, heat, mdot = tutorial.march(gas, surf, 973.15, dz)
    assert tutorial.profile(gas, states, "O2")[-1] < 1e-3
    perf = tutorial.performance(gas, states)
    assert 15.0 < perf["CH4 conversion"] < 35.0


def test_oxidative_coupling_pellets():
    """The thesis gas phase loads with 23 species and 39 reactions, and a coarse pellet-model bed at the thesis's example condition converts 7-9.5% of the methane."""
    tutorial = load_tutorial("oxidative_coupling_pellets")
    gas = tutorial.gas_phase()
    assert (gas.n_species, gas.n_reactions) == (23, 39)
    kinetics = tutorial.Kinetics(gas)
    c = tutorial.TABLE_4_II
    result = tutorial.solve_bed(kinetics, c["T"], c["P"], c["CH4/O2"], c["W/F"], n_steps=40, n_gas=5, n_pellet=8)
    perf = tutorial.performance(kinetics, result["C0"], result["outlet"][-1])
    assert 7.0 < perf["X_CH4"] < 9.5
    assert 25.0 < perf["X_O2"] < 38.0
