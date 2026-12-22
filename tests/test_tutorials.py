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
    graphs = tutorial.relation_graphs(gas, states)
    species = tutorial.skeletal_species(gas, graphs, 0.16)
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
    """The thesis gas phase loads with 23 species and 39 reactions, and a coarse pellet-model bed at the thesis's example condition converts 7-9.5% of the methane."""
    tutorial = load_tutorial("oxidative_coupling_of_methane")
    gas = tutorial.gas_phase()
    assert (gas.n_species, gas.n_reactions) == (23, 39)
    kinetics = tutorial.Kinetics(gas)
    c = tutorial.TABLE_4_II
    result = tutorial.solve_bed(kinetics, c["T"], c["P"], c["CH4/O2"], c["W/F"], n_steps=40, n_gas=5, n_pellet=8)
    perf = tutorial.performance(kinetics, result["C0"], result["outlet"][-1])
    assert 7.0 < perf["X_CH4"] < 9.5
    assert 25.0 < perf["X_O2"] < 38.0


def test_platinum_catalytic_combustion():
    """A lean and a rich CH4/O2 feed ignite on the Pt foil within 25 K of the paper's experiments."""
    tutorial = load_tutorial("platinum_catalytic_combustion")
    gas, surf = tutorial.phases()
    assert (surf.n_species, surf.n_reactions) == (11, 24)
    for alpha in (0.5, 0.9):
        T, held = tutorial.ignition_temperature(gas, surf, alpha)
        assert abs(T - tutorial.FIGURE_1_DATA[alpha]) < 25.0


def test_drgep_iso_octane(tmp_path):
    """The LLNL iso-octane mechanism converts to 857 species, and removing a species with a larger R costs more fuel error."""
    import pytest

    tutorial = load_tutorial("drgep_iso_octane")
    try:
        tutorial.download(tmp_path)
    except OSError as err:
        pytest.skip(f"mechanism download failed: {err}")
    path = tutorial.convert(tmp_path)
    tutorial.pt.suppress_thermo_warnings()
    gas = tutorial.pt.Solution(str(path))
    assert (gas.n_species, gas.n_reactions) == (857, 6480)
    reference = tutorial.ignite(gas, sample_every=400)
    R_with, R_without = tutorial.coefficients(gas, reference[3])
    assert R_with[tutorial.FUEL] == 1.0
    assert all(R_with[s] <= R_without[s] + 1e-12 for s in gas.species_names)
    errors = tutorial.removal_errors(path, reference[:3] + ([],), ["ch2o", "c5h10-1"], processes=1)
    assert errors["ch2o"] > 0.1 and errors["c5h10-1"] < 1e-2


def test_iso_octane_low_temperature(tmp_path):
    """Stoichiometric iso-octane-air at 40 bar and 1100 K ignites within 0.1-1 ms, and at that state
    beta-scission carries more of the iso-octyl radicals' carbon than O2 addition."""
    import pytest

    tutorial = load_tutorial("iso_octane_low_temperature")
    try:
        tutorial.download(tmp_path)
    except OSError as err:
        pytest.skip(f"mechanism download failed: {err}")
    tutorial.pt.suppress_thermo_warnings()
    gas = tutorial.pt.Solution(str(tutorial.convert(tmp_path)))
    groups = tutorial.figure_2_groups(gas)
    assert len(groups["xC8H17"]) == 4 and len(groups["iC8ket"]) == 11
    assert 1e-4 < tutorial.ignition_delay(gas, 1100.0, 1.0) < 1e-3
    _, net = tutorial.reactor(gas, 1100.0, 1.0)
    net.advance(5e-5)
    lumped = tutorial.pt.graphs.lump(tutorial.pt.graphs.flux_graph(gas, "C"), groups)
    W = lumped.weights[lumped.index("xC8H17")]
    assert W[lumped.index("C7 and smaller")] > W[lumped.index("xC8H17O2")]


def test_aromatic_ring_formation(tmp_path):
    """The patched USC Mech II files convert to 111 species and 784 reactions, the flame holds the imposed
    temperature profile, and propargyl recombination forms more than 90% of the first rings."""
    import pytest

    tutorial = load_tutorial("aromatic_ring_formation")
    try:
        tutorial.download(tmp_path)
    except OSError as err:
        pytest.skip(f"mechanism download failed: {err}")
    tutorial.pt.suppress_thermo_warnings()
    gas = tutorial.pt.Solution(str(tutorial.convert(tmp_path)))
    assert (gas.n_species, gas.n_reactions) == (111, 784)
    f = tutorial.flame(gas)
    assert abs(f.T.max() - 1860.0) < 1.0
    rings = tutorial.ring_formation(gas, f)
    formed = sum(v for v in rings.values() if v > 0)
    propargyl = sum(v for eq, v in rings.items() if eq.startswith("2 C3H3"))
    assert propargyl > 0.9 * formed


def test_steam_reforming_mechanism():
    """The Xu and Froment rate equations in a packed bed follow the paper's Figs. 2-4 at 848 K and 673 K."""
    tutorial = load_tutorial("steam_reforming_mechanism")
    gas = tutorial.pt.Solution(tutorial.MECHANISM)
    assert 0.14 < tutorial.conversion(gas, 848.0, "Fig. 2", [0.4])[0] < 0.15
    assert 0.11 < tutorial.conversion(gas, 848.0, "Fig. 3", [0.4])[0] < 0.125
    wf, x = tutorial.np.array(tutorial.FIGURE_4[673]).T
    assert tutorial.np.all(abs(tutorial.conversion(gas, 673.0, "Fig. 4", wf) / x - 1.0) < 0.1)
