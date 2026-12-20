import importlib.util
import os
import sys

TUTORIALS = os.path.join(os.path.dirname(__file__), "..", "docs", "tutorials")


def load_tutorial(name):
    """Import a tutorial script from docs/tutorials as a module."""
    path = os.path.join(TUTORIALS, name + ".py")
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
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
