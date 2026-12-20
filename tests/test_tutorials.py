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
