import pantera as pt

from functions import get_gas


def test_AutoignitionReactor_specify_contents():
    """AutoignitionReactor accepts user-specified gas contents."""
    T = 998.15
    P = pt.one_atm
    X = "CH4:1.5, O2:3.0, H:0.00001"
    g = get_gas(T, P, X)

    pt.AutoignitionReactor(contents=g)


def test_AutoignitionReactor_specify_contents_inputparams():
    """AutoignitionReactor accepts contents + user input params dict."""
    T = 998.15
    P = pt.one_atm
    X = "CH4:1.5, O2:3.0"
    g = get_gas(T, P, X)

    pt.AutoignitionReactor(contents=g, params={})


def test_AutoignitionReactor_autoignition_time():
    """Stoichiometric methane-air at 1200 K and 1 atm ignites at about 45.5 ms."""
    g = pt.MethaneAir(phi=1.0)
    g.TP = 1200.0, pt.one_atm
    t = pt.AutoignitionReactor(contents=g).autoignition_time()
    assert abs(t - 0.0455) < 0.0005


def test_AutoignitionReactor_no_ignition_returns_none():
    g = pt.MethaneAir(phi=1.0)
    g.TP = 600.0, pt.one_atm
    assert pt.AutoignitionReactor(contents=g).autoignition_time(t_max=0.05) is None
