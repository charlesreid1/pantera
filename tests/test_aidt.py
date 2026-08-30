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
