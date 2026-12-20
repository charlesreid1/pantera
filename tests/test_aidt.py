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


def test_AutoignitionReactor_start_at_polynomial_midpoint():
    """Hydrogen-air started at 1000 K, the NASA polynomials' midpoint, ignites near its 999 K and 1001 K neighbors."""
    def delay(T):
        g = pt.subset_mechanism('SanDiego.yaml', ['H2', 'O2', 'H2O', 'H', 'O', 'OH', 'HO2', 'H2O2', 'N2', 'AR'])
        g.TP = T, pt.one_atm
        g.set_equivalence_ratio(1.0, 'H2', 'O2:0.21, N2:0.79')
        return pt.AutoignitionReactor(contents=g).autoignition_time()

    t999, t1000, t1001 = delay(999.0), delay(1000.0), delay(1001.0)
    assert t1001 < t1000 < t999


def test_AutoignitionReactor_non_ideal_gas():
    """A Redlich-Kwong phase runs at constant pressure, with the equation of state setting T."""
    g = pt.Solution('nDodecane_Reitz.yaml', 'nDodecane_RK')
    g.TP = 800.0, 50 * pt.one_atm
    g.set_equivalence_ratio(1.0, 'c12h26', 'o2:0.21, n2:0.79')
    r = pt.AutoignitionReactor(contents=g)
    pt.PanteraReactorNet([r]).advance(1.0e-4)
    assert abs(r.P / (50 * pt.one_atm) - 1.0) < 1e-9
    assert r.T > 800.0
