import pantera as pt
import numpy as np
from numpy import allclose
from functions import *



def test_PanteraReactor_empty():
    """
    Testing initialization of PanteraReactor 
    with no inputs
    """

    # make sure no params works
    pr = pt.PanteraReactor()



def test_PanteraReactor_contents_inputparams():
    """
    Testing initialization of PanteraReactor 
    with user-specified contents and input param dict
    """

    # prep contents/input params
    T = 998.15
    P = pt.one_atm
    X = "CH4:1.5, O2:3.0"
    g = get_gas(T,P,X)
    input_params = {'dummyvar1':10.0,'dummyvar2':100.0}

    # create reactor
    pr = pt.PanteraReactor(contents=g,params=input_params)

    # test that Canter reactor methods 
    # are extended/inherited properly 
    assert np.allclose(pr.T,T)
    assert np.allclose(pr.P,P)

    # test that we can access reactor contents,
    # a property defined by the Pantera library
    c = pr._contents
    assert c != None

    # test that we can access our input parameter values
    assert pr.params['dummyvar1']==10.0
    assert pr.params['dummyvar2']==100.0















def test_PanteraReactor_heat_loss_cools_toward_wall():
    """A reactor with heat loss to a 300 K wall cools; an adiabatic one does not."""
    hot = get_gas(1000.0, pt.one_atm, "N2:1.0")
    adiabatic = pt.PanteraReactor(hot)
    net = pt.ReactorNet([adiabatic])
    net.advance(1.0)

    hot = get_gas(1000.0, pt.one_atm, "N2:1.0")
    lossy = pt.PanteraReactor(hot, heat_loss=dict(h=50.0, area=0.01, T_wall=300.0))
    net = pt.ReactorNet([lossy])
    net.advance(1.0)

    assert np.isclose(adiabatic.T, 1000.0, atol=0.01)
    assert 990.0 < lossy.T < 999.5


def test_CompressionPC_follows_volume_and_is_isentropic():
    """A 10:1 linear compression of N2 follows the volume trace at constant entropy."""
    g = get_gas(300.0, pt.one_atm, "N2:1.0")
    s0 = g.s
    V0 = 1.0e-3
    pc = pt.CompressionPC(g, volume=lambda t: V0 * (1.0 - 0.9 * min(t, 0.01) / 0.01))
    assert np.isclose(pc.volume, V0)

    net = pt.ReactorNet([pc])
    net.advance(0.01)
    assert np.isclose(pc.volume, 0.1 * V0, rtol=1e-4)
    assert np.isclose(pc._contents.s, s0, rtol=1e-6)
    assert 700.0 < pc.T < 770.0


def test_sensitivity_report_ranks_chain_branching_first():
    """For hydrogen ignition, H + O2 <=> O + OH has the largest temperature sensitivity."""
    g = get_gas(1000.0, pt.one_atm, "H2:2.0, O2:1.0, N2:4.0")
    r = pt.PanteraReactor(g)
    net = pt.ReactorNet([r])
    report = r.sensitivity_report(net, 3.0e-4, species='T', top=5)

    assert len(report) == 5
    assert report[0][0] == 'H + O2 <=> O + OH'
    assert report[0][1] > 0
    mags = [abs(c) for _, c in report]
    assert mags == sorted(mags, reverse=True)
