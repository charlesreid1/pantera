import pantera as pt
import cantera as ct
import numpy as np
from numpy import allclose
from functions import *

def get_gas():
    g = pt.Solution('SanDiego.yaml')
    g.TPX = 1098.15, 5*ct.one_atm, "C2H6:1.0, O2:4.0"
    return g

def test_cantera_reactornet():
    """
    Testing basic Cantera ReactorNet functionality
    """
    g = get_gas()
    ctreactor = ct.Reactor(g)
    ctnet = ct.ReactorNet([ctreactor])
    ctnet.advance(0.01)

def test_single_reactor_net():
    """
    Testing basic Pantera SingleReactorNet functionality
    """
    g = get_gas()
    net = pt.SingleReactorNet(g)
    net.advance(0.01)

def test_single_reactor_net_reactor():
    """
    Testing that SingleReactorNet exposes its PanteraReactor as net.reactor
    """
    g = get_gas()
    net = pt.SingleReactorNet(contents=g)
    assert isinstance(net, ct.ReactorNet)
    assert isinstance(net.reactor, pt.PanteraReactor)
    net.advance(0.01)
    assert net.T == net.reactor.T
    assert net.P == net.reactor.P

def test_piston_cylinder_net():
    """
    Testing basic piston-cylinder reactor network functionality
    """
    g = get_gas()
    net = pt.PistonCylinderNet(g)
    assert isinstance(net.reactor, pt.PistonCylinder)
    net.advance(0.01)



