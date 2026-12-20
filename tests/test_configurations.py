import pantera as pt
import cantera as ct
import numpy as np
from numpy import allclose
from functions import *
from functions import get_gas as gas_at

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



def test_class_hierarchy():
    """SingleReactorNet and PistonCylinderNet sit under PanteraReactorNet."""
    assert issubclass(pt.SingleReactorNet, pt.PanteraReactorNet)
    assert issubclass(pt.PistonCylinderNet, pt.SingleReactorNet)
    assert issubclass(pt.StirredReactorNet, pt.SingleReactorNet)
    assert issubclass(pt.PanteraReactorNet, ct.ReactorNet)


class HotColdNet(pt.PanteraReactorNet):
    """Two reactors joined by a heat-conducting wall."""

    def __init__(self, hot, cold, U=500.0, area=1.0):
        self.hot = pt.PanteraReactor(hot)
        self.cold = pt.PanteraReactor(cold)
        self.wall = ct.Wall(self.hot, self.cold, A=area, U=U)
        super().__init__([self.hot, self.cold])


def test_two_reactor_network():
    """Two reactors joined by a wall end at one temperature, with energy conserved."""
    hot = gas_at(1000.0, ct.one_atm, "N2:1.0")
    cold = gas_at(300.0, ct.one_atm, "N2:1.0")
    net = HotColdNet(hot, cold)
    assert net.reactors == [net.hot, net.cold]

    U0 = sum(r.mass * r.phase.int_energy_mass for r in net.reactors)
    net.advance(100.0)
    U1 = sum(r.mass * r.phase.int_energy_mass for r in net.reactors)
    assert np.isclose(net.hot.T, net.cold.T, atol=0.5)
    assert np.isclose(U0, U1, rtol=1e-6)


def test_run_records_time_history():
    g = gas_at(1200.0, ct.one_atm, "CH4:1, O2:2, N2:7.52")
    net = pt.SingleReactorNet(g)
    states = net.run(0.05, n_points=11)
    assert np.allclose(states.t, np.linspace(0.0, 0.05, 11))
    assert states.T[0] == 1200.0
    assert states.T[-1] > 2500.0
    assert states.X.shape == (11, g.n_species)


def test_advance_until_stops_at_condition():
    g = gas_at(1200.0, ct.one_atm, "CH4:1, O2:2, N2:7.52")
    net = pt.SingleReactorNet(g)
    t = net.advance_until(lambda r: r.T > 1500.0, 1.0)
    assert 0.0 < t < 0.1
    assert 1500.0 < net.T < 1600.0
    assert net.time == t


def test_advance_until_returns_none_at_t_max():
    g = gas_at(600.0, ct.one_atm, "CH4:1, O2:2, N2:7.52")
    net = pt.SingleReactorNet(g)
    assert net.advance_until(lambda r: r.T > 1500.0, 0.01) is None
    assert net.time >= 0.01


def test_stirred_reactor_burns_and_blows_out():
    """A stirred methane-air reactor burns at 1 ms residence time and blows out at 30 us."""
    inlet = pt.MethaneAir(phi=1.0)
    burned = pt.MethaneAir(phi=1.0)
    burned.equilibrate('HP')

    net = pt.StirredReactorNet(burned, inlet=inlet, residence_time=1.0e-3)
    net.advance(0.05)
    assert 1900.0 < net.T < 2100.0
    assert np.isclose(net.P, ct.one_atm, rtol=1e-6)

    net = pt.StirredReactorNet(burned, inlet=inlet, residence_time=3.0e-5)
    net.advance(0.05)
    assert net.T < 400.0


def test_stirred_reactor_runs_at_inlet_pressure():
    """Contents at 1 atm with a 2 atm inlet: the reactor relaxes to 2 atm and matches a 2 atm start."""
    inlet = pt.MethaneAir(phi=1.0)
    inlet.TP = 300.0, 2 * ct.one_atm
    low = pt.MethaneAir(phi=1.0)
    low.equilibrate('HP')
    matched = pt.MethaneAir(phi=1.0)
    matched.TP = 300.0, 2 * ct.one_atm
    matched.equilibrate('HP')

    a = pt.StirredReactorNet(low, inlet=inlet, residence_time=1.0e-3)
    b = pt.StirredReactorNet(matched, inlet=inlet, residence_time=1.0e-3)
    a.advance(0.05)
    b.advance(0.05)
    assert np.isclose(a.P, 2 * ct.one_atm, rtol=1e-6)
    assert np.isclose(a.T, b.T, rtol=1e-6)
