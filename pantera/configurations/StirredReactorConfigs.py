import cantera as ct

from ..reactors.PanteraReactorBases import PanteraReactor
from .PanteraConfigs import PanteraReactorNet, SingleReactorNet


def _reservoir_gas(gas):
    """A new Solution with the species and state of ``gas``, for a reservoir."""
    copy = ct.Solution(thermo=gas.thermo_model, species=gas.species())
    copy.TPY = gas.TPY
    return copy


class StirredReactorNet(SingleReactorNet):
    """
    A perfectly stirred reactor: ``net.reactor`` fed from an inlet
    reservoir through a mass flow controller, and drained to an exhaust
    reservoir through a pressure controller. The exhaust reservoir sits at
    the inlet pressure, so the reactor runs at the inlet pressure.

    The inlet mass flow rate is ``reactor.mass / residence_time``.
    With no ``inlet`` gas, the inlet holds a copy of ``contents``.
    """

    def __init__(self, contents=None, inlet=None, residence_time=1.0e-3,
                 pressure_coeff=0.01, params=None, **kwargs):
        self.reactor = PanteraReactor(contents=contents, params=params, **kwargs)
        self.residence_time = residence_time

        inlet_gas = _reservoir_gas(self.reactor._contents if inlet is None else inlet)
        self.inlet = ct.Reservoir(inlet_gas)
        # Exhaust at the inlet pressure, so the pressure controller holds the reactor at the inlet pressure
        self.exhaust = ct.Reservoir(_reservoir_gas(inlet_gas))

        self.inlet_mfc = ct.MassFlowController(
            self.inlet, self.reactor,
            mdot=lambda t: self.reactor.mass / self.residence_time)
        self.outlet_pc = ct.PressureController(
            self.reactor, self.exhaust, primary=self.inlet_mfc, K=pressure_coeff)

        PanteraReactorNet.__init__(self, [self.reactor])
