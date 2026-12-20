"""
Bottled gases: a library of gas mixtures with set mechanisms and compositions,
inspired by Cantera's GRI30().

Charles Reid, August 2013.
"""
import cantera as ct

from .CanteraGasUtils import *


DEFAULT_MECH = 'gri30.yaml'
DEFAULT_GAS_ID = 'gri30'


def Air():
    """Air using the GRI 3.0 mechanism, at 298.15 K and 1 atm."""
    sol = ct.Solution('gri30.yaml')
    sol.TPX = 298.15, ct.one_atm, "N2:0.79,O2:0.21"
    return sol


def GRI30():
    """Gas using the GRI 3.0 mechanism."""
    return ct.Solution('gri30.yaml')


def SanDiego():
    """
    Gas using the UC San Diego combustion mechanism.

    See http://web.eng.ucsd.edu/mae/groups/combustion/mechanism.html.
    """
    return ct.Solution('SanDiego.yaml')


def MethaneAir(phi=1.0):
    """
    Mixture of methane and air at the given equivalence ratio,
    at 298.15 K and 1 atm, using the GRI 3.0 mechanism.
    """
    return FuelAir('CH4', phi=phi)


def FuelAir(fuel, phi=1.0, mech=DEFAULT_MECH, T=298.15, P=ct.one_atm,
            oxidizer="O2:0.21, N2:0.79"):
    """
    Mixture of ``fuel`` and air at equivalence ratio ``phi``, at ``T`` [K]
    and ``P`` [Pa], using mechanism ``mech``. ``fuel`` is a species name
    or a blend such as ``'CH4:0.9, H2:0.1'``. Cantera's
    ``set_equivalence_ratio()`` works out the oxygen balance.
    """
    sol = ct.Solution(mech)
    sol.TP = T, P
    sol.set_equivalence_ratio(phi, fuel, oxidizer)
    return sol


def HumidAir(rel_humidity=0.6, T=300.0, P=ct.one_atm, mech=DEFAULT_MECH):
    """
    Air with water vapor at relative humidity ``rel_humidity`` (0 to 1),
    at ``T`` [K] and ``P`` [Pa], using mechanism ``mech``. The water mole
    fraction is ``rel_humidity * P_sat(T) / P``, with the saturation
    pressure from Cantera's ``ct.Water()`` pure-fluid model.
    """
    if not 0.0 <= rel_humidity <= 1.0:
        raise ValueError("HumidAir: rel_humidity must be between 0 and 1")
    water = ct.Water()
    water.TQ = T, 0.0
    x_h2o = rel_humidity * water.P / P
    if x_h2o >= 1.0:
        raise ValueError("HumidAir: saturation pressure at T exceeds P")
    sol = ct.Solution(mech)
    sol.TPX = T, P, {'H2O': x_h2o, 'O2': 0.21 * (1.0 - x_h2o), 'N2': 0.79 * (1.0 - x_h2o)}
    return sol
