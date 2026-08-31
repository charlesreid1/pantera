import cantera as ct

from .CanteraGasUtils import *

"""
==========================
Bottled Gases

Charles Reid
August 2013

==========================

This is a library of gases with various
mechanisms and compositions.
Inspired by Cantera's GRI30().
"""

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
    sol = ct.Solution('gri30.yaml')
    meth_air_stoich = 1.0 / 2.0
    nox = 1
    nmeth = phi * meth_air_stoich
    nn2 = (0.79 / 0.21) * nox
    composition = "CH4:%0.5f,O2:%0.5f,N2:%0.5f" % (nmeth, nox, nn2)
    sol.TPX = 298.15, ct.one_atm, composition
    return sol
