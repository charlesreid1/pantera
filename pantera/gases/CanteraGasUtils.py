import cantera as ct
from numpy import *

from .CanteraCompositionUtils import *

"""
=============================
Cantera Gas Utility Functions

Charles Reid
August 2013

=============================
It is often convenient to be able to
take multiple gas objects of various
compositions and mix them all together
in specified proportions.

Note that each gas must share a common mechanism file so that the final
mixture shares species.
"""


# =======================================
# Gas mixing:
# =======================================

def getGasMixture(gases, Xs, model_file=None, gas_phase_name=None):
    """
    Mix a list of gases at the given mole fractions into a single
    ct.Solution built from `model_file` / `gas_phase_name`.

    Composition is combined via a species dict. Temperature is derived
    from a constant-Cp mole-averaged mix (accurate when gas temperatures
    are close). Pressure is a mole-averaged mix.
    """

    if model_file is None or gas_phase_name is None:
        raise ValueError(
            "getGasMixture: model_file and gas_phase_name are required."
        )

    Xsarr = array(Xs)
    Xsnorm = Xsarr / sum(Xsarr)

    T, P, X = mixture_TPX(gases, Xsnorm)
    gas = ct.Solution(model_file, gas_phase_name)
    gas.TPX = T, P, X

    return gas


def mixture_TPX( gases, Xs):
    """
    Given a list of gases and their mole fractions,
    this returns the TPX info needed to create
    a Cantera Gas object that is
    a mixture of these gases.
    """

    # --------------
    # X

    mixture_d = {}

    for gas,wx_i in zip(gases,Xs):
        for sp in gas.species_names:
            mf = gas.mole_fraction(sp)
            if sp in mixture_d:
                mixture_d[sp] += wx_i * mf
            elif mf != 0.0:
                mixture_d[sp] = wx_i * mf
            else:
                pass

    mixture_s = convert_composition_dict_to_string(mixture_d)

    # --------------
    # H

    # Compute Tmix with molar heat capacities
    #
    # Define:
    # h_mix = C_pmix T_mix = ( sum_i n_i C_pi Ti )/( n_T )
    #
    # from which we get relationship:
    # T_mix = \sum_i [ (x_i C_pi )/( C_pmix ) ] T_i

    # first compute c_pmix
    cp_mix = 0
    for gas, wx_i in zip(gases,Xs):
        cp_mix += wx_i * gas.cp_mole

    # next compute T_mix
    T_mix = 0
    for gas, wx_i in zip(gases,Xs):
        coeff = ( wx_i * gas.cp_mole )/( cp_mix )
        T_mix += coeff * gas.T

    # --------------
    # P

    press = 0.0
    for gas,wx_i in zip(gases,Xs):
        press += wx_i * gas.P

    # -------------------
    # Return TPX

    return T_mix, press, mixture_s

