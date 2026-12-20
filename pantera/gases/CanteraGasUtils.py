"""
Gas mixing: combine several Cantera gas objects of different states and
compositions, in given proportions, into one gas object.

Each gas must share a common mechanism file so that the final mixture
shares species.

Charles Reid, August 2013.
"""
import cantera as ct
from numpy import *

from .CanteraCompositionUtils import *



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



def mix(gases, amounts, basis='mole', P=None):
    """
    Mix ``gases`` in the given ``amounts`` (kmol for ``basis='mole'``,
    kg for ``basis='mass'``) and return the mixture as a new
    ``cantera.Solution`` with the first gas's species and reactions.

    The mixture conserves total mass and enthalpy, through Cantera
    ``ct.Quantity`` objects added at constant enthalpy and pressure, so the
    mixture temperature is exact even when the input temperatures differ
    widely. The mixture pressure is ``P`` [Pa], or the mole-weighted mean of
    the input pressures. Each gas moves to that pressure before mixing,
    which leaves its enthalpy unchanged for an ideal gas.
    """
    if basis not in ('mole', 'mass'):
        raise ValueError("mix: basis must be 'mole' or 'mass'")
    first = gases[0]
    if any([g.species_names != first.species_names for g in gases]):
        raise ValueError("mix: all gases must have the same species")

    if P is None:
        moles = [a if basis == 'mole' else a / g.mean_molecular_weight
                 for g, a in zip(gases, amounts)]
        P = sum([n * g.P for n, g in zip(moles, gases)]) / sum(moles)

    out = ct.Solution(thermo=first.thermo_model, kinetics=first.kinetics_model,
                      transport_model=first.transport_model, species=first.species(),
                      reactions=first.reactions(), name=first.name)
    total = None
    for g, a in zip(gases, amounts):
        out.TPY = g.T, P, g.Y
        q = ct.Quantity(out, constant='HP', **({'moles': a} if basis == 'mole' else {'mass': a}))
        total = q if total is None else total + q
    out.state = total.state
    return out
