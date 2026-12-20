import cantera as ct
import numpy as np

# Aliases so `pt.one_atm` / `pt.OneAtm` work in the pantera namespace.
one_atm = ct.one_atm
OneAtm = ct.one_atm
one_bar = 1.0e5
OneBar = one_bar
one_psi = 6894.757293168361
OnePsi = one_psi


def mole_fraction(self, speciesName):
    X = self[speciesName].X
    if len(X) > 1:
        return X
    return X[0]


def mass_fraction(self, speciesName):
    Y = self[speciesName].Y
    if len(Y) > 1:
        return Y
    return Y[0]


def adiabatic_flame_temperature(self):
    """
    Return the adiabatic flame temperature in kelvin: the temperature
    after equilibrating a copy of the gas at constant enthalpy and pressure.
    The original gas keeps its state.
    """
    burned = ct.Solution(thermo=self.thermo_model, species=self.species(),
                         name=self.name)
    burned.TPY = self.TPY
    burned.equilibrate('HP')
    return burned.T


def set_state(self, T_C=None, P_atm=None, P_bar=None, P_psi=None, X=None, Y=None):
    """
    Set the state from engineering units: temperature in Celsius and
    pressure in atm, bar, or psi (pounds per square inch).
    An omitted temperature or pressure keeps its current value.
    X or Y, if given, sets the composition as mole or mass fractions.
    """
    pressures = [p for p in (P_atm, P_bar, P_psi) if p is not None]
    if len(pressures) > 1:
        raise ValueError("set_state takes at most one of P_atm, P_bar, P_psi")
    if X is not None and Y is not None:
        raise ValueError("set_state takes at most one of X, Y")

    T = self.T if T_C is None else T_C + 273.15
    if P_atm is not None:
        P = P_atm * one_atm
    elif P_bar is not None:
        P = P_bar * one_bar
    elif P_psi is not None:
        P = P_psi * one_psi
    else:
        P = self.P

    if X is not None:
        self.TPX = T, P, X
    elif Y is not None:
        self.TPY = T, P, Y
    else:
        self.TP = T, P


def solution_repr(self, top=3):
    """
    One-line summary: mechanism name, temperature, pressure in atm,
    and the species with the largest mole fractions.
    """
    name = self.name or self.source
    order = np.argsort(self.X)[::-1][:top]
    species = ", ".join("%s %0.2f" % (self.species_name(k), self.X[k])
                        for k in order if self.X[k] > 0)
    return "<%s %s: %0.0f K, %0.2f atm, %s>" % (
        type(self).__name__, name, self.T, self.P / one_atm, species)


ct.Solution.mole_fraction = mole_fraction
ct.Solution.mass_fraction = mass_fraction
ct.Solution.adiabatic_flame_temperature = adiabatic_flame_temperature
ct.Solution.set_state = set_state
ct.Solution.__repr__ = solution_repr
