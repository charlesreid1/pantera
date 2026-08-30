import cantera as ct

# Aliases so `pt.one_atm` / `pt.OneAtm` work in the pantera namespace.
one_atm = ct.one_atm
OneAtm = ct.one_atm
one_bar = 1.0e5
OneBar = one_bar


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


ct.Solution.mole_fraction = mole_fraction
ct.Solution.mass_fraction = mass_fraction
