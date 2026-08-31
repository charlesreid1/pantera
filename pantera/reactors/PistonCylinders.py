import cantera as ct

from ..gases.BottledGases import Air
from .PanteraReactorBases import PanteraReactor


class PistonCylinder(PanteraReactor):
    """
    Generic piston-cylinder system: a reactor plus a wall (the piston)
    against a reservoir (the environment).
    """

    def __init__(self, contents=None, environment=None, params=None, **kwargs):
        super().__init__(contents, params, **kwargs)

        if environment is None:
            environment = Air()
            environment.TPX = self.T, self.P, "N2:0.79,O2:0.21"
        self.env = ct.Reservoir(environment)

        self.w = ct.Wall(self, self.env)


# For convenience:
PC = PistonCylinder


class IsobaricPC(PC):
    """Isobaric piston-cylinder (weightless piston)."""

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        # dV/dt = K A (P_1 - P_2)
        self.w.expansion_rate_coeff = 1.0e6
        self.w.area = 1.0


class IsochoricPC(PC):
    """Isochoric piston-cylinder (very heavy piston)."""

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.w.expansion_rate_coeff = 0.0
        self.w.area = 1.0
