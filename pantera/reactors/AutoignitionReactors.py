from ..gases.BottledGases import GRI30
from .PistonCylinders import IsobaricPC


class AutoignitionReactor(IsobaricPC):
    """
    Constant-pressure adiabatic reactor with a flammable mixture,
    advanced in time until the mixture ignites.

    Autoignition delay time is the time to reach maximum dT/dt:

        t_aidt = t | (dT/dt) = (dT/dt)_max
    """

    def __init__(self, contents=None, params=None, **kwargs):
        super().__init__(contents=contents, params=params, **kwargs)

        self.problem_setup()

        if contents is None:
            g = GRI30()
            if 'X' in self.__dict__:
                g.TPX = self.T, self.P, self.X
            elif 'Y' in self.__dict__:
                g.TPY = self.T, self.P, self.Y
            self.insert(g)

    def problem_setup(self):
        self.problem_setup_composition()
        self.problem_setup_pressure()
        self.problem_setup_temperature()

    def problem_setup_composition(self):
        if 'X' in self.params:
            self.X = self.params['X']
        elif 'Y' in self.params:
            self.Y = self.params['Y']

    def problem_setup_pressure(self):
        pass

    def problem_setup_temperature(self):
        pass

    def autoignition_time(self):
        # TODO: wrap solve(); compute dT/dt and d2T/dt2 at each step;
        # once d2T/dt2 goes negative, dT/dt has peaked -> aidt.
        pass
