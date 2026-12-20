import cantera as ct

from ..gases.BottledGases import GRI30
from .PanteraReactorBases import PanteraReactor


class AutoignitionReactor(PanteraReactor, ct.ConstPressureReactor):
    """
    Constant-pressure adiabatic reactor with a flammable mixture,
    advanced in time until the mixture ignites. Cantera's
    ``ConstPressureReactor`` holds the pressure constant with no piston
    and makes no ideal-gas assumption: its state is mass, enthalpy, and
    mass fractions, and the gas's own equation of state gives T.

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

    def autoignition_time(self, t_max=1.0, net=None):
        """
        Step the reactor until dT/dt peaks and return the time of the
        peak, or ``None`` if the mixture has not ignited by ``t_max``.
        With no ``net``, the method builds a ``PanteraReactorNet``
        holding this reactor, with an absolute tolerance of 1e-18.

        The dT/dt peak counts only above 10 K over the starting temperature.
        The mixture counts as ignited once its temperature has risen
        400 K above the starting temperature and dT/dt has fallen below
        10% of its peak. A mixture that heats up by less than 400 K,
        such as a very lean one, returns ``None``.
        """
        if net is None:
            from ..configurations.PanteraConfigs import PanteraReactorNet
            net = PanteraReactorNet([self])
            # Radical mass fractions start near 1e-16; Cantera's default atol of 1e-15 can lose them
            net.atol = 1.0e-18

        T0 = self.T
        last = {'t': net.time, 'T': self.T}
        peak = {'t': None, 'dTdt': 0.0}

        def past_peak(r):
            dt = net.time - last['t']
            if dt > 0.0:
                dTdt = (r.T - last['T']) / dt
                # Skip the first 10 K: a start at a NASA polynomial's Tmid (often 1000 K)
                # jumps T by ~1e-4 K in a 1e-13 s first step, a false dT/dt peak
                if dTdt > peak['dTdt'] and r.T > T0 + 10.0:
                    peak['t'] = 0.5 * (net.time + last['t'])
                    peak['dTdt'] = dTdt
                last['t'], last['T'] = net.time, r.T
                return r.T > T0 + 400.0 and dTdt < 0.1 * peak['dTdt']
            return False

        if net.advance_until(past_peak, t_max, reactor=self) is None:
            return None
        return peak['t']
