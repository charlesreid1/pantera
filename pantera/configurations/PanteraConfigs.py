import cantera as ct
import numpy as np

from ..reactors.PanteraReactorBases import PanteraReactor


class PanteraReactorNet(ct.ReactorNet):
    """
    A ``cantera.ReactorNet`` built from any list of reactors, which the
    network keeps as ``net.reactors``. Multi-reactor networks subclass
    this class: ``__init__`` builds the reactors, walls, and flow
    devices, then passes the reactors to ``super().__init__()``.

    ``run()`` records a time history and ``advance_until()`` integrates
    until a condition holds. Both act on ``net.reactors[0]`` unless a
    ``reactor`` argument names another reactor.
    """

    def __init__(self, reactors):
        super().__init__(list(reactors))

    def _pick(self, reactor):
        return self.reactors[0] if reactor is None else reactor

    def run(self, t_end, n_points=200, reactor=None):
        """
        Advance the network to ``t_end``, saving the reactor state at
        ``n_points`` evenly spaced times from the current time to
        ``t_end``. Return a ``cantera.SolutionArray`` with the saved
        states and their times in the extra column ``t``.
        """
        r = self._pick(reactor)
        phase = r.phase if hasattr(r, 'phase') else r.thermo
        states = ct.SolutionArray(phase, extra=['t'])
        for t in np.linspace(self.time, t_end, n_points):
            if t > self.time:
                self.advance(t)
            states.append(phase.state, t=self.time)
        return states

    def advance_until(self, condition, t_max, reactor=None):
        """
        Step the network until ``condition(reactor)`` returns true, and
        return the network time at that step. Return ``None`` if the
        network reaches ``t_max`` first.
        """
        r = self._pick(reactor)
        while self.time < t_max:
            self.step()
            if condition(r):
                return self.time
        return None


class SingleReactorNet(PanteraReactorNet):
    """
    A ``PanteraReactorNet`` that builds one ``PanteraReactor`` from the
    gas you pass and keeps that reactor as ``net.reactor``.

    Initialize it like a reactor; advance()/solve() it like a reactor
    network. ``T``, ``P``, ``X``, ``Y``, and ``params`` read and write
    the reactor's values.
    """

    def __init__(self, contents=None, params=None, **kwargs):
        self.reactor = PanteraReactor(contents=contents, params=params, **kwargs)
        super().__init__([self.reactor])

    def _pick(self, reactor):
        return self.reactor if reactor is None else reactor

    @property
    def r(self):
        return self.reactor

    @property
    def P(self):
        return self.reactor.P

    @P.setter
    def P(self, newP):
        self.reactor.P = newP

    @property
    def T(self):
        return self.reactor.T

    @T.setter
    def T(self, newT):
        self.reactor.T = newT

    @property
    def Y(self):
        return self.reactor.Y

    @Y.setter
    def Y(self, newY):
        self.reactor.Y = newY

    @property
    def X(self):
        return self.reactor.X

    @X.setter
    def X(self, newX):
        self.reactor.X = newX

    @property
    def params(self):
        return self.reactor.params

    @property
    def _contents(self):
        return self.reactor._contents


Configuration = SingleReactorNet
