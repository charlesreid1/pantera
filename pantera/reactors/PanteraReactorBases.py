import cantera as ct

from ..gases.BottledGases import Air


def _phase(reactor):
    """Return the reactor's phase object across Cantera 3.x versions."""
    # Cantera >= 3.2 renamed Reactor.thermo -> Reactor.phase
    return getattr(reactor, 'phase', None) or reactor.thermo


class PanteraReactor(ct.Reactor):
    """
    Cantera Reactor with a couple of ergonomic shortcuts on top:

    * ``r.P`` / ``r.X`` proxy through to the phase (Cantera's Reactor
      exposes ``r.T`` and ``r.Y`` directly but not ``r.P`` or ``r.X``).
    * ``r._contents`` returns the reactor phase (Cantera's own
      ``.contents`` accessor is gone in 3.x).
    * The constructor accepts a ``params`` dict for user-defined
      problem parameters and calls ``problemSetup()`` on them.
    """

    def __init__(self, contents=None, params=None, **kwargs):
        self.params = params if params is not None else {}
        self.problemSetup()

        if contents is None:
            contents = Air()

        super().__init__(contents, **kwargs)

    def problemSetup(self):
        """Hook for subclasses to validate/default self.params."""
        pass

    @property
    def P(self):
        return _phase(self).P

    @P.setter
    def P(self, newP):
        _phase(self).TP = _phase(self).T, newP

    @property
    def X(self):
        return _phase(self).X

    @X.setter
    def X(self, newX):
        _phase(self).X = newX

    @property
    def _contents(self):
        return _phase(self)

    def make_rxnpath(self, element, file_name, **options):
        """Write a reaction pathway diagram (graphviz .dot) for the current phase state."""
        rxnpath = ct.ReactionPathDiagram(self._contents, str(element))
        rxnpath.write_dot(file_name + ".dot")
