import cantera as ct

from ..gases.BottledGases import Air


def _phase(reactor):
    """Return the reactor's phase object across Cantera 3.x versions."""
    # Cantera >= 3.2 renamed Reactor.thermo -> Reactor.phase
    return getattr(reactor, 'phase', None) or reactor.thermo


def _default_contents(contents):
    """Fall back to Air() when the caller doesn't supply reactor contents."""
    return Air() if contents is None else contents


class PanteraReactor(ct.Reactor):
    """
    Cantera Reactor with a couple of ergonomic shortcuts on top:

    * ``r.P`` / ``r.X`` proxy through to the phase (Cantera's Reactor
      exposes ``r.T`` and ``r.Y`` directly but not ``r.P`` or ``r.X``).
    * ``r._contents`` returns the reactor phase (Cantera's own
      ``.contents`` accessor is gone in 3.x).
    * The constructor accepts a ``params`` dict for user-defined
      problem parameters and calls ``problemSetup()`` on them.

    Cantera's Reactor is implemented in Cython and populates its state
    from ``__cinit__`` using the first positional argument. To let
    callers omit ``contents`` and still get a valid reactor, both
    ``__new__`` and ``__init__`` fall back to Air() when needed.
    """

    def __new__(cls, contents=None, *args, **kwargs):
        return ct.Reactor.__new__(cls, _default_contents(contents))

    def __init__(self, contents=None, params=None, **kwargs):
        self.params = params if params is not None else {}
        self.problemSetup()
        super().__init__(_default_contents(contents), **kwargs)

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
