import cantera as ct
import numpy as np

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
    * ``heat_loss=dict(h=..., area=..., T_wall=...)`` adds a wall with
      heat transfer coefficient ``h`` [W/m^2/K] and area [m^2] to a
      reservoir held at ``T_wall`` [K].

    Cantera's Reactor is implemented in Cython and populates its state
    from ``__cinit__`` using the first positional argument. To let
    callers omit ``contents`` and still get a valid reactor, both
    ``__new__`` and ``__init__`` fall back to Air() when needed.
    """

    def __new__(cls, contents=None, *args, **kwargs):
        return ct.Reactor.__new__(cls, _default_contents(contents))

    def __init__(self, contents=None, params=None, heat_loss=None, **kwargs):
        self.params = params if params is not None else {}
        self.problemSetup()
        super().__init__(_default_contents(contents), **kwargs)
        if heat_loss is not None:
            self.add_heat_loss(**heat_loss)

    def add_heat_loss(self, h, area, T_wall):
        """
        Add a wall with heat transfer coefficient ``h`` [W/m^2/K] and
        ``area`` [m^2] between this reactor and a reservoir at ``T_wall`` [K].
        """
        phase = _phase(self)
        wall_gas = ct.Solution(thermo=phase.thermo_model, species=phase.species())
        wall_gas.TPX = T_wall, phase.P, phase.X
        self.heat_loss_env = ct.Reservoir(wall_gas)
        self.heat_loss_wall = ct.Wall(self, self.heat_loss_env, A=area, U=h)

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

    def sensitivity_report(self, net, t_end, species='T', top=10):
        """
        Register every reaction of this reactor for sensitivity analysis,
        advance ``net`` to ``t_end``, and return the ``top`` reactions with
        the largest normalized sensitivity coefficients of ``species``
        (``'T'`` for temperature, or a species name), as a list of
        ``(equation, coefficient)`` pairs sorted by magnitude.

        Call this on a network that has not been advanced yet. For a
        constant-pressure reactor the temperature coefficients hold for
        any equation of state; for a constant-volume reactor they assume
        an ideal gas.
        """
        phase = _phase(self)
        for i in range(phase.n_reactions):
            self.add_sensitivity_reaction(i)
        net.advance(t_end)

        prefix = self.name + ': '
        names = [net.component_name(i) for i in range(net.n_vars)]
        rows = [i for i, n in enumerate(names) if n.startswith(prefix)]
        components = [names[i][len(prefix):] for i in rows]
        state = self.get_state()
        S = net.sensitivities()[rows]

        if species == 'T' and 'enthalpy' in components:
            # dh = cp dT + sum_k h_k dY_k at constant P, with h = H/m, for any equation of state
            D = S * state[:, None]
            m, H = state[0], state[1]
            h_k = phase.partial_molar_enthalpies / phase.molecular_weights
            dT = (D[1] / m - H / m**2 * D[0] - h_k @ D[2:]) / phase.cp_mass
            coeffs = dT / phase.T
        elif species == 'T':
            # dT = (du - sum_k u_k dY_k) / cv, with u = U/m, for an ideal gas
            D = S * state[:, None]
            m, U = state[0], state[2]
            u_k = phase.partial_molar_int_energies / phase.molecular_weights
            dT = (D[2] / m - U / m**2 * D[0] - u_k @ D[3:]) / phase.cv_mass
            coeffs = dT / phase.T
        else:
            coeffs = S[components.index(species)]

        order = np.argsort(-np.abs(coeffs))[:top]
        return [(phase.reaction(int(i)).equation, float(coeffs[i])) for i in order]
