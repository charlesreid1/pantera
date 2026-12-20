import cantera as ct

from ..reactors.PanteraReactorBases import PanteraReactor


class SingleReactorNet(ct.ReactorNet):
    """
    A ``cantera.ReactorNet`` that builds one ``PanteraReactor`` from the
    gas you pass and keeps that reactor as ``net.reactor``.

    Initialize it like a reactor; advance()/solve() it like a reactor
    network. ``T``, ``P``, ``X``, ``Y``, and ``params`` read and write
    the reactor's values. Subclasses with multiple reactors or flow
    devices override __init__.
    """

    def __init__(self, contents=None, params=None, **kwargs):
        self.reactor = PanteraReactor(contents=contents, params=params, **kwargs)
        super().__init__([self.reactor])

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
