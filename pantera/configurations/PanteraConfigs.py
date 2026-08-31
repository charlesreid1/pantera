import cantera as ct

from ..reactors.PanteraReactorBases import PanteraReactor


class Configuration(ct.ReactorNet):
    """
    Reactor network that wraps a single reactor.

    Initialize it like a reactor; advance()/solve() it like a
    reactor network. Subclasses with multiple reactors / flow
    devices override __init__.
    """

    def __init__(self, contents=None, params=None, **kwargs):
        self.r = PanteraReactor(contents=contents, params=params, **kwargs)
        super().__init__([self.r])

    @property
    def P(self):
        return self.r.P

    @P.setter
    def P(self, newP):
        self.r.P = newP

    @property
    def T(self):
        return self.r.T

    @T.setter
    def T(self, newT):
        self.r.T = newT

    @property
    def Y(self):
        return self.r.Y

    @Y.setter
    def Y(self, newY):
        self.r.Y = newY

    @property
    def X(self):
        return self.r.X

    @X.setter
    def X(self, newX):
        self.r.X = newX

    @property
    def params(self):
        return self.r.params

    @property
    def _contents(self):
        return self.r._contents
