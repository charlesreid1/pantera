import cantera as ct

from ..reactors.PistonCylinders import PistonCylinder
from .PanteraConfigs import Configuration


class PistonCylinderConfig(Configuration):
    """
    Reactor network wrapping a single PistonCylinder reactor.

    Same interface as Configuration but the underlying reactor is a
    piston-cylinder (reactor + wall + environment reservoir) instead
    of a bare PanteraReactor.
    """

    def __init__(self, contents=None, environment=None, params=None, **kwargs):
        self.r = PistonCylinder(
            contents=contents,
            environment=environment,
            params=params,
            **kwargs,
        )
        ct.ReactorNet.__init__(self, [self.r])
