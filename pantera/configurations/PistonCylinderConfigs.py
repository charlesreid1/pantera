import cantera as ct

from ..reactors.PistonCylinders import PistonCylinder
from .PanteraConfigs import SingleReactorNet


class PistonCylinderNet(SingleReactorNet):
    """
    A ``cantera.ReactorNet`` that builds one ``PistonCylinder`` reactor
    (reactor + wall + environment reservoir) from the gas you pass and
    keeps that reactor as ``net.reactor``.
    """

    def __init__(self, contents=None, environment=None, params=None, **kwargs):
        self.reactor = PistonCylinder(
            contents=contents,
            environment=environment,
            params=params,
            **kwargs,
        )
        ct.ReactorNet.__init__(self, [self.reactor])


PistonCylinderConfig = PistonCylinderNet
