from ..reactors.PistonCylinders import PistonCylinder
from .PanteraConfigs import PanteraReactorNet, SingleReactorNet


class PistonCylinderNet(SingleReactorNet):
    """
    A ``SingleReactorNet`` that builds one ``PistonCylinder`` reactor
    (reactor + wall + environment reservoir) from the gas you pass and
    keeps that reactor as ``net.reactor``. The network integrates the
    reactor and holds the environment reservoir fixed.
    """

    def __init__(self, contents=None, environment=None, params=None, **kwargs):
        self.reactor = PistonCylinder(
            contents=contents,
            environment=environment,
            params=params,
            **kwargs,
        )
        PanteraReactorNet.__init__(self, [self.reactor])


PistonCylinderConfig = PistonCylinderNet
