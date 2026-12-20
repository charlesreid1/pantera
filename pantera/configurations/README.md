# Reactor Networks (configurations submodule)

Pantera reactor networks are subclasses of `cantera.ReactorNet` that build their
reactors, walls, and flow devices in one call:

* `PanteraReactorNet`: the base class. Takes any list of reactors and keeps the list
  as `net.reactors`.
* `SingleReactorNet`: builds one `PanteraReactor` and keeps that reactor as `net.reactor`.
* `PistonCylinderNet`: builds one `PistonCylinder` reactor.
* `StirredReactorNet`: builds one reactor with an inlet mass flow controller and an
  outlet pressure controller.

## `PanteraReactorNet`

To build a network of several reactors, subclass `PanteraReactorNet`: `__init__`
builds the reactors and the walls or flow devices that join the reactors, then
passes the reactor list to `super().__init__()`.

```python
import cantera as ct
import pantera as pt

class HotColdNet(pt.PanteraReactorNet):
    def __init__(self, hot, cold, U=500.0, area=1.0):
        self.hot = pt.PanteraReactor(hot)
        self.cold = pt.PanteraReactor(cold)
        self.wall = ct.Wall(self.hot, self.cold, A=area, U=U)
        super().__init__([self.hot, self.cold])
```

`net.run(t_end, n_points=200)` advances to `t_end` and returns a `ct.SolutionArray`
of reactor states with an extra time column `t`. `net.advance_until(condition, t_max)`
steps until `condition(reactor)` is true and returns the time, or `None` at `t_max`.
Both act on the first reactor, or on `net.reactor` in the single-reactor networks;
pass `reactor=` to pick a different reactor.

## `SingleReactorNet`

Cantera's usual pattern builds the reactor and the network in two steps:

```python
import cantera as ct

g = get_gas()  # returns a Solution with TPX set
reactor = ct.Reactor(g)
net = ct.ReactorNet([reactor])
net.advance(0.01)
```

`SingleReactorNet` does both steps in one call:

```python
import pantera as pt

g = get_gas()
net = pt.SingleReactorNet(contents=g)   # builds PanteraReactor(g) + ReactorNet([reactor])
net.advance(0.01)                       # ReactorNet method
print(net.reactor.T)                    # the reactor is still there
print(net.T)                            # shortcut that reads net.reactor.T
```

The properties `T`, `P`, `X`, `Y`, and `params` on the network read and write the
values of `net.reactor`.

## `PistonCylinderNet`

`PistonCylinderNet` builds a `PistonCylinder` reactor (reactor, wall, and
environment reservoir) in place of a bare `PanteraReactor`. The pressure difference
across the wall drives volume change through an expansion coefficient K:

```
dV/dt = K * A * (P_left - P_right)
```

```python
import pantera as pt

g = pt.GRI30()
g.TPX = 1200, pt.one_atm, "CH4:1, O2:2, N2:7.52"

net = pt.PistonCylinderNet(contents=g)
net.advance(0.01)
print(net.reactor.T, net.reactor.P)
```

[More on piston-cylinder systems](PC.md).

## `StirredReactorNet`

`StirredReactorNet` models a perfectly stirred reactor. A mass flow controller feeds `net.reactor` from the
`net.inlet` reservoir at `reactor.mass / residence_time`, and a pressure controller
drains the reactor into `net.exhaust` at the inlet pressure.

```python
import pantera as pt

inlet = pt.MethaneAir(phi=1.0)
burned = pt.MethaneAir(phi=1.0)
burned.equilibrate('HP')            # start the reactor lit

net = pt.StirredReactorNet(burned, inlet=inlet, residence_time=1e-3)
net.advance(0.05)
print(net.T)                        # about 2000 K
```
