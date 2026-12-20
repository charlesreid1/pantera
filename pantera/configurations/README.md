# Reactor Networks (configurations submodule)

`SingleReactorNet` is a `cantera.ReactorNet` that builds one `PanteraReactor` from
the gas you pass and keeps that reactor as `net.reactor`. You set up the network in
one call, by passing a gas and options, and then solve the network with `advance(t)`.

To build a network of several reactors, inlets, and outlets, subclass
`SingleReactorNet` and override `__init__` to build the reactors and flow devices.
The subclass inherits the `cantera.ReactorNet` integration methods.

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
