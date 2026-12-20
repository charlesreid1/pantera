# Reactor Networks

`SingleReactorNet` is a `cantera.ReactorNet` that builds one `PanteraReactor` from the gas you pass and keeps that reactor as `net.reactor`. The `pantera.configurations` subpackage holds `SingleReactorNet` and `PistonCylinderNet`, which let you set up a reactor network in one call, by passing a gas and options, and then solve the network with `advance(t)`.

```mermaid
flowchart LR
    gas["gas (cantera.Solution)"]
    subgraph net["SingleReactorNet"]
        direction LR
        reactor["net.reactor (PanteraReactor)"] --> rn["cantera.ReactorNet integrator"]
    end
    gas --> reactor
```

## `SingleReactorNet`

```python
import pantera as pt

g = pt.GRI30()
g.TPX = 1200, pt.one_atm, "CH4:1, O2:2, N2:7.52"

net = pt.SingleReactorNet(contents=g)   # builds PanteraReactor(g) + ReactorNet([reactor])
net.advance(0.01)                       # ReactorNet method
print(net.reactor.T)                    # the PanteraReactor inside the network
print(net.T)                            # shortcut that reads net.reactor.T
```

The properties `T`, `P`, `X`, `Y`, and `params` on the network read and write the values of `net.reactor`. Every `cantera.ReactorNet` method, such as `advance()`, `step()`, and `time`, works on the network, because `SingleReactorNet` subclasses `cantera.ReactorNet`.

Cantera's own pattern builds the reactor and the network in two steps, and `SingleReactorNet` does both steps for you:

```python
import cantera as ct

reactor = ct.Reactor(g)
net = ct.ReactorNet([reactor])
net.advance(0.01)
```

To build a network of several reactors, inlets, and outlets, subclass `SingleReactorNet` and override `__init__` to build the reactors and flow devices. The subclass inherits the `cantera.ReactorNet` integration methods.

## `PistonCylinderNet`

`PistonCylinderNet` builds a `PistonCylinder` reactor (a reactor, a piston wall, and an environment reservoir) in place of a bare `PanteraReactor`, and keeps that reactor as `net.reactor`.

```python
import pantera as pt

g = pt.GRI30()
g.TPX = 1200, pt.one_atm, "CH4:1, O2:2, N2:7.52"

net = pt.PistonCylinderNet(contents=g)
net.advance(0.01)
print(net.reactor.T, net.reactor.P)
```

Cantera's pattern for the same piston-cylinder:

```python
import cantera as ct

reactor = ct.Reactor(g)
env = ct.Reservoir(g)
w = ct.Wall(reactor, env)
w.expansion_rate_coeff = 1.0e6
w.area = 1.0
net = ct.ReactorNet([reactor])
net.advance(0.01)
```

The pressure difference across the wall drives the volume change through the expansion coefficient `K` and wall area `A`:

```
dV/dt = K * A * (P_left - P_right)
```

`PistonCylinderNet` accepts an `environment` gas for the reservoir side of the wall. See [Reactors](reactors.md) for the isobaric and isochoric piston variants.
