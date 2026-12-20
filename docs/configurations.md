# Configurations

The `pantera.configurations` subpackage holds classes that wrap a Pantera reactor inside a `ct.ReactorNet`. You set up a configuration the way you set up a reactor, by passing a gas and options, and you solve the configuration the way you solve a reactor network, with `advance(t)`.

## `Configuration`

Cantera's usual pattern builds the reactor and the network separately:

```python
import cantera as ct

g = get_gas()                 # returns a Solution with TPX set
reactor = ct.Reactor(g)
net = ct.ReactorNet([reactor])
net.advance(0.01)
```

`Configuration` builds both in one step:

```python
import pantera as pt

g = get_gas()
cfg = pt.Configuration(contents=g)
cfg.advance(0.01)

print(cfg.T, cfg.P)           # forwards to the wrapped reactor
```

`Configuration` builds a `PanteraReactor` internally from the `contents` you pass and keeps the reactor as `cfg.r`. The properties `T`, `P`, `X`, `Y`, and `params` forward to that reactor.

To compose several reactors, inlets, and outlets, subclass `Configuration` and override `__init__` to build the reactors and flow devices. The subclass inherits the `ct.ReactorNet` integration methods.

## `PistonCylinderConfig`

`PistonCylinderConfig` wraps a `PistonCylinder` (reactor, wall, and environment reservoir) in place of a bare `PanteraReactor`.

Cantera's pattern for a piston-cylinder:

```python
import cantera as ct

g = get_gas()
reactor = ct.Reactor(g)
env = ct.Reservoir(g)
w = ct.Wall(reactor, env)
w.expansion_rate_coeff = 1.0e6
w.area = 1.0
net = ct.ReactorNet([reactor])
net.advance(0.01)
```

Pantera's pattern:

```python
import pantera as pt

g = pt.GRI30()
g.TPX = 1200, pt.one_atm, "CH4:1, O2:2, N2:7.52"

pc = pt.PistonCylinderConfig(contents=g)
pc.advance(0.01)
```

The pressure difference across the wall drives the volume change through the expansion coefficient `K` and wall area `A`:

```
dV/dt = K * A * (P_left - P_right)
```

`PistonCylinderConfig` accepts an `environment` gas for the reservoir side of the wall. See [Reactors](reactors.md) for the isobaric and isochoric piston variants.
