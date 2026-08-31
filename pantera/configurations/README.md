# Configurations Submodule

Classes that wrap a Pantera reactor inside a `ct.ReactorNet`.

Configurations exist because users want to initialize their system the way they
initialize reactors — insert a gas, pass options — but solve it the way they
solve a reactor network, with an `advance(t)` call. `Configuration` handles both.

You can extend `Configuration` to compose multiple reactors, inlets, outlets,
etc. Override `__init__` to set up your reactors and flow devices; the
underlying `ct.ReactorNet` behavior is inherited.

## How to use Configurations

Cantera's usual pattern:

```python
import cantera as ct

g = get_gas()  # returns a Solution with TPX set
ctreactor = ct.Reactor(g)
ctnet = ct.ReactorNet([ctreactor])
ctnet.advance(0.01)
```

Pantera collapses reactor + network construction into one step:

```python
import pantera as pt

g = get_gas()
cfg = pt.Configuration(contents=g)
cfg.advance(0.01)

print(cfg.T, cfg.P)   # forwards to the wrapped reactor
```

`Configuration` builds its own `PanteraReactor` internally from the `contents`
you pass — you don't need to construct a reactor first.

## Piston Cylinder Configurations

`PistonCylinderConfig` wraps a `PistonCylinder` (reactor + wall + environment
reservoir) instead of a bare reactor. The pressure difference across the wall
drives volume change through an expansion coefficient K:

```
dV/dt = K * A * (P_left - P_right)
```

```python
import pantera as pt

g = pt.GRI30()
g.TPX = 1200, pt.one_atm, "CH4:1, O2:2, N2:7.52"

pc = pt.PistonCylinderConfig(contents=g)
pc.advance(0.01)
```

[More on piston-cylinder systems](PC.md).
