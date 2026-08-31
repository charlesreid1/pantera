# Piston Cylinder (PC) Reactors

A piston-cylinder system is a reactor separated from an environment reservoir
by a movable wall (the piston). The wall's expansion coefficient K, its area A,
and the pressure difference across it determine how the reactor volume changes
in time:

```
dV/dt = K * A * (P_left - P_right)
```

## Initialization

Because piston cylinders are single-reactor systems, they naturally mix reactor
initialization with reactor-network solving. `PistonCylinderConfig` collapses
that into one interface: construct it like a reactor, advance it like a network.

### Cantera's approach

Create a reactor, create a reactor network, install a wall, set wall
parameters:

```python
import cantera as ct

g = get_gas()                    # Solution with TPX set
ctreactor = ct.Reactor(g)
env = ct.Reservoir(g)
w = ct.Wall(ctreactor, env)
w.expansion_rate_coeff = 1.0e6
w.area = 1.0
net = ct.ReactorNet([ctreactor])
net.advance(0.01)
```

### Pantera's approach

```python
import pantera as pt

g = get_gas()
pc = pt.PistonCylinderConfig(contents=g)
pc.advance(0.01)
```

## Piston variants

### `IsobaricPC` — weightless piston

Constant-pressure operation requires a large expansion coefficient so the wall
responds instantly to pressure differences:

```
K = 1.0e6
```

Constructed automatically by `pt.IsobaricPC()` or via
`pt.PistonCylinderConfig` if you swap the wrapped reactor to `IsobaricPC`.

### `IsochoricPC` — rigid piston

Constant-volume operation, expansion coefficient set to zero:

```
K = 0
```

## Energy handling

Pantera reactors accept Cantera's `energy` kwarg:

```python
import pantera as pt

g = pt.Solution('gri30.yaml')
g.TPX = 898.15, pt.one_atm, "C2H6:1.0, O2:4.0"

adiabatic = pt.IsobaricPC(contents=g, energy='on')
isothermal = pt.IsobaricPC(contents=g, energy='off')
```

Same knob is available on `IsochoricPC`.
