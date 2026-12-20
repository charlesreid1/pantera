# Reactors Submodule

Classes that extend Cantera reactors.

```python
import pantera as pt

pr = pt.PanteraReactor()
```

Most modeling work happens at the reactor-network level, which Pantera builds with
[`SingleReactorNet` and `PistonCylinderNet`](../configurations/README.md).
This submodule provides the reactor building blocks.

## Reactors and reactor networks

Cantera separates `Reactor` and `ReactorNet`. Reactors generate source terms for
a set of ODEs; adding reactors, inlets, and outlets to a `ReactorNet` composes
the full equation set. The `ReactorNet` is the ODE integrator you call
`advance(t)` on.

Pantera reactors inherit from `ct.Reactor`, so anywhere Cantera accepts a
reactor, Pantera reactors work too.

## What's in this submodule

### `PanteraReactor`

`ct.Reactor` subclass with three additions:

* `r.P` and `r.X` properties. Modern Cantera exposes `r.T` and `r.Y` directly on
  the reactor, but not `r.P` or `r.X` — those normally go through the phase.
* `r._contents` — the reactor's phase object.
* A `params` dict for user-defined problem parameters, plus a `problemSetup()`
  hook subclasses override.

```python
import pantera as pt

# No contents specified -> Air() at 298.15 K, 1 atm.
pr = pt.PanteraReactor()

# With a real gas + user params:
g = pt.GRI30()
g.TPX = 898.15, pt.one_atm, "C2H6:1.0, O2:4.0"
pr = pt.PanteraReactor(g, params={'aidt_target': 1e-3})
```

### Piston-cylinder reactors

Reactor plus a `ct.Wall` and an environment `ct.Reservoir`. The wall's
expansion coefficient controls how quickly the reactor volume responds to
pressure differences.

* `PistonCylinder` (`PC`) — base class. No wall parameters set.
* `IsobaricPC` — weightless piston, large expansion coefficient (`K = 1e6`).
* `IsochoricPC` — rigid piston, zero expansion coefficient.

See [Piston Cylinder details](../configurations/PC.md).

### `AutoignitionReactor`

`IsobaricPC` intended for constant-pressure autoignition studies. Constructor
is wired up; the `autoignition_time()` measurement method is a stub for future
work.

## Isothermal vs. adiabatic

A Pantera reactor is a Cantera reactor, so pass Cantera's `energy` kwarg
through the constructor:

```python
import pantera as pt

g = pt.Solution('gri30.yaml')
g.TPX = 898.15, pt.one_atm, "C2H6:1.0, O2:4.0"

adiabatic = pt.PanteraReactor(g, energy='on')
isothermal = pt.PanteraReactor(g, energy='off')
```

Or toggle after construction:

```python
pr = pt.PanteraReactor(g)
pr.energy_enabled = False   # isothermal
```
