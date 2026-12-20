# Reactors Submodule

Classes that extend Cantera reactors.

```python
import pantera as pt

pr = pt.PanteraReactor()
```

Most modeling work happens at the reactor-network level, which Pantera builds with
[`PanteraReactorNet` and its subclasses](../configurations/README.md).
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

`ct.Reactor` subclass with these additions:

* `r.P` and `r.X` properties. Modern Cantera exposes `r.T` and `r.Y` directly on
  the reactor, but not `r.P` or `r.X` — those normally go through the phase.
* `r._contents` — the reactor's phase object.
* A `params` dict for user-defined problem parameters, plus a `problemSetup()`
  hook subclasses override.
* `heat_loss=dict(h=..., area=..., T_wall=...)`: a wall with heat transfer
  coefficient `h` (W/m^2/K) to a reservoir at `T_wall`, so the reactor loses
  heat in proportion to its temperature difference from the wall.
* `r.sensitivity_report(net, t_end, species='T', top=10)`: registers every
  reaction for sensitivity analysis, advances `net` to `t_end`, and returns the
  `top` reactions with the largest normalized sensitivity coefficients as
  `(equation, coefficient)` pairs.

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
* `CompressionPC`: piston driven by a volume-versus-time function, for
  engine compression strokes and rapid compression machines:
  `pt.CompressionPC(contents=g, volume=lambda t: ...)`.

See [Piston Cylinder details](../configurations/PC.md).

### `AutoignitionReactor`

A `PanteraReactor` built on Cantera's `ConstPressureReactor`, for
constant-pressure autoignition studies with any equation of state.
`autoignition_time(t_max=1.0)` steps the reactor until `dT/dt` peaks and returns
the time of the peak, or `None` if the mixture has not ignited by `t_max`.
The mixture counts as ignited once its temperature has risen 400 K and `dT/dt`
has fallen below 10% of its peak; a mixture that heats up by less than 400 K
returns `None`.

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
