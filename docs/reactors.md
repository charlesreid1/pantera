# Reactors

The `pantera.reactors` subpackage holds reactor classes that extend Cantera's `ct.Reactor`.

## Reactors and reactor networks

Cantera separates `Reactor` and `ReactorNet`. A reactor supplies the source terms for a set of ordinary differential equations (ODEs). Adding reactors, inlets, and outlets to a `ReactorNet` builds the full equation set, and the `ReactorNet` is the ODE integrator you call `advance(t)` on.

Pantera reactors inherit from `ct.Reactor`, so a Pantera reactor works anywhere Cantera accepts a reactor. Most modeling work happens at the network level, which Pantera builds with [`SingleReactorNet` and `PistonCylinderNet`](reactor-networks.md).

## `PanteraReactor`

`PanteraReactor` is a `ct.Reactor` subclass with three additions:

- `r.P` and `r.X` properties. Cantera's reactor exposes `r.T` and `r.Y` directly, but pressure and mole fractions normally go through the reactor's phase object.
- `r._contents`, which returns the reactor's phase object.
- A `params` dict for user-defined problem parameters, plus a `problemSetup()` hook that subclasses override to validate or fill in defaults.

```python
import pantera as pt

# With no contents, the reactor holds Air() at 298.15 K and 1 atm.
pr = pt.PanteraReactor()

# With a gas and user parameters:
g = pt.GRI30()
g.TPX = 898.15, pt.one_atm, "C2H6:1.0, O2:4.0"
pr = pt.PanteraReactor(g, params={'aidt_target': 1e-3})
```

`make_rxnpath(element, file_name)` writes a reaction pathway diagram for one element as a Graphviz `.dot` file.

## Piston-cylinder reactors

A piston-cylinder reactor is a reactor plus a `ct.Wall` (the piston) and an environment `ct.Reservoir`. The wall's expansion coefficient `K` sets how fast the reactor volume responds to pressure differences:

```
dV/dt = K * A * (P_left - P_right)
```

- `PistonCylinder` (alias `PC`): the base class, with no wall parameters set. With no `environment` argument, the environment is air at the reactor's temperature and pressure.
- `IsobaricPC`: a weightless piston with a large expansion coefficient (`K = 1e6`), which holds the reactor at constant pressure.
- `IsochoricPC`: a rigid piston with `K = 0`, which holds the reactor at constant volume.

```python
import pantera as pt

g = pt.GRI30()
g.TPX = 1200, pt.one_atm, "CH4:1, O2:2, N2:7.52"

constant_p = pt.IsobaricPC(contents=g)
constant_v = pt.IsochoricPC(contents=g)
```

## `AutoignitionReactor`

`AutoignitionReactor` is an `IsobaricPC` for constant-pressure autoignition studies. The autoignition delay time is the time at which `dT/dt` peaks. The constructor reads an initial composition from `params['X']` or `params['Y']`.

!!! note
    `AutoignitionReactor.autoignition_time()` is a stub and returns `None`.

## Adiabatic and isothermal reactors

A Pantera reactor passes Cantera's `energy` keyword through its constructor:

```python
import pantera as pt

g = pt.Solution('gri30.yaml')
g.TPX = 898.15, pt.one_atm, "C2H6:1.0, O2:4.0"

adiabatic = pt.PanteraReactor(g, energy='on')
isothermal = pt.PanteraReactor(g, energy='off')
```

Or set `energy_enabled` after construction:

```python
pr = pt.PanteraReactor(g)
pr.energy_enabled = False   # isothermal
```
