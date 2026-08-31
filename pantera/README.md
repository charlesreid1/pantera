# The Pantera Library Layout

This describes the layout of the core source code of Pantera.

Pantera provides classes that interface with and extend Cantera classes,
plus a couple of small monkey-patches on `cantera.Solution`.

Sub-modules:

* Cantera monkey-patches — small helper methods on `cantera.Solution`
* [gases](gases/README.md) — bottled gases, composition utilities, gas mixing
* [reactors](reactors/README.md) — `PanteraReactor` and piston-cylinder subclasses
* [configurations](configurations/README.md) — `Configuration` (reactor + `ReactorNet`
  wrapper) and `PistonCylinderConfig`
* exceptions — Pantera exception hierarchy
* engineering — currently empty; placeholder for future applied-engineering code

## Cantera monkey-patches

`Solution` gets `mole_fraction()` / `mass_fraction()` helpers so you can pull
per-species fractions without the `sol[names].X` indexing dance:

```python
speciesName = ['CH4', 'O2']
Xs = my_solution.mole_fraction(speciesName)   # instead of my_solution[speciesName].X
Ys = my_solution.mass_fraction(speciesName)
```

Works for a single species name or a list.

Also exposed in the `pantera` namespace: `pt.one_atm` / `pt.OneAtm` / `pt.one_bar`
/ `pt.OneBar` aliases.

## Reactors submodule

`PanteraReactor` is a `ct.Reactor` subclass with three additions:

* `r.P` and `r.X` properties (modern Cantera exposes `r.T` and `r.Y` directly,
  but not `r.P` or `r.X` — those go through the phase).
* `r._contents` — the reactor's phase object.
* A `params` dict for user-defined problem parameters, with a `problemSetup()`
  hook subclasses override.

```python
from pantera import *

pr = PanteraReactor()                                    # Air() by default
pr2 = PanteraReactor(GRI30(), params={'aidt_target': 1e-3})
```

Piston-cylinder subclasses: `PistonCylinder` (`PC`), `IsobaricPC` (weightless
piston, `dV/dt = KA·ΔP` with large `K`), `IsochoricPC` (rigid piston, `K = 0`).

`AutoignitionReactor` is an `IsobaricPC` intended for constant-pressure autoignition
studies. Constructor works; `autoignition_time()` is still a stub.

[Reactors README](reactors/README.md).

## Configurations submodule

`Configuration` wraps a single reactor inside a `ct.ReactorNet`, so you initialize it
like a reactor and advance it like a network:

```python
import pantera as pt

g = pt.GRI30()
g.TPX = 1200, pt.one_atm, "CH4:1, O2:2, N2:7.52"

cfg = pt.Configuration(contents=g)
cfg.advance(0.01)
print(cfg.T, cfg.P)
```

`PistonCylinderConfig` is the same idea but the wrapped reactor is a `PistonCylinder`
(reactor + wall + environment reservoir).

[Configurations README](configurations/README.md).

## Gases submodule

Bottled gases return fresh `ct.Solution` instances configured with a mechanism and
initial state:

```python
from pantera.gases import *

ready_to_ignite = MethaneAir(phi=0.5)
```

Plus composition-format converters (vector ↔ dict ↔ string) and a `getGasMixture()`
helper that mixes several solutions at specified mole fractions.

[Gases README](gases/README.md).

## Namespaces

Pantera imports Cantera as `ct` internally. When using both together:

```python
import cantera as ct
import pantera as pt
```
