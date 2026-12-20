# The Pantera Library Layout

This describes the layout of the core source code of Pantera.

Pantera provides classes that interface with and extend Cantera classes,
plus a couple of small monkey-patches on `cantera.Solution`.

Sub-modules:

* Cantera monkey-patches — small helper methods on `cantera.Solution`
* [gases](gases/README.md) — bottled gases, composition utilities, gas mixing
* [reactors](reactors/README.md) — `PanteraReactor` and piston-cylinder subclasses
* [configurations](configurations/README.md) - reactor networks: the `PanteraReactorNet`
  base class, `SingleReactorNet` (one `PanteraReactor` inside a `ReactorNet`),
  `PistonCylinderNet`, and `StirredReactorNet`
* [mechanisms](mechanisms/README.md) and `mechanism_tools.py` - bundled YAML mechanisms,
  `list_mechanisms()`, `import_chemkin()`, and `subset_mechanism()`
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

`Solution` also gets:

* `adiabatic_flame_temperature()`: equilibrates a copy of the gas at constant
  enthalpy and pressure and returns the copy's temperature, leaving the gas unchanged.
* `set_state(T_C=..., P_atm=..., P_bar=..., P_psi=..., X=..., Y=...)`: sets the
  state from Celsius and atm, bar, or psi (pounds per square inch).
* a one-line `repr`, such as `<Solution gri30: 1200 K, 1.00 atm, N2 0.71, O2 0.19, CH4 0.10>`.

Also exposed in the `pantera` namespace: `pt.one_atm` / `pt.OneAtm` / `pt.one_bar`
/ `pt.OneBar` / `pt.one_psi` / `pt.OnePsi` aliases.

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

`AutoignitionReactor` is a `PanteraReactor` built on Cantera's `ConstPressureReactor`,
for constant-pressure autoignition studies with any equation of state. `autoignition_time()` steps the reactor until `dT/dt` peaks and returns
the time of the peak.

[Reactors README](reactors/README.md).

## Reactor networks (configurations submodule)

`PanteraReactorNet` is a `ct.ReactorNet` built from any list of reactors, kept as
`net.reactors`. Multi-reactor networks subclass `PanteraReactorNet`. The base class
adds `run(t_end, n_points)`, which returns a `ct.SolutionArray` time history, and
`advance_until(condition, t_max)`, which steps until `condition(reactor)` is true.

`SingleReactorNet` is a `PanteraReactorNet` that builds one `PanteraReactor` from the
gas you pass and keeps that reactor as `net.reactor`:

```python
import pantera as pt

g = pt.GRI30()
g.TPX = 1200, pt.one_atm, "CH4:1, O2:2, N2:7.52"

net = pt.SingleReactorNet(contents=g)
net.advance(0.01)
print(net.reactor.T, net.reactor.P)
```

`PistonCylinderNet` builds a `PistonCylinder` reactor (reactor, wall, and environment
reservoir) in place of a bare `PanteraReactor`. `StirredReactorNet` builds a stirred
reactor fed through a mass flow controller and drained through a pressure controller.

[Reactor networks README](configurations/README.md).

## Gases submodule

Bottled gases return fresh `ct.Solution` instances configured with a mechanism and
initial state:

```python
from pantera.gases import *

ready_to_ignite = MethaneAir(phi=0.5)
```

`FuelAir(fuel, phi)` covers any fuel or fuel blend, and `HumidAir(rel_humidity)`
adds water vapor to air. Plus composition-format converters (vector ↔ dict ↔ string),
`mix()`, which mixes several solutions while conserving enthalpy, and the older
`getGasMixture()` helper.

[Gases README](gases/README.md).

## Namespaces

Pantera imports Cantera as `ct` internally. When using both together:

```python
import cantera as ct
import pantera as pt
```
