# Pantera: A Toolbox for Cantera in Python

Pantera is a toolbox for using and extending [Cantera](https://cantera.org/) with Python.

Pantera is beta software. Pantera is _not_ a finished product!

## What is Cantera?

Cantera is an object-oriented toolkit for chemical kinetics.

It handles all sorts of thermochemistry stuff — everything from physical properties
to reaction rates to reactors and ordinary differential equation integrators.

Link: [Cantera project home](https://cantera.org/)

## What is Pantera?

Pantera (yes, like the metal band) is a set of programmer tools for people using Cantera in Python.

Cantera is an extremely useful library. This Python module makes it even more useful, by
providing some functionality commonly used in engineering calculations, and by giving you
ideas about how you can extend Cantera for your own uses.

# Installing Pantera

Pantera targets Python 3.9+ and Cantera 3.0+.

## Dependencies

Required:
* cantera >= 3.0
* numpy

## Installing

Install with pip:

```
pip install -e .
```

Then import pantera like any other library:

```python
import pantera as pt
```

# Quickstart

Grab a bottled gas, drop it into a piston-cylinder reactor network, advance in time:

```python
import pantera as pt

g = pt.MethaneAir(phi=1.0)          # stoichiometric CH4/air at 1 atm, 298.15 K
g.TP = 1200, pt.one_atm             # heat it up so it will ignite

net = pt.PistonCylinderNet(contents=g)
net.advance(0.01)                   # integrate 10 ms

print(net.reactor.T, net.reactor.P) # post-ignition state
```

Ships mechanisms (in Cantera YAML format):

* `SanDiego.yaml` — UC San Diego combustion mechanism (Complete, 2014-02-17)
* `equilibrium.yaml` — equilibrium chemistry mechanism

`pt.list_mechanisms()` lists the bundled mechanisms, `pt.import_chemkin()` converts
a Chemkin mechanism into a per-user mechanism directory, and `pt.subset_mechanism()`
builds a mechanism from a subset of species.

# What's in the Pantera Library?

Sub-modules under [`pantera/`](pantera/README.md):

* **gases** — bottled gases (`Air`, `GRI30`, `SanDiego`, `MethaneAir`, `FuelAir`,
  `HumidAir`), composition utilities, and enthalpy-conserving gas mixing with `mix()`.
* **reactors** — `PanteraReactor` (extends `ct.Reactor` with `.P` / `.X` / `._contents`
  shortcuts and a params dict), `PistonCylinder` / `IsobaricPC` / `IsochoricPC`, and
  `AutoignitionReactor`.
* **configurations** - reactor networks: `PanteraReactorNet` (a `ReactorNet` built
  from any list of reactors), `SingleReactorNet` (builds one `PanteraReactor` and keeps
  that reactor as `net.reactor`), `PistonCylinderNet`, and `StirredReactorNet`.
* **exceptions** — Pantera exception hierarchy.

See the [core source README](pantera/README.md) for details on each submodule.

# Tests

The suite uses pytest.

```
pip install -e '.[test]'
pytest
```

Tests exercise the gases, bottled gases, reactors, reactor networks, and
autoignition-reactor code paths.
