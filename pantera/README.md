# The Pantera Library Layout

This readme describes the layout of the core source code of Pantera.

Pantera provides classes that interface with and extend Cantera classes.

Pantera also monkey-patches Cantera. Monkey patches are modifications to
existing objects that add new features.

Pantera Sub-Modules:
* Cantera Monkey-Patches — small helper methods on Cantera's Solution class
* [Gases submodule](gases/README.md) — gas compositions, gas mixing, gas objects
* [Configurations submodule](configurations/README.md) — extends Cantera reactor networks to be more useful and flexible
* [Reactors submodule](reactors/README.md) — extends Cantera reactors to be more useful (most of the useful stuff is in the configurations)
* Engineering submodule — placeholder for applied engineering problems solved with Cantera

## Cantera Monkey-Patches

The `Solution` class is monkey-patched to more easily obtain mass and mole fractions
for particular species.

Cantera lets you obtain mass and mole fractions using the somewhat clunky notation:

```python
speciesName = ['CH4', 'O2']
Xs = my_solution[speciesName].X
Ys = my_solution[speciesName].Y
```

This monkey-patch allows for the much more intuitive:

```python
speciesName = ['CH4', 'O2']
Xs = my_solution.mole_fraction(speciesName)
Ys = my_solution.mass_fraction(speciesName)
```

Works for single species names or lists of species names.

## Configurations submodule

Configurations are the Pantera equivalent of a Cantera `ReactorNet`.

They construct a reactor (or set of reactors) and any associated inlets and outlets,
and solve it.

They extend Cantera `ReactorNet`s but have a constructor like Cantera reactors. This
is more intuitive for the user to specify.

[Visit the configurations README.md for details](configurations/README.md)

## Gases submodule

Pantera defines several utility functions for things like specification of composition,
conversion of formats, mixing of gases, and others.

```python
from pantera.gases import *

ready_to_ignite = MethaneAir(phi=0.5)
```

[Visit the gases README.md for details](gases/README.md)

## Reactors submodule

You can create Pantera reactor objects. These extend Cantera's `Reactor` classes.

You can create them once you import Pantera:

```python
from pantera import *

pr = PanteraReactor()
```

[Visit the reactors README.md for details](reactors/README.md)

## A Note on Namespaces

The Pantera library keeps the namespace clean by importing Cantera like this:

```python
import cantera as ct
```

This prevents conflicting functions and objects.

If you have to use Cantera and Pantera together, import them like this:

```python
import cantera as ct
import pantera as pt
```
