# Cantera Extensions

Importing Pantera changes the `cantera` module in three ways: it adds two helper methods to `cantera.Solution`, defines pressure aliases, and re-exports Cantera through the `pantera` namespace.

## Species fraction helpers

Pantera adds `mole_fraction()` and `mass_fraction()` methods to `cantera.Solution`, so you can pull per-species fractions without Cantera's `sol[names].X` indexing:

```python
import pantera as pt

g = pt.MethaneAir(phi=1.0)

Xs = g.mole_fraction(['CH4', 'O2'])   # instead of g[['CH4', 'O2']].X
Ys = g.mass_fraction(['CH4', 'O2'])
x_ch4 = g.mole_fraction('CH4')        # a single name returns a float
```

Both methods take a single species name or a list of names. A single name returns a float, and a list returns an array.

## Pressure aliases

The `pantera` namespace defines these pressure constants, in pascals:

- `pt.one_atm` and `pt.OneAtm`: 101325 Pa, from `cantera.one_atm`.
- `pt.one_bar` and `pt.OneBar`: 100000 Pa.

## Cantera through the `pt` namespace

`pantera/__init__.py` runs `from cantera import *`, so every public Cantera name is also reachable as `pt.<name>`:

```python
import pantera as pt

g = pt.Solution('gri30.yaml')   # same object as cantera.Solution
```

!!! note
    The re-export makes `pt.Solution` and `ct.Solution` the same class. Code that imports both libraries reads more clearly with the `ct.` prefix for Cantera names.
