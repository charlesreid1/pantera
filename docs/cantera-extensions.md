# Cantera Extensions

Importing Pantera changes the `cantera` module in three ways: it adds helper methods and a one-line `repr` to `cantera.Solution`, defines pressure aliases, and re-exports Cantera through the `pantera` namespace.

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

## Adiabatic flame temperature

`g.adiabatic_flame_temperature()` returns the burned-gas temperature in kelvin. The method builds a copy of the gas, equilibrates the copy at constant enthalpy and pressure (`equilibrate('HP')`), and returns the copy's temperature, so `g` keeps its unburned state:

```python
import pantera as pt

g = pt.MethaneAir(phi=1.0)
print(g.adiabatic_flame_temperature())   # about 2225 K
print(g.T)                               # still 298.15 K
```

## Engineering-unit state setter

`g.set_state()` takes temperature in Celsius and pressure in atm, bar, or psi (pounds per square inch), and converts the values to kelvin and pascals:

```python
import pantera as pt

g = pt.SanDiego()
g.set_state(T_C=625, P_atm=9, X="C2H6:1.0, O2:4.0")   # 898.15 K, 911925 Pa
g.set_state(P_psi=50)                                 # T and X unchanged
```

- **Temperature:** `T_C`, in degrees Celsius.
- **Pressure:** one of `P_atm`, `P_bar`, or `P_psi`. Passing two pressures raises `ValueError`.
- **Composition:** `X` for mole fractions or `Y` for mass fractions, in any form that `TPX` or `TPY` accepts.

A keyword left out keeps the gas's current value.

## One-line repr

Pantera replaces the `repr` of `cantera.Solution` with a one-line summary: the mechanism name, temperature, pressure in atm, and the three species with the largest mole fractions. A notebook cell that ends in a gas shows this line:

```python
>>> g = pt.MethaneAir(phi=1.0)
>>> g
<Solution gri30: 298 K, 1.00 atm, N2 0.71, O2 0.19, CH4 0.10>
```

Calling `g()` still prints Cantera's full report.

## Pressure aliases

The `pantera` namespace defines these pressure constants, in pascals:

- `pt.one_atm` and `pt.OneAtm`: 101325 Pa, from `cantera.one_atm`.
- `pt.one_bar` and `pt.OneBar`: 100000 Pa.
- `pt.one_psi` and `pt.OnePsi`: 6894.757 Pa.

## Cantera through the `pt` namespace

`pantera/__init__.py` runs `from cantera import *`, so every public Cantera name is also reachable as `pt.<name>`:

```python
import pantera as pt

g = pt.Solution('gri30.yaml')   # same object as cantera.Solution
```

!!! note
    The re-export makes `pt.Solution` and `ct.Solution` the same class. Code that imports both libraries reads more clearly with the `ct.` prefix for Cantera names.
