# Gases

The `pantera.gases` subpackage holds ready-made gas mixtures, converters between composition formats, and a helper that mixes several gases into one.

## Bottled gases

Each bottled gas function returns a fresh `cantera.Solution` with a mechanism and, for mixtures, an initial state already set:

- `Air()`: 79% N2 and 21% O2 by mole, at 298.15 K and 1 atm, using the GRI 3.0 mechanism.
- `GRI30()`: an empty gas using the GRI 3.0 mechanism.
- `SanDiego()`: an empty gas using the UC San Diego mechanism (see [Mechanisms](mechanisms.md)).
- `MethaneAir(phi=1.0)`: methane and air at equivalence ratio `phi`, at 298.15 K and 1 atm, using the GRI 3.0 mechanism.
- `FuelAir(fuel, phi=1.0, mech='gri30.yaml', T=298.15, P=pt.one_atm)`: any fuel in the mechanism, or a fuel blend, mixed with air at equivalence ratio `phi`.
- `HumidAir(rel_humidity=0.6, T=300.0, P=pt.one_atm)`: air with water vapor at a relative humidity between 0 and 1.

```python
import pantera as pt

ready_to_ignite = pt.MethaneAir(phi=0.5)
```

The equivalence ratio `phi` is the fuel-to-oxidizer ratio divided by the stoichiometric fuel-to-oxidizer ratio, so `phi < 1` is fuel-lean and `phi > 1` is fuel-rich.

### Fuel-air mixtures

`FuelAir()` takes a species name or a blend string, and Cantera's `set_equivalence_ratio()` works out the oxygen needed for each fuel. The oxidizer is air, 21% O2 and 79% N2 by mole, unless you pass `oxidizer=`:

```python
import pantera as pt

propane = pt.FuelAir('C3H8', phi=0.8)
blend = pt.FuelAir('CH4:0.9, H2:0.1', phi=0.8, T=400.0, P=2 * pt.one_atm)
hydrogen = pt.FuelAir('H2', phi=0.5, mech='SanDiego.yaml')
```

`MethaneAir(phi)` returns the same mixture as `FuelAir('CH4', phi)`.

### Humid air

Humidity changes flame speed and ignition delay measurably. `HumidAir()` sets the water mole fraction to the relative humidity times water's saturation pressure at `T`, divided by `P`, taking the saturation pressure from Cantera's `ct.Water()` pure-fluid model. The rest of the mixture is 21% O2 and 79% N2:

```python
import pantera as pt

h = pt.HumidAir(rel_humidity=0.6, T=300.0)
print(h.mole_fraction('H2O'))   # about 0.021
```

## Composition formats

Cantera accepts two composition formats:

- A string, such as `"CH4:1.0, O2:8.0"`. Strings are tedious to build from molar or volume ratios.
- A vector, such as `[0.0, 0.7, 9.0, 15.3, 0.0, 1.0e-5]`. The mechanism file fixes the species order, so vectors are hard to write by hand.

Pantera adds a third format, the composition dict, which maps species names to amounts. A dict lets you write each amount as a formula:

```python
d = {}
d['CH4'] = 1.0
d['O2']  = 8.0 * d['CH4']
d['N2']  = (0.79 / 0.21) * d['O2']
```

### Gas to composition

```python
import pantera as pt

gas = pt.SanDiego()
gas.set_state(T_C=625, P_atm=9, X="C2H6:1.0, O2:4.0")

pt.convert_gas_to_composition_vector(gas)   # array of mole fractions, mechanism order
pt.convert_gas_to_composition_dict(gas)     # {'C2H6': 0.2, 'O2': 0.8}
pt.convert_gas_to_composition_string(gas)   # "C2H6:0.2000000000000000, O2:0.8000000000000000"
```

`convert_arrays_to_dict(names, fractions)` builds a dict from a list of species names and a matching vector, such as `gas.species_names` and `gas.X`.

### Vector and dict

```python
import pantera as pt

g = pt.SanDiego()
xdict = {'C2H6': 0.20, 'O2': 0.80}

xvector = pt.convert_composition_dict_to_vector(g, xdict)
pt.convert_composition_vector_to_dict(g, xvector)   # {'C2H6': 0.2, 'O2': 0.8}
```

### String and dict

```python
import pantera as pt

pt.convert_composition_string_to_dict("C2H6:0.2, O2:0.8")   # {'C2H6': 0.2, 'O2': 0.8}
pt.convert_composition_dict_to_string({'C2H6': 0.2, 'O2': 0.8})
```

## Gas mixing

`pt.mix(gases, amounts, basis='mole')` mixes gases of different temperatures, pressures, and compositions into one new `cantera.Solution`. The amounts are kmol for `basis='mole'` or kg for `basis='mass'`, and only their ratios matter for the mixture state:

```python
import pantera as pt

hot = pt.GRI30()
hot.TPX = 2500, pt.one_atm, "N2:1"
cold = pt.GRI30()
cold.TPX = 300, pt.one_atm, "CO2:1"

m = pt.mix([hot, cold], [1.0, 1.0])
print(m.T)   # about 1220 K
```

- `pt.mix()` adds Cantera `ct.Quantity` objects at constant enthalpy and pressure, so the mixture conserves total mass and enthalpy and its temperature is exact.
- The mixture pressure is the `P` argument, or by default the mole-weighted mean of the input pressures. Each gas moves to that pressure before mixing, which leaves its enthalpy unchanged for an ideal gas.
- The mixture has the first gas's species and reactions, and every gas must have the same species list.
- The input gases keep their states.

### `getGasMixture()`

`getGasMixture(gases, Xs, model_file, gas_phase_name)` is the older mixing function. It takes mole proportions only and estimates the mixture temperature with a constant-heat-capacity, mole-weighted average, which drifts when the input temperatures differ widely: for the hot and cold gases above, `getGasMixture()` gives 1391 K where `pt.mix()` gives the enthalpy-conserving 1220 K.

```python
old = pt.getGasMixture([hot, cold], [1.0, 1.0],
                       model_file='gri30.yaml', gas_phase_name='gri30')
```

!!! warning "List comprehension required for a list of gases"
    Build a list of gases with a list comprehension, such as `[pt.Solution('gri30.yaml') for _ in range(3)]`. List multiplication, such as `[pt.Solution('gri30.yaml')] * 3`, creates one `Solution` and repeats that one object three times, so setting the state of any gas in the list sets the state of all three.
