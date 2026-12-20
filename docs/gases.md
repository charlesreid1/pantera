# Gases

The `pantera.gases` subpackage holds ready-made gas mixtures, converters between composition formats, and a helper that mixes several gases into one.

## Bottled gases

Each bottled gas function returns a fresh `cantera.Solution` with a mechanism and, for mixtures, an initial state already set:

- `Air()`: 79% N2 and 21% O2 by mole, at 298.15 K and 1 atm, using the GRI 3.0 mechanism.
- `GRI30()`: an empty gas using the GRI 3.0 mechanism.
- `SanDiego()`: an empty gas using the UC San Diego mechanism (see [Mechanisms](mechanisms.md)).
- `MethaneAir(phi=1.0)`: methane and air at equivalence ratio `phi`, at 298.15 K and 1 atm, using the GRI 3.0 mechanism.

```python
import pantera as pt

ready_to_ignite = pt.MethaneAir(phi=0.5)
```

The equivalence ratio `phi` is the fuel-to-oxidizer ratio divided by the stoichiometric fuel-to-oxidizer ratio, so `phi < 1` is fuel-lean and `phi > 1` is fuel-rich.

## Composition formats

Cantera accepts two composition formats, and both are awkward in code:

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

`getGasMixture()` takes a list of gases, each with its own temperature, pressure, and composition, and mixes the gases at the given mole proportions into one `cantera.Solution`:

```python
import pantera as pt

gs = [pt.Solution('SanDiego.yaml') for _ in range(3)]

Ts = [873.15, 973.15, 1073.15]
Ps = [pt.one_atm, 2 * pt.one_atm, 3 * pt.one_atm]
Xs = ["CO2:1.0", "N2:0.79, O2:0.21", "C2H6:1.0, CH4:10.0"]

for g, T, P, X in zip(gs, Ts, Ps, Xs):
    g.TPX = T, P, X

mix = pt.getGasMixture(gs, [1.0, 1.0, 2.0],
                       model_file='SanDiego.yaml', gas_phase_name='gas')
print(mix.X)
```

- Composition combines through species dicts.
- Temperature comes from a constant-heat-capacity, mole-averaged mix, which is accurate when the gas temperatures are close.
- Pressure is the mole-averaged pressure.
- All gases must share one mechanism, so the mixture holds the same species as each input gas.

!!! warning "List comprehension required for a list of gases"
    Build a list of gases with a list comprehension, such as `[pt.Solution('gri30.yaml') for _ in range(3)]`. List multiplication, such as `[pt.Solution('gri30.yaml')] * 3`, creates one `Solution` and repeats that one object three times, so setting the state of any gas in the list sets the state of all three.
