# Gases

This directory contains objects and functions that
make dealing with gases and gas compositions easier.

## Bottled Gases

This is a virtual cabinet of various mixtures.
These create a shorthand way of doing things,
like creating a methane-air mixture and specifying
its equivalence ratio:

```python
from pantera.gases import *

ready_to_ignite = MethaneAir(phi=0.5)
```

`FuelAir(fuel, phi)` does the same for any fuel or fuel blend in the mechanism,
such as `FuelAir('C3H8', phi=0.8)` or `FuelAir('CH4:0.9, H2:0.1')`.
`HumidAir(rel_humidity, T, P)` returns air with water vapor at the given relative
humidity.

## Cantera Composition Utilities

Cantera provides two ways of specifying composition, neither particularly
convenient for programming purposes:

1. String, e.g. `"CH4:1.0, O2:8.0"`
2. Vector, e.g. `[0.0, 0.7, 9.0, 15.3, 0.0, 1.0e-5]`

Strings are cumbersome for converting back and forth between molar or volume
ratios. Vectors are cumbersome to specify by hand — the index corresponding to
each species is dictated by the order they appear in the mechanism YAML, which
is effectively arbitrary from the user's perspective.

To resolve this, I've added a third method for specifying 
composition that resolves that, and it is the compsition dict:

```python
d={}
d['CH4'] = 1.0
d['O2']  = 8.0*d['CH4']
d['N2']  = (0.79/0.21)*d['O2']
```

Now we have our mixture.

Composition dicts allow you to specify, with strings, things that
are natural to express with strings, and to specify things with formulas
that are natural to specify with formulas. 

This file provids functions for converting between each of these types,
as well as converting back and forth between these composition 
specification methods and Cantera gas phase objects.

### Converting Gases to Composition Formats

Converting gases to composition vectors, dicts, and strings:

```python
import pantera as pt

gas = pt.SanDiego()
gas.set_state(T_C=625, P_atm=9, X="C2H6:1.0, O2:4.0")

print(pt.convert_gas_to_composition_vector(gas))
# ans = [ 0.   0.   0.   0.   0.8  0.   0.   0.   0.   0.   0.   0.   0.   0.   0.
#         0.   0.   0.   0.   0.   0.   0.   0.2  0.   0.   0.   0.   0.   0.   0.
#         0.   0.   0.   0.   0.   0.   0.   0.   0.   0.   0.   0.   0.   0.   0.
#         0.   0.   0.   0.   0. ]

print(pt.convert_gas_to_composition_dict(gas))
# ans = {'C2H6': 0.20000000000000001, 'O2': 0.80000000000000004}

print(pt.convert_gas_to_composition_string(gas))
# ans = "C2H6:0.2000000000000000, O2:0.8000000000000000"
```

### Composition Dict Specification

```python
import pantera as pt

gas = pt.SanDiego()
gas.set_state(T_C=625, P_atm=9, X="C2H6:1.0, O2:4.0")

namesvector = gas.species_names
xvector = array([ 0.,  0.,  0.,  0.,  0.8,  0.,  0.,  0. , 0.,  0.,  0.,  0.,  0.,  0.,  0., 
                  0.,  0.,  0.,  0.,  0. ,  0.,  0.,  0.2, 0.,  0.,  0.,  0.,  0.,  0.,  0., 
                  0.,  0.,  0.,  0.,  0. ,  0.,  0.,  0. , 0.,  0.,  0.,  0.,  0.,  0.,  0., 
                  0.,  0.,  0.,  0.,  0.   ])

print(pt.convert_arrays_to_dict(namesvector, xvector))
# ans = {'C2H6': 0.20000000000000001, 'O2': 0.80000000000000004}
```

### Composition Vector Specification

Converting between composition vectors and dicts:

```python
import pantera as pt

g = pt.SanDiego()



xdict = {'C2H6': 0.20, 'O2': 0.80}

print(pt.convert_composition_dict_to_vector(g, xdict))
# ans = [ 0.   0.   0.   0.   0.8  0.   0.   0.   0.   0.   0.   0.   0.   0.   0.
#         0.   0.   0.   0.   0.   0.   0.   0.2  0.   0.   0.   0.   0.   0.   0.
#         0.   0.   0.   0.   0.   0.   0.   0.   0.   0.   0.   0.   0.   0.   0.
#         0.   0.   0.   0.   0. ]



xvector = array([ 0.,  0.,  0.,  0.,  0.8,  0.,  0.,  0. , 0.,  0.,  0.,  0.,  0.,  0.,  0., 
                  0.,  0.,  0.,  0.,  0. ,  0.,  0.,  0.2, 0.,  0.,  0.,  0.,  0.,  0.,  0., 
                  0.,  0.,  0.,  0.,  0. ,  0.,  0.,  0. , 0.,  0.,  0.,  0.,  0.,  0.,  0., 
                  0.,  0.,  0.,  0.,  0.   ])

print(pt.convert_composition_vector_to_dict(g, xvector))
# ans = {'C2H6': 0.20000000000000001, 'O2': 0.80000000000000004}
```

### Composition String Specification

Converting between composition strings and dicts:

```python
import pantera as pt

g = pt.SanDiego()



xstring = "C2H6:0.2000000000000000, O2:0.8000000000000000"

print(pt.convert_composition_string_to_dict(xstring))
# ans = {'C2H6': 0.20000000000000001, 'O2': 0.80000000000000004}

xdict = {'C2H6': 0.20, 'O2': 0.80}

print(pt.convert_composition_dict_to_string(xdict))
# ans = "C2H6:0.2000000000000000, O2:0.8000000000000000"
```

## Cantera Gas Utilities

This implements the ability to create a set of
Cantera phase objects, each with various 
thermochemical states, and mix them all 
together. It then returns the mixture
as a single Cantera gas object.

`getGasMixture()` takes mixing proportions by mole fraction and estimates the
mixture temperature with a constant-heat-capacity average. `mix(gases, amounts,
basis='mole'|'mass')` conserves enthalpy exactly and takes mole or mass amounts;
see the Gases docs page, `docs/gases.md`.

```python
import pantera as pt

gs = [Solution('SanDiego.yaml'),
      Solution('SanDiego.yaml'),
      Solution('SanDiego.yaml')]

Ts = [873.15, 973.15, 1073.15]
Ps = [pt.one_atm, 2*pt.one_atm, 3*pt.one_atm]
Xs = ["CO2:1.0", "N2:0.79, O2:0.21", "C2H6:1.0, CH4:10.0"]

for g,T,P,X in zip(gs,Ts,Ps,Xs):
	g.TPX = T,P,X

mix = pt.getGasMixture(gs,[1.0,1.0,2.0],model_file='SanDiego.yaml',gas_phase_name='gas')
print(mix.X)
# ans = array([ 0.1975    ,  0.        ,  0.        ,  0.        ,  0.0525    ,
#               0.        ,  0.        ,  0.        ,  0.        ,  0.        ,
#               0.        ,  0.        ,  0.25      ,  0.        ,  0.        ,
#               0.45454545,  0.        ,  0.        ,  0.        ,  0.        ,
#               0.        ,  0.        ,  0.04545455,  0.        ,  0.        ,
#               0.        ,  0.        ,  0.        ,  0.        ,  0.        ,
#               0.        ,  0.        ,  0.        ,  0.        ,  0.        ,
#               0.        ,  0.        ,  0.        ,  0.        ,  0.        ,
#               0.        ,  0.        ,  0.        ,  0.        ,  0.        ,
#               0.        ,  0.        ,  0.        ,  0.        ,  0.        ])
```

### Caveat

Beware!!! the otherwise-pythonic

```python
gs = [Solution('gri30.yaml'),]*3
```

does not work, because it creates ONE solution object, then intializes the list 
with three copies of the SAME object.
When you modify one gas, you modify all of them.

Ooops!

(Ideally you would be able to grab the mechanism file and phase name off each
gas object and check they all match. Not implemented.)

