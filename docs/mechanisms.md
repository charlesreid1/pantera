# Mechanisms

Pantera ships reaction mechanism files in Cantera's YAML format, in `pantera/mechanisms/`. On import, Pantera adds that directory to Cantera's search path with `ct.add_directory()`, so `ct.Solution('SanDiego.yaml')` works from any working directory with no copying.

## `SanDiego.yaml`

The UC San Diego combustion mechanism, from the [UCSD combustion research group](http://web.eng.ucsd.edu/mae/groups/combustion/mechanism.html) (version: Complete 2014-02-17). The file was converted from the original Chemkin/CTI format with Cantera's `cti2yaml` (Cantera 3.2).

`pt.SanDiego()` returns a `cantera.Solution` built from this mechanism.

To regenerate the YAML file from an upstream Chemkin release, run `ck2yaml`:

```bash
python -m cantera.ck2yaml --input=mechanism.inp
```

## `equilibrium.yaml`

An equilibrium chemistry combustion mechanism, originally shipped with Cantera.

```python
import pantera as pt

g = pt.Solution('equilibrium.yaml')
```
