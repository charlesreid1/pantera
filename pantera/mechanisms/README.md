# Mechanisms

Directory containing mechanism files in Cantera's YAML format.

# SanDiego.yaml

UC San Diego combustion mechanism from [http://web.eng.ucsd.edu/mae/groups/combustion/mechanism.html](http://web.eng.ucsd.edu/mae/groups/combustion/mechanism.html)
(version: Complete 2014-02-17).

Converted from the original Chemkin/CTI format with Cantera's
`cti2yaml` (Cantera 3.2).

You can regenerate from an upstream Chemkin release with `ck2yaml`:

```
python -m cantera.ck2yaml --input=mechanism.inp
```

# equilibrium.yaml

Equilibrium chemistry combustion mechanism (originally shipped with Cantera).
