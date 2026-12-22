# Mechanisms

Directory containing mechanism files in Cantera's YAML format.
`CATALOG.md` lists each file's phases, elements, and species and reaction
counts; regenerate it with `python scripts/write_mechanism_catalog.py` after
changing a mechanism file.

# SanDiego.yaml

UC San Diego combustion mechanism from [http://web.eng.ucsd.edu/mae/groups/combustion/mechanism.html](http://web.eng.ucsd.edu/mae/groups/combustion/mechanism.html)
(version: Complete 2014-02-17).

Converted from the original Chemkin/CTI format with Cantera's
`cti2yaml` (Cantera 3.2).

To convert a Chemkin mechanism into the per-user mechanism directory, use
`pt.import_chemkin()`; see the Mechanisms docs page, `docs/mechanisms.md`.

# equilibrium.yaml

Equilibrium chemistry combustion mechanism (originally shipped with Cantera).

# xu_froment_1989.yaml

Methane steam reforming, water-gas shift, and methanation over Ni/MgAl2O4,
the rate equations (Eqs. 3) and parameters (Tables 5 and 6) of J. Xu and
G. F. Froment, AIChE Journal 35:88-96, 1989, with the `Hougen-Watson` rate
type from `pantera/rates.py`. Thermo from GRI-Mech 3.0.
