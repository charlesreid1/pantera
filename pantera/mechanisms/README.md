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
