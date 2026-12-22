# API Reference

These pages are generated from the docstrings in the `pantera` source. Every name listed here is also importable from the top-level `pantera` package, for example `pantera.MethaneAir` or `pantera.PistonCylinderNet`.

- [Gases](gases.md): bottled gases including `FuelAir` and `HumidAir`, composition converters, and gas mixing with `mix()`.
- [Reactors](reactors.md): `PanteraReactor`, piston-cylinder reactors including `CompressionPC`, `AutoignitionReactor`.
- [Reactor Networks](reactor-networks.md): `PanteraReactorNet`, `SingleReactorNet`, `PistonCylinderNet`, and `StirredReactorNet`.
- [Mechanisms](mechanisms.md): `list_mechanisms()`, `import_chemkin()`, and `subset_mechanism()`.
- [Graphs](graphs.md): the `pantera.graphs` module, imported as `pt.graphs` rather than at the top level: `Graph`, `species_graph()`, `flux_graph()`, `drg_graph()`, path searches, and centrality.
- [Rates](rates.md): the `pantera.rates` module, imported as `pt.rates`: the `Hougen-Watson` rate type, which a mechanism file loads with an `extensions` section.
- [Cantera Extensions](cantera-extensions.md): `adiabatic_flame_temperature()`, `set_state()`, and the species fraction helpers on `cantera.Solution`.
- [Exceptions](exceptions.md): `PanteraException`.
