# Changelog

Pantera's release history. Commit hashes link to the commits on git.charlesreid1.com.

## 3.6.0 (2026-12-21)

Tutorials. Merge commit: [`6688eb6`](https://git.charlesreid1.com/charlesreid1/pantera/commit/6688eb6535ac43b02eac445ff4120e1ce6af493a).

### Added

- A Tutorials section in the docs, between Guide and API Reference, with a card for each tutorial on the Home page ([`1f3d445`](https://git.charlesreid1.com/charlesreid1/pantera/commit/1f3d44560583dfeddc48045acc0bbd02fd96e39a)). Each tutorial rebuilds a published result with a script, plots, a test, and a diagram of which parts run in the script, in Pantera, and in Cantera:
    - Stirred Reactor Blowout Curve, after the Sandia PSR report (Glarborg et al. 1986) ([`ca70dda`](https://git.charlesreid1.com/charlesreid1/pantera/commit/ca70dda54b3cbe87652f347b31ed8b3960506b3a)).
    - Adiabatic Flame Temperature, after example 3 of NASA's CEA manual (McBride and Gordon 1996) ([`3741a1d`](https://git.charlesreid1.com/charlesreid1/pantera/commit/3741a1d90f7d5e264425f13b5ab770867a3463ec)).
    - Hydrogen Ignition Delay, after Sanchez and Williams (2014) ([`6713cbd`](https://git.charlesreid1.com/charlesreid1/pantera/commit/6713cbdad35d61a3fd422f018b5d4898d70e2272)).
    - Skeletal Mechanism by Directed Relation Graph, after Lu and Law (2005) ([`ab27a43`](https://git.charlesreid1.com/charlesreid1/pantera/commit/ab27a434f8101a4016e5344f0220047ea1d1276e)).
    - Rapid Compression Machine, after Mittal and Sung (2007) ([`47a60a7`](https://git.charlesreid1.com/charlesreid1/pantera/commit/47a60a73c98900e34044f3b0cd6dfb22e5c19026)).
    - HCCI Engine, after Aceves et al. (2000) ([`29b5fb1`](https://git.charlesreid1.com/charlesreid1/pantera/commit/29b5fb19cd90363760f6e1553bb71e623243eb56)).
    - Oxidative Coupling of Methane over Sn/Li/MgO catalyst pellets, after Couwenberg (1995) ([`5c41b10`](https://git.charlesreid1.com/charlesreid1/pantera/commit/5c41b1009cc024979fb25e7b74efa101f5c4b551)).
    - Catalytic Ignition on Platinum, in Cantera's stagnation flow, after Deutschmann et al. (1996) ([`82522a5`](https://git.charlesreid1.com/charlesreid1/pantera/commit/82522a5f7077a5e4bb6cbc0262f17a4d701a4210)).
- Equations on the docs site render with MathJax ([`f019450`](https://git.charlesreid1.com/charlesreid1/pantera/commit/f019450e29b2cf220005514e4d3e8997e619daa1)).

### Changed

- `AutoignitionReactor` builds on Cantera's `ConstPressureReactor` in place of the `IsobaricPC` piston, which crashed the integrator at high pressure and stalled `sensitivity_report()` through ignition. `ConstPressureReactor` makes no ideal-gas assumption, and a Redlich-Kwong test covers that ([`c387c90`](https://git.charlesreid1.com/charlesreid1/pantera/commit/c387c90b8d3876576897b301e29bd8d44d348e0c)).

### Fixed

- `autoignition_time()` sets `net.atol = 1e-18` on the network it builds, so the radical pool near mass fraction 1e-16 grows at the right rate; at Cantera's default tolerance a hydrogen-air mixture at 1000 K ignited 11% late ([`c387c90`](https://git.charlesreid1.com/charlesreid1/pantera/commit/c387c90b8d3876576897b301e29bd8d44d348e0c)).
- `autoignition_time()` counts the dT/dt peak only above 10 K over the start temperature, so a start at the NASA polynomial midpoint gives no false peak ([`c387c90`](https://git.charlesreid1.com/charlesreid1/pantera/commit/c387c90b8d3876576897b301e29bd8d44d348e0c)).
- `sensitivity_report()` handles the enthalpy state of constant-pressure reactors ([`c387c90`](https://git.charlesreid1.com/charlesreid1/pantera/commit/c387c90b8d3876576897b301e29bd8d44d348e0c)).

## 3.5.1 (2026-12-20)

Stirred reactor pressure fix. Merge commit: [`3ed0dca`](https://git.charlesreid1.com/charlesreid1/pantera/commit/3ed0dca600e41dbcea4a36de3a77353e85e343cf).

### Fixed

- `StirredReactorNet` runs the reactor at the inlet gas's pressure; the reactor used to stay at the starting pressure of `contents`. The Reactor Networks page documents the startup transient when `contents` starts at a different pressure ([`885600e`](https://git.charlesreid1.com/charlesreid1/pantera/commit/885600e5a44c9327b55341b96d1895faadd56d2f)).

## 3.5.0 (2026-12-20)

Gas tools. Merge commit: [`b486402`](https://git.charlesreid1.com/charlesreid1/pantera/commit/b486402a063616826937ae6aa616920a4e05cf1b).

### Added

- `pt.FuelAir()` mixes any fuel or fuel blend with air at an equivalence ratio, through Cantera's `set_equivalence_ratio()` ([`3f45916`](https://git.charlesreid1.com/charlesreid1/pantera/commit/3f45916594909a6e484c7f19d9b7430f0736909e)).
- `pt.HumidAir()` returns air with water vapor at a relative humidity, with the saturation pressure from `ct.Water()` ([`3f45916`](https://git.charlesreid1.com/charlesreid1/pantera/commit/3f45916594909a6e484c7f19d9b7430f0736909e)).
- `pt.mix()` mixes gases by mole or mass while conserving enthalpy, through `ct.Quantity` objects ([`3f45916`](https://git.charlesreid1.com/charlesreid1/pantera/commit/3f45916594909a6e484c7f19d9b7430f0736909e)).
- Gases page sections for fuel-air mixtures, humid air, and `pt.mix()` ([`b824c2b`](https://git.charlesreid1.com/charlesreid1/pantera/commit/b824c2bd0b2658b79a48e3c74475cf9d05e6b1b7)).

### Changed

- `MethaneAir()` returns `FuelAir('CH4', phi)` ([`3f45916`](https://git.charlesreid1.com/charlesreid1/pantera/commit/3f45916594909a6e484c7f19d9b7430f0736909e)).

### Fixed

- The gases README says `getGasMixture()` takes mole proportions only ([`b824c2b`](https://git.charlesreid1.com/charlesreid1/pantera/commit/b824c2bd0b2658b79a48e3c74475cf9d05e6b1b7)).

## 3.4.0 (2026-12-20)

Mechanism tools. Merge commit: [`57be921`](https://git.charlesreid1.com/charlesreid1/pantera/commit/57be921b5dab3597e2e884f1227b51c77262b6ae).

### Added

- `pt.list_mechanisms()` returns each bundled YAML file with each phase's name, elements, species count, and reaction count ([`ee1ccb0`](https://git.charlesreid1.com/charlesreid1/pantera/commit/ee1ccb0f230b491ee46c3d2b514f8e4a8604f3c4)).
- `pt.import_chemkin()` converts a Chemkin mechanism with `ck2yaml` into `~/.pantera/mechanisms` (or `$PANTERA_MECHANISM_DIR`), which Pantera adds to Cantera's search path on import ([`ee1ccb0`](https://git.charlesreid1.com/charlesreid1/pantera/commit/ee1ccb0f230b491ee46c3d2b514f8e4a8604f3c4)).
- `pt.subset_mechanism()` builds a `cantera.Solution` from a subset of species and the reactions among them ([`ee1ccb0`](https://git.charlesreid1.com/charlesreid1/pantera/commit/ee1ccb0f230b491ee46c3d2b514f8e4a8604f3c4)).
- `scripts/write_mechanism_catalog.py` writes `pantera/mechanisms/CATALOG.md` for the Mechanisms page, and a test fails when the catalog is stale ([`ee1ccb0`](https://git.charlesreid1.com/charlesreid1/pantera/commit/ee1ccb0f230b491ee46c3d2b514f8e4a8604f3c4)).
- Mechanisms page sections for the catalog, Chemkin import, and species subsets, and a Mechanisms API page ([`ad7c8a4`](https://git.charlesreid1.com/charlesreid1/pantera/commit/ad7c8a4e1e51e25d66c8ac3202b36854d11566bb)).

## 3.3.0 (2026-12-20)

Reactor network base class. Merge commit: [`56fcb87`](https://git.charlesreid1.com/charlesreid1/pantera/commit/56fcb8778ed7dc2349e932dba6a39e58e907d1d9).

### Added

- `PanteraReactorNet`, a `cantera.ReactorNet` built from any list of reactors and the base class for multi-reactor networks ([`602c656`](https://git.charlesreid1.com/charlesreid1/pantera/commit/602c656f44f750bdb16f96efc91acb933eb68778)).
- `PanteraReactorNet.run()` returns a `cantera.SolutionArray` time history, and `PanteraReactorNet.advance_until()` steps until a condition on a reactor holds ([`602c656`](https://git.charlesreid1.com/charlesreid1/pantera/commit/602c656f44f750bdb16f96efc91acb933eb68778)).
- `StirredReactorNet`, a reactor fed through a mass flow controller and drained through a pressure controller ([`602c656`](https://git.charlesreid1.com/charlesreid1/pantera/commit/602c656f44f750bdb16f96efc91acb933eb68778)).
- `AutoignitionReactor.autoignition_time()` steps until `dT/dt` peaks and returns the peak time ([`602c656`](https://git.charlesreid1.com/charlesreid1/pantera/commit/602c656f44f750bdb16f96efc91acb933eb68778)).
- Reactor Networks page sections for the base class, time histories, stop conditions, `StirredReactorNet`, and a custom subclass example, with one diagram per class ([`14f681b`](https://git.charlesreid1.com/charlesreid1/pantera/commit/14f681b1fbdc344fdf430bef3d266c19c5d90727)).

### Changed

- `SingleReactorNet` subclasses `PanteraReactorNet`, and `PistonCylinderNet` still subclasses `SingleReactorNet` ([`602c656`](https://git.charlesreid1.com/charlesreid1/pantera/commit/602c656f44f750bdb16f96efc91acb933eb68778)).
- The Reactor Networks page and READMEs keep one copy of each example, the diagrams are resized, and the autoignition rule is documented ([`ecdb94c`](https://git.charlesreid1.com/charlesreid1/pantera/commit/ecdb94c8ee812507ad49d3922dbda2811c15e7ab), [`e7534a8`](https://git.charlesreid1.com/charlesreid1/pantera/commit/e7534a84f95693afcddbc12e1601c4aeaf015f61), [`4c8be6c`](https://git.charlesreid1.com/charlesreid1/pantera/commit/4c8be6c7287b8527d8ae6771f96ceb233230723a), [`537c90e`](https://git.charlesreid1.com/charlesreid1/pantera/commit/537c90ee8869b0f22cb4c0eba7129dc518d15cd8)).

## 3.2.0 (2026-12-20)

Reactor features. Merge commit: [`2571726`](https://git.charlesreid1.com/charlesreid1/pantera/commit/2571726f952caa3f41bd6a77fcc162087d9af1d1).

### Added

- `PanteraReactor(..., heat_loss=dict(h=..., area=..., T_wall=...))` and `add_heat_loss()` install a heat-transfer wall to a fixed-temperature reservoir, for every Pantera reactor class ([`6caba4e`](https://git.charlesreid1.com/charlesreid1/pantera/commit/6caba4e26e72ff184249c4aa2f221b81177e2727)).
- `CompressionPC` drives the piston from a volume-versus-time function, for compression strokes and rapid compression machines ([`6caba4e`](https://git.charlesreid1.com/charlesreid1/pantera/commit/6caba4e26e72ff184249c4aa2f221b81177e2727)).
- `PanteraReactor.sensitivity_report()` advances a network and returns the reactions with the largest normalized temperature or species sensitivity coefficients, paired with their equations ([`6caba4e`](https://git.charlesreid1.com/charlesreid1/pantera/commit/6caba4e26e72ff184249c4aa2f221b81177e2727)).
- Heat Loss and Sensitivity Report sections and a `CompressionPC` example on the Reactors page ([`1976c90`](https://git.charlesreid1.com/charlesreid1/pantera/commit/1976c903b8cbcded1fd1a5b5c4a6cbe72e7dc646)).

### Changed

- The guide pages are edited for plainer prose ([`06ec30a`](https://git.charlesreid1.com/charlesreid1/pantera/commit/06ec30a0dfed7e8d8bc957531c83c935e8484140)).

## 3.1.0 (2026-12-20)

Cantera extensions. Merge commit: [`e6e226c`](https://git.charlesreid1.com/charlesreid1/pantera/commit/e6e226cf04c167b80fc990045b84b4326d80742e).

### Added

- `Solution.adiabatic_flame_temperature()` returns the temperature of a copy of the gas equilibrated at constant enthalpy and pressure, and leaves the gas unchanged ([`5ca336e`](https://git.charlesreid1.com/charlesreid1/pantera/commit/5ca336e10ef36f059ed27f32ee3a1de9571ceee1)).
- `Solution.set_state()` sets temperature in Celsius and pressure in atm, bar, or psi, with optional `X` or `Y` composition ([`5ca336e`](https://git.charlesreid1.com/charlesreid1/pantera/commit/5ca336e10ef36f059ed27f32ee3a1de9571ceee1)).
- A one-line `repr` on `cantera.Solution` showing the mechanism name, temperature, pressure, and top three species ([`5ca336e`](https://git.charlesreid1.com/charlesreid1/pantera/commit/5ca336e10ef36f059ed27f32ee3a1de9571ceee1)).
- `pt.one_psi` and `pt.OnePsi` pressure aliases ([`5ca336e`](https://git.charlesreid1.com/charlesreid1/pantera/commit/5ca336e10ef36f059ed27f32ee3a1de9571ceee1)).
- Cantera Extensions API page, and the new methods on the Cantera Extensions guide page ([`e2087d2`](https://git.charlesreid1.com/charlesreid1/pantera/commit/e2087d2e9cbfcbbd251943920f31415b6560264d)).

## 3.0.0 (2026-12-20)

Reactor network rename. Merge commit: [`0cecff8`](https://git.charlesreid1.com/charlesreid1/pantera/commit/0cecff866c75a14020b0f621821cb5bb56e478bb).

### Changed

- `Configuration` is renamed `SingleReactorNet`, and `PistonCylinderConfig` is renamed `PistonCylinderNet` ([`7085c97`](https://git.charlesreid1.com/charlesreid1/pantera/commit/7085c97d916c9e20fdf17b58cb69971fa1afe74a)).
- The reactor inside a network is the public attribute `net.reactor` ([`7085c97`](https://git.charlesreid1.com/charlesreid1/pantera/commit/7085c97d916c9e20fdf17b58cb69971fa1afe74a)).
- The Configurations docs pages are now the Reactor Networks pages, with a diagram of the reactor inside the network and examples that read `net.reactor` ([`ea6aa45`](https://git.charlesreid1.com/charlesreid1/pantera/commit/ea6aa455ed7d46391042cbc27a57c46b3d003792)).

## 2.1.0 (2026-12-20)

Documentation release. Merge commit: [`47a95fe`](https://git.charlesreid1.com/charlesreid1/pantera/commit/47a95feeec1a3f14872e794c3b83cee890f9eccb).

### Added

- Documentation site built with Zensical from `mkdocs.yml`: a dark orange theme with a flame icon, a home page with one card per guide page, and seven guide pages ported from the package READMEs ([`3610ac6`](https://git.charlesreid1.com/charlesreid1/pantera/commit/3610ac6e6c9f6654ed7e0da11eb0910420fea2f2), [`ff2d815`](https://git.charlesreid1.com/charlesreid1/pantera/commit/ff2d815716bfd2fdd91cee5e4706662e1abf6b32), [`9b70edd`](https://git.charlesreid1.com/charlesreid1/pantera/commit/9b70edd4bc40cd2f4a9d95dc82a71b8f54fa92dc)).
- API reference pages generated from the docstrings by mkdocstrings ([`e548837`](https://git.charlesreid1.com/charlesreid1/pantera/commit/e5488371949f7ee4031ce7234d6801f9b20bf0f4)).
- `docs` optional dependency extra: `pip install -e '.[docs]'` installs Zensical and mkdocstrings ([`3610ac6`](https://git.charlesreid1.com/charlesreid1/pantera/commit/3610ac6e6c9f6654ed7e0da11eb0910420fea2f2)).
- This changelog, as `CHANGELOG.md` and as the Changelog page of the documentation site.
- `pantera.__version__`, read from the installed package metadata.

### Changed

- The module header strings in `BottledGases.py`, `CanteraCompositionUtils.py`, and `CanteraGasUtils.py` are now real module docstrings, placed before the imports ([`970d3b9`](https://git.charlesreid1.com/charlesreid1/pantera/commit/970d3b977f13ce8f7b6f32f8409398d74d9b242d)).

## 2.0.0 (2026-08-31)

Modernization for Python 3 and Cantera 3. Merge commits: [`8e3dd79`](https://git.charlesreid1.com/charlesreid1/pantera/commit/8e3dd798bcc7c69938554734672c85cc3de41bc2), [`c032b12`](https://git.charlesreid1.com/charlesreid1/pantera/commit/c032b12bbd3136344fda164984a9a717a702e419).

### Changed

- Packaging moved to `pyproject.toml`. Pantera requires Python 3.9+, Cantera 3.0+, and numpy, and drops nose and simplejson ([`60a9932`](https://git.charlesreid1.com/charlesreid1/pantera/commit/60a99324a1023440767c50f9552431df149c8730)).
- Python 3 syntax throughout, with explicit relative imports ([`870c12c`](https://git.charlesreid1.com/charlesreid1/pantera/commit/870c12c9f09cab7e84aa1926f6068589d0eecbcd)).
- The San Diego and equilibrium mechanisms are converted to Cantera's YAML format ([`f57cb78`](https://git.charlesreid1.com/charlesreid1/pantera/commit/f57cb78d107cce1ac4b51cbfba30e08f377352a4)).
- `PanteraReactor` is one class that adds only what Cantera 3 lacks: `P`, `X`, and `_contents` ([`4571ec8`](https://git.charlesreid1.com/charlesreid1/pantera/commit/4571ec8df7189c65cc667d02763d81da90346dde)).
- Piston-cylinder reactors, `AutoignitionReactor`, and `Configuration` are fixed for Cantera 3 API changes, mutable default arguments, and broken property setters ([`e6b2e50`](https://git.charlesreid1.com/charlesreid1/pantera/commit/e6b2e50b1f9b64aa1bb9e2c5199da87e1b7c8250)).
- `PistonCylinderConfig` is a real subclass that wraps a `PistonCylinder` ([`22cb081`](https://git.charlesreid1.com/charlesreid1/pantera/commit/22cb081549058cd46b08c58ecdcbe1b9c8c0d0c8)).
- The test suite runs under pytest with Cantera 3.2 ([`ba1be2b`](https://git.charlesreid1.com/charlesreid1/pantera/commit/ba1be2bc2518d9fe38f7132f3a1e9323980ef97c)).
- The mechanism search path uses `importlib.resources` in place of the deprecated `pkg_resources` ([`c4e8442`](https://git.charlesreid1.com/charlesreid1/pantera/commit/c4e8442dd8cccc606b891f7e81a7d56ae8a4b611)).
- READMEs and docstrings are rewritten for the modernized package ([`d2eb801`](https://git.charlesreid1.com/charlesreid1/pantera/commit/d2eb8011c371214f2d52b5367a1e22a74b9dcd02), [`f8bd882`](https://git.charlesreid1.com/charlesreid1/pantera/commit/f8bd882d78449563925fd92f929baa058fbb2f5f), [`c4e8442`](https://git.charlesreid1.com/charlesreid1/pantera/commit/c4e8442dd8cccc606b891f7e81a7d56ae8a4b611)).

### Fixed

- The error path in `convert_composition_string_to_dict` raises the intended exception in place of a `TypeError` ([`c4e8442`](https://git.charlesreid1.com/charlesreid1/pantera/commit/c4e8442dd8cccc606b891f7e81a7d56ae8a4b611)).

### Removed

- The `nSpecies` and `nReactions` aliases and the `get_contents` helper from the Cantera monkey patches ([`4571ec8`](https://git.charlesreid1.com/charlesreid1/pantera/commit/4571ec8df7189c65cc667d02763d81da90346dde)).
- Stub and broken modules: packed-bed, plug-flow, tubular, and equilibrium reactors; `engineering/HeatDuty.py`; `AutoignitionConfig` and `EquilibriumConfig`; and `mixture_HPX` ([`22cb081`](https://git.charlesreid1.com/charlesreid1/pantera/commit/22cb081549058cd46b08c58ecdcbe1b9c8c0d0c8)).
- The unused `Ws`, `Ys`, and `Vs` parameters of `getGasMixture`, and `PanteraGasChangedException` ([`c4e8442`](https://git.charlesreid1.com/charlesreid1/pantera/commit/c4e8442dd8cccc606b891f7e81a7d56ae8a4b611)).

## 1.0.0 (2016-12-04)

The original Python 2 and Cantera 2 package, developed from 2014-04-01 ([`9c3e92f`](https://git.charlesreid1.com/charlesreid1/pantera/commit/9c3e92f48753b13d9f9b2f324c248e04408a7de3)) through 2016-12-04 ([`66f0fa9`](https://git.charlesreid1.com/charlesreid1/pantera/commit/66f0fa9ee7237f99711c56ded6cd22ed2729ca58)). `setup.py` labeled this code version 0.1.

### Added

- Gases submodule: composition conversion and gas mixing utilities ([`50495fd`](https://git.charlesreid1.com/charlesreid1/pantera/commit/50495fdd8527076c6f12911d5cd3884df8fdaa7a)), bottled gases ([`6b54f54`](https://git.charlesreid1.com/charlesreid1/pantera/commit/6b54f54a6e020f3fbc62e549ca3aacf719e62d9d)), and the San Diego mechanism with its `SanDiego()` gas ([`6c14f60`](https://git.charlesreid1.com/charlesreid1/pantera/commit/6c14f6094c21f11b43a06dac593187413434fcef)).
- Cantera monkey patches on `Solution`, with tests ([`367c208`](https://git.charlesreid1.com/charlesreid1/pantera/commit/367c208c7e5edab34e84a9768ba77fac5771317d)).
- Piston-cylinder reactor classes and tests ([`7604cac`](https://git.charlesreid1.com/charlesreid1/pantera/commit/7604cacfcaae63f8988fbebdadc3c2b45426506a)), an autoignition test ([`6660064`](https://git.charlesreid1.com/charlesreid1/pantera/commit/6660064e3cbbf43ee1ae7e9893cbdf510bc6fdf4)), and `PanteraException` ([`e39e66c`](https://git.charlesreid1.com/charlesreid1/pantera/commit/e39e66cafeb170888e456a5b9ed21a0f025685f3)).
- Configurations submodule, which took over most of the reactor network code from the reactors submodule ([`42447dd`](https://git.charlesreid1.com/charlesreid1/pantera/commit/42447ddc0b993500c7f5b2b1586792c39c590f54)).

### Fixed

- `MethaneAir` uses its `phi` argument ([`73ecb77`](https://git.charlesreid1.com/charlesreid1/pantera/commit/73ecb777d437444c7fd3c47d304c3af7608efbfc)).
