# Mechanisms

Pantera ships reaction mechanism files in Cantera's YAML format, in `pantera/mechanisms/`. On import, Pantera adds that directory to Cantera's search path with `ct.add_directory()`, so `ct.Solution('SanDiego.yaml')` works from any working directory with no copying.

## Bundled mechanisms

`pt.list_mechanisms()` returns one dict per bundled YAML file, with the name, element list, species count, and reaction count of each phase in the file. This list comes from `pt.list_mechanisms()`:

--8<-- "pantera/mechanisms/CATALOG.md"

### `SanDiego.yaml`

The UC San Diego combustion mechanism, from the [UCSD combustion research group](http://web.eng.ucsd.edu/mae/groups/combustion/mechanism.html) (version: Complete 2014-02-17). The file was converted from the original Chemkin/CTI format with Cantera's `cti2yaml` (Cantera 3.2). `pt.SanDiego()` returns a `cantera.Solution` built from this mechanism.

### `equilibrium.yaml`

Equilibrium chemistry phases for methane combustion, originally shipped with Cantera. The phases take their species from `gri30.yaml` and have no reactions:

```python
import pantera as pt

g = pt.Solution('equilibrium.yaml', 'incomplete')
```

### `xu_froment_1989.yaml`

The intrinsic kinetics of methane steam reforming, water-gas shift, and methanation over a Ni/MgAl2O4 catalyst, from J. Xu and G. F. Froment, "Methane steam reforming, methanation and water-gas shift: I. Intrinsic kinetics," *AIChE Journal* 35:88-96, 1989. The three reactions use Pantera's `Hougen-Watson` rate type from `pantera.rates`, which the file loads through its `extensions` section. Rates are per kg of catalyst; the [Methane Steam Reforming Kinetics](tutorials/steam-reforming-mechanism.md) tutorial builds the file and runs it in a packed bed:

```python
import pantera as pt

g = pt.Solution('xu_froment_1989.yaml')
g.TPX = 823.0, 10e5, 'CH4:1, H2O:3, H2:1.25'
print(g.net_rates_of_progress)   # kmol per kg of catalyst per second
```

## Importing a Chemkin mechanism

Chemkin is the older text format that most published combustion mechanisms still ship in: a mechanism file with the reactions, plus thermodynamic and transport data files. `pt.import_chemkin()` converts the three files with Cantera's `ck2yaml` converter and writes the YAML file to the per-user mechanism directory, `~/.pantera/mechanisms`:

```python
import pantera as pt

pt.import_chemkin('chem.inp', thermo='therm.dat', transport='tran.dat', name='mymech')

g = pt.Solution('mymech.yaml')   # works in this session and every later session
```

Pantera adds the per-user directory to Cantera's search path on import, so a converted mechanism loads by name in every later session. Set the environment variable `PANTERA_MECHANISM_DIR` to use a different directory. `name` defaults to the mechanism file's name without its extension.

Some published files list a species twice in the thermodynamic or transport data. Chemkin keeps the first entry, and `ck2yaml` stops with an error. `permissive=True` makes `ck2yaml` keep the first entry, as Chemkin does.

## Species subsets

`pt.subset_mechanism(mechanism, species)` returns a `cantera.Solution` holding only the listed species, plus the reactions whose reactants, products, and explicit third body (such as the `N2` in `H + O2 + N2 <=> HO2 + N2`) are all in the list. A hydrogen-oxygen study, for example, runs on a 10-species slice of the 50-species San Diego mechanism:

```python
import pantera as pt

h2 = pt.subset_mechanism('SanDiego.yaml',
                         ['H2', 'O2', 'H2O', 'H', 'O', 'OH', 'HO2', 'H2O2', 'N2', 'AR'])
print(h2.n_species, h2.n_reactions)   # 10 21
```

The slice integrates faster and gives a shorter species list to read. For hydrogen ignition at 1000 K, the slice and the full mechanism reach the same temperature to 0.01 K. Third-body efficiencies for dropped species are removed from the kept reactions.

## Updating the catalog

`pantera/mechanisms/CATALOG.md` holds the bundled-mechanism list on this page. After adding or changing a mechanism file, regenerate the catalog from the repository root before building the docs:

```bash
python scripts/write_mechanism_catalog.py
zensical build
```

The test suite fails with the same command when the catalog is out of date.
