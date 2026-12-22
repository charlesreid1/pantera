# Routes to the First Aromatic Ring

Benzene is the first aromatic ring on the way to soot, and a flame of an aliphatic fuel has to build it from smaller pieces. Miller and Melius (1992) weighed two candidate routes against measurements in a rich, lightly sooting acetylene flame: two propargyl radicals (C3H3) combining, or a C4 radical (n-C4H3 or n-C4H5) adding acetylene. This tutorial runs the same flame with USC Mech II, compares the benzene and C4 radical profiles with the measurements, and follows the carbon from acetylene to the first ring with Pantera's carbon flux graphs.

## Prerequisites

- Python 3.9 or newer.
- Cantera 3.0 or newer.
- Pantera; see [Installation](../installation.md).
- Matplotlib, for the plot at the end: `pip install matplotlib`.
- About 30 seconds on one processor core for the full script, and an internet connection to download the mechanism.

## Papers and figures

J. A. Miller and C. F. Melius, "Kinetic and thermodynamic issues in the formation of aromatic compounds in flames of aliphatic fuels," *Combustion and Flame* 91:21-39, 1992, [doi:10.1016/0010-2180(92)90124-8](https://doi.org/10.1016/0010-2180(92)90124-8).

E. Bastin, J.-L. Delfau, M. Reuillon, C. Vovelle, and J. Warnatz, "Experimental and computational investigation of the structure of a sooting C2H2-O2-Ar flame," *Twenty-Second Symposium (International) on Combustion*, 313-322, 1989, [doi:10.1016/S0082-0784(89)80037-2](https://doi.org/10.1016/S0082-0784(89)80037-2).

Bastin et al. measured mole fraction profiles in a flat C2H2/O2/Ar flame, 27.5%, 27.5%, and 45%, at an equivalence ratio of 2.5 and 2.6 kPa, with an unburnt gas velocity of 0.97 m/s, using a molecular beam mass spectrometer (MBMS), which samples the flame through a quartz cone. Their Figure 2a gives two thermocouple profiles; profile II, measured with the bead 5 x 10^-4 m from the cone aperture, is the one they impose in their own flame calculations, and Miller and Melius use the same profile.

Miller and Melius model the flame with their own mechanism and compare it with the measurements of Bastin et al. This tutorial rebuilds two of their figures:

- **Figure 6 of Miller and Melius:** benzene mole fraction against distance from the burner, 0 to 3 cm. The measurements rise to a peak near 0.6 cm and fall to a low level in the post-flame gas. The paper's six model variants add or speed up the candidate ring-forming reactions.
- **Figure 5 of Miller and Melius:** the C4H3 and C4H5 mole fractions. The mass spectrometer cannot tell the n- and i- isomers apart, so the paper compares the sum of the two isomers with the measurement.

Miller and Melius conclude that "the C3H3 + C3H3 reaction is a likely source of benzene in these flames," and their theoretical analysis finds n-C4H3 and n-C4H5 thermodynamically less stable than their i- isomers, so that "the available concentration of these species is very small."

## Pantera model

```mermaid
flowchart TB
    subgraph script["tutorial script: Python and NumPy"]
        direction TB
        files["download(), patch(), convert(): USC Mech II files to Cantera YAML"]
        flame["flame(): the flame of Bastin et al. with profile II imposed"]
        rings["ring_formation(): ring-forming reactions summed over the flame"]
        routes["carbon_routes(): strongest routes from C2H2"]
    end
    subgraph pantera["Pantera"]
        direction TB
        imp["import_chemkin(permissive=True)"]
        integ["pt.graphs.integrated_flux_graph(): carbon flux summed over the grid"]
        paths["pt.graphs.branching() and strongest_path()"]
        dot["Graph.to_dot(): Graphviz DOT text for the page"]
    end
    subgraph cantera["Cantera"]
        direction TB
        ck["ck2yaml converter"]
        sol["Solution: 111 species, 784 reactions"]
        burner["BurnerFlame: burner-stabilized flame, energy equation off"]
    end
    files --> imp
    imp --> ck
    ck --> sol
    flame --> burner
    rings -->|"net rates of progress"| sol
    routes --> integ
    integ --> paths
    paths --> dot
    integ -->|"net rates of progress"| sol
    sol --> burner
```

**Figure 1.** Division of labor: the tutorial script sets up the flame and sums the ring-forming reactions, Pantera builds and searches the carbon flux graph, and Cantera holds the mechanism and solves the flame.

## Mechanism files

USC Mech II is H. Wang, X. You, A. V. Joshi, S. G. Davis, A. Laskin, F. Egolfopoulos, and C. K. Law, "USC Mech Version II. High-Temperature Combustion Reaction Model of H2/CO/C1-C4 Compounds," May 2007. The Wang lab's page at ignis.usc.edu no longer serves the files, so the script downloads the mechanism, thermodynamic, and transport files from Wayback Machine snapshots and checks their SHA-256 checksums. The mechanism carries benzene, propargyl, and both isomers of C4H3 and C4H5, along with the candidate ring-forming reactions: 2 C3H3 => C6H6, 2 C3H3 => C6H5 + H, C2H2 + nC4H5 <=> C6H6 + H, and C2H2 + nC4H3 <=> C6H5.

Cantera's `ck2yaml` converter stops on four parts of the files as published, and `patch()` fixes each one:

- **Notes after the reactions:** a section of references and notes follows the last END of the mechanism file.
- **Commas in one falloff line:** the TROE parameters of C6H5 (+M) = o-C6H4 + H (+M) are separated by commas.
- **Thermodynamic file:** the file starts with a UTF-8 byte-order mark, which hides the THERMO keyword, and ends with ENDOFDATA in place of END, as the Qin et al. files do in the [Skeletal Mechanism by Directed Relation Graph](ethylene-skeletal-mechanism.md) tutorial.
- **Transport file:** a block of binary diffusion fits follows the END of the species transport data.

```python
def patch(work_dir):
    """Write copies of the files that Cantera's ck2yaml reads to work_dir/patched."""
    work_dir = Path(work_dir)
    patched = work_dir / "patched"
    patched.mkdir(exist_ok=True)
    read = lambda key: (work_dir / FILES[key]).read_text(encoding="utf-8-sig")
    mech = read("mech")
    # Notes follow the last END of the reactions
    mech = mech[:[m.start() for m in re.finditer(r"(?m)^END\s*$", mech)][-1]] + "END\n"
    # One falloff line separates its TROE parameters with commas
    mech = mech.replace("TROE/ 0.902, 696., 358., 3856.     /", "TROE/ 0.902 696. 358. 3856. /")
    (patched / FILES["mech"]).write_text(mech)
    # The thermodynamic file starts with a byte-order mark (dropped by utf-8-sig) and ends with ENDOFDATA
    (patched / FILES["thermo"]).write_text(read("thermo").replace("ENDOFDATA", "END"))
    # A block of binary diffusion fits follows the END of the species transport data
    transport = read("transport")
    (patched / FILES["transport"]).write_text(transport[:re.search(r"(?m)^END\s*$", transport).start()])
    return patched
```

The transport file also lists seven species twice, among them C4H6 three times; `pt.import_chemkin(permissive=True)` keeps the first entry for each species. The converted mechanism has 111 species and 784 reactions.

## Flame

Cantera's `BurnerFlame` solves the one-dimensional flame above the burner. The burner's mass flux is the fresh gas density at 300 K times 0.97 m/s; Bastin et al. give no unburnt gas temperature, so 300 K is this tutorial's choice. As Bastin et al. and Miller and Melius do, the script turns the energy equation off and imposes the measured temperature profile II, read from Figure 2a of Bastin et al.:

```python
def flame(gas):
    """Burner-stabilized flame of Bastin et al. with profile II imposed and the energy equation off."""
    gas.TPX = T_UNBURNT, P, FRESH
    f = ct.BurnerFlame(gas, width=WIDTH)
    f.burner.mdot = gas.density * U_UNBURNT
    z, T = np.array(PROFILE_II).T
    # Below the first measured point the profile holds its first value
    pos, T = np.r_[0.0, z / 100.0 / WIDTH], np.r_[T[0], T]
    f.set_initial_guess()
    f.energy_enabled = False
    f.flame.set_profile("T", pos, T)
    f.flame.set_fixed_temp_profile(pos, T)
    f.transport_model = "mixture-averaged"
    f.set_refine_criteria(ratio=3, slope=0.1, curve=0.2)
    f.solve(loglevel=0, refine_grid=True)
    return f
```

## First-ring formation

`ring_formation()` picks every reaction that joins species of five or fewer carbon atoms into benzene or phenyl (C6H5), sums each one's net rate over the flame, and counts a reaction that runs the other way, breaking a ring apart, as negative:

```python
def ring_formation(gas, f):
    """{equation: first-ring formation [kmol/m^2/s]} over the flame, for each reaction that joins species
    of five or fewer carbon atoms into C6H6 or C6H5; negative when the reaction runs toward the smaller species."""
    rings = {"C6H6", "C6H5"}
    small = lambda side: all(gas.n_atoms(s, "C") < 6 for s in side)
    picks = {}
    for i, r in enumerate(gas.reactions()):
        if rings & set(r.products) and small(r.reactants):
            picks[i] = 1.0
        elif rings & set(r.reactants) and small(r.products):
            picks[i] = -1.0
    total = dict.fromkeys(picks, 0.0)
    for state, dz in zip(*grid_states(gas, f)):
        gas.state = state
        q = gas.net_rates_of_progress
        for i, sign in picks.items():
            total[i] += sign * q[i] * dz
    return {gas.reaction(i).equation: v for i, v in sorted(total.items(), key=lambda e: -abs(e[1]))}
```

## Carbon routes

`carbon_routes()` sums the carbon flux graph over the grid with `pt.graphs.integrated_flux_graph()`, each grid point weighted by its spacing, and scales the result to a percentage of the carbon entering with the fresh gas. `pt.graphs.branching()` turns each edge into the fraction of its source's carbon that takes the edge, and `pt.graphs.strongest_path()` finds, for each of the C3, C4, and C6 species of interest, the route from acetylene that carries the largest share of acetylene's carbon:

```python
def carbon_routes(gas, f):
    """Carbon flux integrated over the flame, in percent of the carbon entering, restricted to the strongest
    routes from C2H2 to ROUTE_TARGETS; and those routes."""
    states, spans = grid_states(gas, f)
    graph = pt.graphs.integrated_flux_graph(gas, states, "C", spans)
    gas.TPX = T_UNBURNT, P, FRESH
    carbon_in = f.burner.mdot * gas.elemental_mass_fraction("C") / gas.atomic_weight("C")
    share = pt.graphs.branching(graph)
    routes = {t: pt.graphs.strongest_path(share, "C2H2", t) for t in ROUTE_TARGETS}
    names = list(dict.fromkeys(s for route in routes.values() for s in route))
    sub = graph.subgraph(names)
    return pt.graphs.Graph(sub.names, 100.0 * sub.weights / carbon_in), routes
```

## Results

The full script below converts the mechanism, solves the flame on about 116 grid points, sums the ring-forming reactions, and finds the carbon routes, in about 30 seconds. The script saves the profile plot to `aromatic_ring_formation.png` and the route graph to `aromatic-ring-routes.dot`.

![Four panels against distance from the burner, 0 to 3 cm. Temperature: the imposed profile rises from 488 K to 1860 K at 1 cm and passes through every measured point. Benzene, mole fraction times 1e4: the measured points rise to 0.59 at 0.59 cm and fall to about 0.05 at 3 cm; the model follows the rise to 0.55 cm and keeps climbing to 1.8 at 3 cm. C4H3 times 1e4: the model peaks at 0.75 near 0.5 cm, ahead of and above the measured peak of 0.31 near 0.75 cm, and falls below the measured tail. C4H5 times 1e5: the model peaks at 0.26 near 0.35 cm, ahead of and below the measured peak of 0.44 near 0.6 cm.](img/aromatic-ring-formation.png)

**Figure 2.** Temperature and mole fractions of benzene, C4H3 (n + i), and C4H5 (n + i) against distance from the burner in the flame of Bastin et al.: USC Mech II with temperature profile II imposed (lines), and the measurements of Bastin et al. read from Figure 2a of Bastin et al. and Figures 5 and 6 of Miller and Melius (markers).

- **Benzene:** up to 0.55 cm the model follows the measurements, 0.57 x 10^-4 at 0.55 cm against 0.56 x 10^-4 measured at 0.54 cm. Past the measured peak of 0.59 x 10^-4 at 0.59 cm, the measured benzene falls to 0.054 x 10^-4 at 3 cm, while the model keeps rising, to 1.17 x 10^-4 at 1 cm and 1.82 x 10^-4 at 3 cm. USC Mech II stops at one aromatic ring: its largest species, phenylacetylene (C6H5C2H), has eight carbon atoms, so the mechanism has no reactions from benzene to larger aromatics or soot.
- **C4H3 and C4H5:** the model's C4 radicals peak earlier than the measured ones. C4H3 peaks at 0.75 x 10^-4 at 0.51 cm, against a measured 0.31 x 10^-4 at 0.74 cm; C4H5 peaks at 0.26 x 10^-5 at 0.35 cm, against a measured 0.44 x 10^-5 at 0.58 cm. Past 1 cm, both model profiles fall below the measured tails.

The ring-forming reactions, summed over the flame, settle the question the paper asks for USC Mech II:

- **Propargyl recombination:** 2 C3H3 => C6H5 + H forms 71.4% of the first rings and 2 C3H3 => C6H6 forms the other 28.6%.
- **C4 routes:** C2H2 + nC4H5 <=> C6H6 + H and C2H2 + nC4H3 <=> C6H5 contribute less than 0.01% forward or run net in reverse, breaking rings apart: C2H2 + nC4H3 <=> C6H5 runs in reverse at 0.31% of the ring formation, and C2H2 + C4H5-2 <=> C6H6 + H, with the C4H5 isomer that USC Mech II names C4H5-2, at 3.4%.

The route graph draws the carbon flux between the species on the strongest routes from acetylene, as a percentage of the carbon entering with the fresh gas, with edges below 0.01% left out:

```dot
--8<-- "docs/tutorials/img/aromatic-ring-routes.dot"
```

**Figure 3.** Carbon flux, integrated over the flame, between the species on the strongest carbon routes from acetylene to C3H3, the C4 radicals, phenyl, and benzene, in percent of the carbon entering with the fresh gas.

- **Acetylene to propargyl:** 8.5% of the carbon entering moves from acetylene to propargyl, and 3.5% of the carbon entering moves on from propargyl to phenyl and benzene. The strongest routes to both rings are C2H2 -> C3H3 -> C6H5 and C2H2 -> C3H3 -> C6H6.
- **C4 radicals:** the strongest routes to nC4H3 and iC4H3 run through propargyl and vinylacetylene (C4H4). No edge from a C4 radical to a ring reaches 0.01% of the carbon entering; the edges between the C4 radicals and the rings above that level run from the rings, phenyl to nC4H3 and benzene to C4H5-2.
- **Benzene and phenyl:** the large flux from benzene to phenyl, 0.62% of the carbon entering, is hydrogen abstraction by H and OH running against the recombination of phenyl with H.

## Limits

- **Mechanism:** the tutorial uses USC Mech II in place of the mechanism of Miller and Melius, whose reactions the paper lists in its Table 1. The share of each route belongs to USC Mech II and its rate constants.
- **Benzene growth:** USC Mech II has no species with two aromatic rings, so benzene in the model has no sink to larger aromatics or soot, and the model's benzene keeps rising in the post-flame gas.
- **Digitized measurements:** the measured points and temperature profile II are read from 300 dpi and 600 dpi renders of the figures, with reading errors of a few percent in distance and in mole fraction.
- **Burner boundary:** Bastin et al. give no unburnt gas temperature; the script takes 300 K for the mass flux. Below the first measured temperature, 488 K at 0.075 cm, the imposed profile holds 488 K. Bastin et al. model the burner surface with hydrogen atom recombination, which Cantera's `BurnerFlame` does not have.
- **Flux at reactions with several carbon species:** `pt.graphs.flux_graph()` assigns each reactant's carbon to the product closest to it in composition first; an atom-mapping method, which traces each carbon atom through the reaction, could split a reaction such as CH2(S) + C2H2 => C3H3 + H differently.

## Full script

```python
--8<-- "docs/tutorials/aromatic_ring_formation.py"
```
