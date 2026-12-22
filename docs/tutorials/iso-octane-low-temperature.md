# Low- and High-Temperature Iso-Octane Oxidation

Iso-octane-air ignites by two different chain-branching routes, one below about 800 K and one above about 1000 K, and between them the ignition delay stops falling with temperature. This tutorial rebuilds the ignition delays of Figure 14 of Curran et al. (2002) across that range at 40 bar, then follows the fuel's carbon through the 857-species LLNL mechanism at 700 K and at 1100 K. LLNL is Lawrence Livermore National Laboratory. Lumped onto the species classes of the paper's Figure 2, the two carbon flux graphs show which branch of the paper's reaction scheme carries the fuel at each temperature.

## Prerequisites

- Python 3.9 or newer.
- Cantera 3.0 or newer.
- Pantera; see [Installation](../installation.md).
- Matplotlib, for the plot at the end: `pip install matplotlib`.
- About 9 minutes on 8 processor cores for the full script, and an internet connection to download the mechanism.

## Paper and figures

H. J. Curran, P. Gaffuri, W. J. Pitz, and C. K. Westbrook, "A comprehensive modeling study of iso-octane oxidation," *Combustion and Flame* 129:253-280, 2002, [doi:10.1016/S0010-2180(01)00373-X](https://doi.org/10.1016/S0010-2180(01)00373-X).

This tutorial rebuilds two of the paper's figures:

- **The paper's Figure 14:** ignition delay of iso-octane-air behind reflected shock waves at 40 bar, for equivalence ratios 0.5, 1.0, and 2.0, against 1000/T from 0.8 to 1.5. The points are the shock tube measurements of Fieweger, Blumenthal, and Adomeit (*Combustion and Flame* 109:599-619, 1997, and an earlier Combustion Symposium paper), and the lines are the paper's model. The paper reports negative temperature coefficient (NTC) behavior between 770 K and 910 K, in both model and experiment: over that range, the ignition delay grows as the temperature rises.
- **The paper's Figure 2:** a simplified scheme of iso-octane oxidation. The paper's text describes the two routes. At high temperature, the iso-octyl radicals R break apart by beta-scission into a smaller olefin and a radical, and chain branching comes from H + O2 = O + OH. At low temperature, R adds O2 to form an alkylperoxy radical RO2, which isomerizes to a hydroperoxyalkyl radical QOOH. QOOH either decomposes, to a conjugate olefin plus HO2, to a cyclic ether plus OH, or to an olefin, an aldehyde, and OH, or it adds a second O2. The second adduct forms a carbonylhydroperoxide (ketohydroperoxide) plus OH, and the carbonylhydroperoxide decomposes to two more radicals, the low-temperature chain branching.

The paper simulates the shock tube "assuming constant-volume, homogeneous, adiabatic conditions behind the reflected shock wave," the same reactor this tutorial uses.

## Pantera model

```mermaid
flowchart TB
    subgraph script["tutorial script: Python, NumPy, multiprocessing"]
        direction TB
        files["download(), convert(): LLNL Version 2 files to Cantera YAML"]
        sweep["ignition_delays(): 42 ignitions in worker processes"]
        early["early_states(): states until 20% of the fuel is consumed"]
        groups["figure_2_groups(): the species classes of the paper's Figure 2"]
    end
    subgraph pantera["Pantera"]
        direction TB
        imp["import_chemkin(permissive=True)"]
        integ["pt.graphs.integrated_flux_graph(): carbon flux from net rates, summed over the saved states"]
        lumped["pt.graphs.lump(): flux between the Figure 2 classes"]
        dot["Graph.to_dot(): Graphviz DOT text for the page"]
    end
    subgraph cantera["Cantera"]
        direction TB
        ck["ck2yaml converter"]
        sol["Solution: 857 species, 6480 reactions"]
        cvodes["IdealGasReactor and ReactorNet: CVODES integrates each ignition"]
    end
    files --> imp
    imp --> ck
    sweep --> cvodes
    early --> cvodes
    early --> integ
    integ -->|"net rates of progress"| sol
    groups --> lumped
    integ --> lumped
    lumped --> dot
    ck --> sol
    sol --> cvodes
```

**Figure 1.** Division of labor: the tutorial script runs the ignitions and defines the species classes, Pantera builds, integrates, and lumps the carbon flux graphs, and Cantera holds the mechanism, integrates each ignition with CVODES (the stiff ODE solver from the SUNDIALS library), and supplies the net rates of progress at each state.

## Mechanism files

The mechanism is the one the [Mechanism Reduction with Error Propagation](drgep-iso-octane.md) tutorial uses: LLNL publishes the iso-octane mechanism of Curran et al. as Version 2 on its [archived mechanisms page](https://combustion.llnl.gov/archived-mechanisms/alkanes/isooctane-version-2). The script downloads the Chemkin mechanism and thermodynamic files, checks their SHA-256 checksums, and converts them with `pt.import_chemkin(permissive=True)`, marking the duplicate third-body reactions as that tutorial describes. The converted mechanism has 857 species and 6480 reactions.

## Ignition delay

Each ignition runs in Cantera's `IdealGasReactor`, a constant-volume adiabatic reactor, from the initial temperature and 40 bar, and the ignition delay is the time of the largest rate of temperature rise:

```python
def ignition_delay(gas, T0, phi):
    """Time of the largest temperature rise rate [s], or None without ignition by T_END."""
    r, net = reactor(gas, T0, phi)
    t, T = [0.0], [T0]
    while net.time < T_END and r.T < T0 + 1500.0:
        net.step()
        t.append(net.time)
        T.append(r.T)
    if r.T < T0 + 400.0:
        return None
    return t[int(np.argmax(np.gradient(T, t)))]
```

The paper does not state how its model curves define the ignition delay. At low temperature the mixture ignites in two stages, and the largest rate of temperature rise falls in the second stage, the main ignition. `ignition_delays()` runs the 14 temperatures of the sweep for each of the three equivalence ratios, 42 ignitions in all, spread over one worker process per processor core.

## Carbon flux graphs

A flux graph at one state shows only the routes active at that moment. To cover the whole start of the oxidation, `early_states()` runs the stoichiometric ignition until 20% of the fuel is consumed, saving a state each time another 0.5% is gone, and returns the time span each saved state stands for:

```python
def early_states(gas, T0, phi=1.0):
    """States and their time spans until FUEL_FRACTION of the fuel is consumed, N_SAMPLES + 1 states."""
    r, net = reactor(gas, T0, phi)
    k = gas.species_index(FUEL)
    y0 = gas.Y[k]
    states, times = [gas.state.copy()], [0.0]
    for target in np.linspace(1.0, 1.0 - FUEL_FRACTION, N_SAMPLES + 1)[1:]:
        while gas.Y[k] > target * y0:
            net.step()
        states.append(gas.state.copy())
        times.append(net.time)
    return states, np.gradient(times), net.time
```

`pt.graphs.integrated_flux_graph()` computes the carbon flux graph at each saved state from Cantera's net rates of progress and adds the graphs up, each multiplied by its time span. The sum is the carbon moved between each pair of species over the window, in kmol of carbon per m³. In each reaction, `pt.graphs.flux_graph()` sends each reactant's carbon first to the product closest to it in composition, so the carbon into and out of every species adds up to its net production. Cantera's `ReactionPathDiagram` skips every reaction it cannot parse, among them the peroxy-peroxy reactions such as 2 ac8h17o2 => 2 ac8h17o + O2, which carry at least 24% of the fuel's carbon at 700 K.

The summed graph still has hundreds of species. `figure_2_groups()` sorts them into the classes of the paper's Figure 2 by their LLNL names: the four iso-octyl radicals `ac8h17` to `dc8h17` are the class xC8H17, the alkylperoxy radicals `ac8h17o2` to `dc8h17o2` are xC8H17O2, and the other classes follow the same naming. Every species with seven or fewer carbon atoms goes in one class, and the C8 species outside the paper's scheme, such as the alkyl hydroperoxides and alkoxy radicals, go in another:

```python
def figure_2_groups(gas):
    """The species classes of the paper's Fig. 2, by LLNL species name, plus the remaining C8 species."""
    names = gas.species_names
    groups = {
        "iC8H18": [FUEL],
        "xC8H17": [s for s in names if s[1:] == "c8h17"],
        "xC8H17O2": [s for s in names if s[1:] == "c8h17o2"],
        "xC8H16OOH-y": [s for s in names if "c8h16ooh-" in s and not s.endswith("o2")],
        "xC8H16OOH-yO2": [s for s in names if "c8h16ooh-" in s and s.endswith("o2")],
        "iC8ket": [s for s in names if s.startswith("ic8ket")],
        "iC8H16": ["ic8h16", "jc8h16"],
        "cyclic ethers": [s for s in names if s.startswith("ic8eter")],
        "C7 and smaller": [s for s in names if 0 < gas.n_atoms(s, "C") < 8],
    }
    grouped = {s for species in groups.values() for s in species}
    groups["other C8"] = [s for s in names if gas.n_atoms(s, "C") == 8 and s not in grouped]
    return groups
```

`pt.graphs.lump()` adds up the flux between the classes, and `carbon_flux()` scales the lumped graph so each edge is a percentage of the carbon that leaves the fuel:

```python
def carbon_flux(gas, T0):
    """Carbon flux over the early states, lumped onto the Fig. 2 classes, in percent of the fuel's carbon."""
    states, spans, _ = early_states(gas, T0)
    graph = pt.graphs.integrated_flux_graph(gas, states, "C", spans)
    lumped = pt.graphs.lump(graph, figure_2_groups(gas))
    fuel_out = lumped.weights[lumped.index("iC8H18")].sum()
    return pt.graphs.Graph(lumped.names, 100.0 * lumped.weights / fuel_out)
```

`to_dot()` writes each lumped graph as Graphviz DOT text, with edges below 1% of the fuel's carbon left out and line widths in proportion to the flux. The page draws the DOT text with Graphviz in the browser.

## Results

The full script below converts the mechanism, runs the 42 ignitions, and computes the two flux graphs, in about 9 minutes on 8 processor cores; the two flux graphs take about 10 seconds each. The script saves the ignition plot to `iso_octane_low_temperature.png` and the flux graphs to `iso-octane-flux-700K.dot` and `iso-octane-flux-1100K.dot`.

![Log plot of ignition delay in ms, from 0.01 to 100, against 1000/T from 0.8 to 1.45, at 40 bar. Three model lines, for equivalence ratios 0.5, 1.0, and 2.0, rise from about 0.06 ms at 1000/T = 0.8. Between 1000/T = 1.1 and 1.3, inside a shaded band, the lean and stoichiometric lines flatten, the lean line near 16 ms and the stoichiometric line near 6 ms, before rising again to 46 ms and 34 ms at 1000/T = 1.45. The rich line flattens less. Open markers for the measurements of Fieweger et al. sit near the lines above 1000/T = 1.1 and below the lines at lower temperatures.](img/iso-octane-low-temperature.png)

**Figure 2.** Ignition delay of iso-octane-air at 40 bar against 1000/T, for equivalence ratios 0.5, 1.0, and 2.0: the LLNL mechanism in a constant-volume adiabatic reactor (lines) and the shock tube measurements of Fieweger et al. read from the paper's Figure 14 (markers). The shaded band is 770 K to 910 K, the NTC range the paper reports.

The ignition delays have the shape of the paper's Figure 14:

- **High temperature:** above 1000 K, the delays fall steeply with temperature, and the three equivalence ratios nearly meet at 1250 K, at 0.054 to 0.062 ms. For the stoichiometric mixture between 1083 K and 1190 K, the model sits within a factor of 1.42 of the measurements.
- **Flattening between 770 K and 910 K:** the stoichiometric delay grows only from 5.45 ms to 7.37 ms between 870 K and 769 K, while it grows from 0.96 ms to 3.64 ms between 1000 K and 909 K. The delay of the lean mixture stays between 15.8 ms and 16.4 ms from 833 K down to 769 K, and its step from 16.4 ms at 833 K to 15.8 ms at 800 K is the one step in the sweep where the delay falls as the temperature falls.
- **Equivalence ratio:** below about 1100 K, the rich mixture ignites first and the lean mixture last, as the paper describes below about 1150 K at 13 bar: at 800 K the delays are 3.0, 6.3, and 15.8 ms for equivalence ratios 2.0, 1.0, and 0.5.
- **Low temperature:** below 909 K, the stoichiometric delays run 1.4 to 2.7 times the measurements, and the gap widens below 800 K. The paper reports the same trend for its own model: "the mechanism consistently over-predicts the ignition delay time at low temperatures."

Each edge label in Figures 3 and 4 is the percentage of the carbon leaving iso-octane that moves along the edge while the first 20% of the fuel is consumed, and edges below 1% are left out.

```dot
--8<-- "docs/tutorials/img/iso-octane-flux-700K.dot"
```

**Figure 3.** Carbon flux between the species classes of the paper's Figure 2 at 700 K, stoichiometric, 40 bar, in percent of the carbon leaving iso-octane.

```dot
--8<-- "docs/tutorials/img/iso-octane-flux-1100K.dot"
```

**Figure 4.** Carbon flux between the same species classes at 1100 K.

- **700 K, the low-temperature route:** 96% of the fuel's carbon passes through the iso-octyl radicals to the alkylperoxy radicals xC8H17O2, and 1.1% goes to beta-scission. From xC8H17O2, 36% moves on to the hydroperoxyalkyl radicals xC8H16OOH-y. Half of that 36% adds a second O2 (17.7%) and forms the carbonylhydroperoxides iC8ket (14.6%), the low-temperature chain branching; most of the other half forms cyclic ethers (13.0%), a chain propagation step.
- **Alkyl hydroperoxide route at 700 K:** 56% of the fuel's carbon goes from xC8H17O2 to the alkyl hydroperoxides xC8H17O2H and alkoxy radicals xC8H17O, and from there to smaller species. Peroxy-peroxy reactions such as 2 ac8h17o2 => 2 ac8h17o + O2 carry at least 24% of the fuel's carbon along this route, reactions with HO2 about 10%, and reactions with the fuel about 5.5%. The paper's Figure 2 does not draw this route; the paper's sensitivity discussion names the reaction of the fuel with alkylperoxy radicals, iC8H18 + RO2 = R + RO2H, as the reaction with the highest negative sensitivity coefficient at the low temperatures of the shock tube.
- **1100 K, the high-temperature route:** 96% of the fuel's carbon passes through the iso-octyl radicals, and 93% leaves them by beta-scission to species with seven or fewer carbon atoms. O2 addition carries 1.0%. Another 4.3% leaves iso-octane directly for smaller species, the unimolecular decomposition of the fuel into two radicals that the paper's Figure 2 draws at the top.

## Limits

- **Digitized measurements:** the markers in Figure 2 are read from a 400 dpi render of the paper's Figure 14. Reading errors are a few percent in 1000/T and about 10% in the delay.
- **Ignition delay definition:** the paper does not state how its model or the measurements define the ignition delay. The script uses the largest rate of temperature rise.
- **Flux at reactions with several carbon species:** `pt.graphs.flux_graph()` assigns each reactant's carbon to the product closest to it in composition first. For a reaction such as iC8H18 + RO2 = R + RO2H, this rule sends the fuel's carbon to R and the peroxy radical's carbon to RO2H. The rule conserves carbon exactly. An atom-mapping method, which traces each carbon atom through the reaction, could assign a reaction that rearranges carbon skeletons between two large species differently.
- **Time window:** the flux graphs cover the time until 20% of the fuel is consumed. At 700 K that window falls in the first stage of the two-stage ignition, and later in the ignition the shares change.
- **Mechanism copy:** the paper describes its mechanism as about 3,600 elementary reactions among 860 species. The LLNL Version 2 files, with revision dates of 2004, convert to 857 species and 6480 reactions, and many reactions in the files are written as separate forward and reverse reactions.


## Full script

```python
--8<-- "docs/tutorials/iso_octane_low_temperature.py"
```
