# Mechanism Reduction with Error Propagation

This tutorial treats the 857-species LLNL iso-octane mechanism as a directed relation graph and rebuilds Figure 4 of Pepiot-Desjardins and Pitsch (2008). DRGEP stands for Directed Relation Graph with Error Propagation; DRG, for Directed Relation Graph. For each species, the tutorial computes the DRGEP coefficient \(R\), which estimates how much removing the species would change the fuel, then removes the species and measures the change. Plotting one against the other tests the paper's central claim: along the graph, the error from a removed species shrinks with every edge it crosses, so \(R\) predicts the error directly.

## Prerequisites

- Python 3.9 or newer.
- Cantera 3.0 or newer.
- Pantera; see [Installation](../installation.md).
- Matplotlib, for the plot at the end: `pip install matplotlib`.
- About 2.5 hours on 8 processor cores for the full run, and an internet connection to download the mechanism.

## Paper and figure

P. Pepiot-Desjardins and H. Pitsch, "An efficient error-propagation-based reduction method for large chemical kinetic mechanisms," *Combustion and Flame* 154:67-81, 2008, [doi:10.1016/j.combustflame.2007.10.020](https://doi.org/10.1016/j.combustflame.2007.10.020).

The paper's Figure 4 takes one case from its reduction of the LLNL iso-octane mechanism: the adiabatic, constant-volume ignition of a stoichiometric iso-octane-air mixture at 13 bar and 1000 K, with iso-octane as the only target. For each species, the figure plots the error in the iso-octane profile when that species alone is removed, against the species' coefficient \(R\). Filled circles use error propagation and fall along the line error = \(R\). Open circles use the same graph with DRG's selection, with no error propagation, and scatter far below the line, so \(R\) without error propagation overstates the error of many species by orders of magnitude.

## Pantera model

Cantera converts the mechanism, holds it, and integrates each ignition with CVODES, the stiff ODE solver from the SUNDIALS library. Pantera's `pt.graphs` module builds the paper's directed relation graph at each saved state and runs the two path searches. The tutorial script, in Python and NumPy, runs the ignitions, scales the coefficients over time, removes species one at a time, and measures the error, with one worker process per processor core.

```mermaid
flowchart TB
    subgraph setup["tutorial script, setup: Python"]
        direction TB
        files["download(), convert(): LLNL Version 2 files to Cantera YAML"]
        ignite["ignite(): constant-volume ignition, saving every 10th state"]
    end
    subgraph pantera["Pantera"]
        direction TB
        imp["import_chemkin(permissive=True)"]
        relation["pt.graphs.drgep_graph(): the paper's Eq. (4) at one state"]
        paths["strongest_paths() and widest_paths(): R with and without error propagation"]
    end
    subgraph cantera["Cantera"]
        direction TB
        ck["ck2yaml converter"]
        sol["Solution: 857 species, 6480 reactions, rate multipliers"]
        cvodes["IdealGasReactor and ReactorNet: CVODES integrates each ignition"]
    end
    subgraph analysis["tutorial script, analysis: Python, NumPy, multiprocessing"]
        direction TB
        coeff["scaling(), coefficients(): the paper's Eqs. (16)-(20)"]
        removal["removal_errors(): each species removed in turn, 8 worker processes"]
        error["fuel_error(): fuel profile against the progress variable"]
    end
    files --> imp
    imp --> ck
    ck --> sol
    ignite --> cvodes
    sol --> cvodes
    cvodes -->|"saved states"| coeff
    relation --> paths
    paths -->|"R at each saved state"| coeff
    cvodes -->|"fuel and progress histories"| removal
    removal --> error
```

**Figure 1.** Division of labor in the reduction test: the tutorial script runs the ignitions and the error measurements, Pantera builds the graphs and runs the path searches, and Cantera holds the mechanism and integrates each ignition.

## Mechanism files

LLNL publishes the iso-octane mechanism of Curran, Gaffuri, Pitz, and Westbrook (2002) as Version 2 on its [archived mechanisms page](https://combustion.llnl.gov/archived-mechanisms/alkanes/isooctane-version-2), in Chemkin format: a mechanism file, a thermodynamic file, and a transport file. The script downloads the mechanism and thermodynamic files and checks their SHA-256 checksums. Ignition in a closed reactor needs no transport data, so the script leaves the transport file out.

Two parts of the files stop a plain conversion:

- **Repeated thermodynamic entry:** the thermodynamic file lists `ch3chcoch3` twice, with different coefficients. Chemkin keeps the first entry, and `pt.import_chemkin(permissive=True)` makes Cantera's `ck2yaml` converter keep the first entry as well.
- **Undeclared duplicate reactions:** some reactions with a generic third body M repeat reactions written with an explicit collider, such as `hocho + M => co + h2o + M` and `hocho + oh => co + h2o + oh`. Cantera asks how to treat each pair, and the line `explicit-third-body-duplicates: mark-duplicate` in the phase entry keeps both reactions as duplicates.

```python
def convert(work_dir):
    """
    Convert to Cantera YAML. Ignition needs no transport data, so the transport file is
    left out. The thermo file lists ch3chcoch3 twice; ck2yaml keeps the first entry, as
    Chemkin does. Some third-body reactions repeat an explicit-collider reaction, which
    the YAML marks as duplicates.
    """
    work_dir = Path(work_dir)
    path = pt.import_chemkin(work_dir / FILES["mech"], thermo=work_dir / FILES["thermo"],
                             name="llnl_ic8_v2", directory=work_dir, permissive=True)
    text = path.read_text()
    assert text.count("  kinetics: gas\n") == 1
    path.write_text(text.replace("  kinetics: gas\n",
                                 "  kinetics: gas\n  explicit-third-body-duplicates: mark-duplicate\n"))
    return path
```

The converted mechanism has 857 species and 6480 reactions. The paper describes its copy of the mechanism as 850 species and 7212 reactions; the paper does not say how it counted reactions, and the LLNL file itself carries a revision date of 2004, after the 2002 paper.

## Direct interaction coefficients

The graph's nodes are species. The paper's Eq. (4) weights the edge from species \(A\) to species \(B\) by the net contribution of the reactions involving \(B\) to the source term of \(A\), over the larger of \(A\)'s production \(P_A\) and consumption \(C_A\):

$$
r_{AB} = \frac{\left|\sum_i \nu_{i,A}\,\omega_i\,\delta_B^i\right|}{\max(P_A, C_A)},
\qquad
P_A = \sum_i \max(0, \nu_{i,A}\,\omega_i),
\qquad
C_A = \sum_i \max(0, -\nu_{i,A}\,\omega_i)
$$

where \(\nu_{i,A}\) is the net stoichiometric coefficient of \(A\) in reaction \(i\), \(\omega_i\) the net rate of reaction \(i\), and \(\delta_B^i\) is 1 when reaction \(i\) involves \(B\) and 0 otherwise. `pt.graphs.drgep_graph()` builds this graph from Cantera's stoichiometric coefficients and net rates of progress:

```python
def drgep_graph(gas):
    """
    Direct interaction coefficients of DRGEP at the gas's current state: r[A, B], the net
    contribution of reactions involving B to A's source term over the larger of A's
    production and consumption (Pepiot-Desjardins and Pitsch 2008, Eqs. 4-6).
    """
    nuw = (gas.product_stoich_coeffs - gas.reactant_stoich_coeffs) * gas.net_rates_of_progress
    involved = (gas.product_stoich_coeffs + gas.reactant_stoich_coeffs) > 0
    scale = np.maximum(np.maximum(nuw, 0).sum(axis=1), np.maximum(-nuw, 0).sum(axis=1))[:, None]
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.where(scale > 0, np.abs(nuw @ involved.T) / scale, 0.0)
    np.fill_diagonal(r, 0.0)
    return Graph(gas.species_names, r)
```

## Error propagation

A species two or more edges away from the target affects the target only through the species in between. DRG and DRGEP differ in how they combine the edges along a path from the target \(T\) to a species \(S\):

- **DRG, no error propagation:** a path is as strong as its weakest edge, and \(S\) keeps the strongest such path, the paper's Eqs. (12) and (13). `pt.graphs.widest_paths()` finds this value with a bottleneck version of Dijkstra's search.
- **DRGEP, error propagation:** a path's strength is the product of its edge weights, so the error shrinks at every edge, and \(S\) keeps the strongest path, Eqs. (14) and (15). `pt.graphs.strongest_paths()` finds this value with Dijkstra's search on products.

Every edge weight lies between 0 and 1, so a product is never larger than the weakest edge, and \(R\) with error propagation is never larger than \(R\) without.

## Scaling over time

A coefficient computed at one state says nothing about whether the target is changing at that state. The paper scales each state's coefficients by how active the target is there, Eqs. (16) to (19): for each element, the target's share of the element's net exchange between species, divided by that share's largest value over the run, and then the largest of these ratios over the elements. The final coefficient of each species is the largest scaled value over all saved states, Eq. (20):

```python
def coefficients(gas, states):
    """
    R of each species for the fuel, the paper's Eq. (20) with one target: the largest
    scaled path coefficient over the sampled states, with error propagation (strongest
    path, Eqs. 14-15) and without (weakest link, Eqs. 12-13), both on Eq. (4) graphs.
    """
    alpha = scaling(gas, states)
    with_ep, without_ep = np.zeros(gas.n_species), np.zeros(gas.n_species)
    for a, state in zip(alpha, states):
        gas.state = state
        graph = pt.graphs.drgep_graph(gas)
        with_ep = np.maximum(with_ep, a * np.array(list(pt.graphs.strongest_paths(graph, [FUEL]).values())))
        without_ep = np.maximum(without_ep, a * np.array(list(pt.graphs.widest_paths(graph, [FUEL]).values())))
    return dict(zip(gas.species_names, with_ep)), dict(zip(gas.species_names, without_ep))
```

The detailed run saves every 10th integrator step, 381 states in all, and the coefficients over those states take about 2 minutes.

## Removing a species

Removing a species from a mechanism removes every reaction the species takes part in. Loading the 857-species mechanism takes about 10 seconds, so the script removes a species from the loaded mechanism by setting the rate multiplier of each of those reactions to zero, runs the ignition, and puts the multipliers back:

```python
def removal_error(species):
    """Fuel error from removing ``species``: every reaction it takes part in gets a rate multiplier of zero."""
    k = _gas.species_index(species)
    involved = np.flatnonzero(_gas.reactant_stoich_coeffs[k] + _gas.product_stoich_coeffs[k])
    for i in involved:
        _gas.set_multiplier(0.0, i)
    try:
        return fuel_error(_reference, ignite(_gas))
    finally:
        for i in involved:
            _gas.set_multiplier(1.0, i)
```

Each ignition runs to 10 ms, about three times the 3.0 ms ignition delay, and takes about 15 seconds on one core. `removal_errors()` spreads the 856 removals over worker processes with Python's `multiprocessing.Pool`, each worker loading the mechanism once.

## Error measure

The paper measures the error in the fuel against a progress variable, \(Y_C = Y_\mathrm{CO} + Y_\mathrm{CO_2} + Y_\mathrm{H_2O}\) for this case, after rescaling each run to the same final state, so a shift in ignition time alone does not count as error. The paper does not print the formula. The script uses this version: each run's progress variable is divided by its own final value, giving a progress \(c\) from 0 to 1, and the error is the integral of the difference between the two fuel profiles over \(c\), relative to the integral of the detailed fuel profile:

$$
E = \frac{\int_0^1 \left|Y_F^\text{removed}(c) - Y_F^\text{detailed}(c)\right| dc}{\int_0^1 Y_F^\text{detailed}(c)\, dc}
$$

The error is capped at 1, as the paper caps it at 100%, and a run that does not reach half the detailed final progress counts as error 1.

```python
def fuel_error(reference, run):
    """
    Integrated error in the fuel profile against the progress variable, each run's progress
    scaled by its own final value, relative to the integral of the detailed fuel profile.
    A run that does not reach half the detailed final progress counts as error 1.
    """
    (_, f0, c0, _), (_, f1, c1, _) = reference, run
    if c1[-1] < 0.5 * c0[-1]:
        return 1.0
    grid = np.linspace(0.0, 1.0, 401)
    profile = [np.interp(grid, np.maximum.accumulate(c / c[-1]), f) for f, c in ((f0, c0), (f1, c1))]
    return min(1.0, np.trapezoid(np.abs(profile[1] - profile[0]), grid) / np.trapezoid(profile[0], grid))
```

## Results

The full script below converts the mechanism, runs the detailed ignition, computes both coefficients for all 857 species, and runs the 856 removal ignitions, in about 2 hours 25 minutes on 8 processor cores. The detailed mixture ignites at 3.01 ms. The script saves the plot to `drgep_iso_octane.png`:

![Log-log scatter plot of the error on iso-octane from removing each species, from 1e-10 to 1, against the coefficient R, from 1e-10 to 1, with the line error = R. Blue filled points, with error propagation, follow the line from R = 1e-5 up to 1, and sit on a flat floor near an error of 3e-6 for smaller R. Gray open points, without error propagation, crowd at R between 1e-3 and 1 and spread down to the floor, far below the line.](img/drgep-iso-octane.png)

**Figure 2.** Error on iso-octane from removing each species alone, against the species' coefficient \(R\), with error propagation (filled) and without (open), for the constant-volume ignition of stoichiometric iso-octane-air at 13 bar and 1000 K. The line marks error = \(R\).

The plot has the shape of the paper's Figure 4:

- **With error propagation:** above the numerical floor, the points follow the line error = \(R\). For the 364 species with \(R > 10^{-5}\), the correlation between log error and log \(R\) is 0.92. Of the 198 species whose removal changes the fuel by more than \(10^{-4}\), 179 have an \(R\) within a factor of 10 of that error.
- **Without error propagation:** most species get a large \(R\) whatever their error, so the open points pile up at the right of the plot and spread down to the floor. Of the same 198 species, 40 have an \(R\) within a factor of 10 of their error, and the correlation over the 832 species with \(R > 10^{-5}\) is 0.67.
- **Reduction at one threshold:** at a threshold of 0.01, the coefficient without error propagation keeps 526 species, and the coefficient with error propagation keeps 63.
- **No ignition:** removing O2, OH, CH2O, or CH3O stops ignition within 10 ms, so those four species sit at error 1.

## Limits

- **Error floor:** removing a species whose \(R\) is below about \(10^{-6}\) still gives an error near \(3 \times 10^{-6}\), the noise of the integration and of the interpolation onto the progress variable. The paper's floor sits near \(10^{-7}\) and the paper attributes it to numerics and grid resolution. Tighter integrator tolerances would lower the floor here, at the cost of a longer run.
- **Error measure:** the paper does not print the formula for its integrated error, so the formula in the Error measure section is a reconstruction from the paper's description. The plot's vertical axis depends on that choice.
- **Coefficients:** the script follows the paper's Eqs. (4), (12) to (20) for one target. The paper smooths production rates with a top-hat filter over about 20 time steps; the script samples every 10th step with no filter.
- **Mechanism copy:** the LLNL Version 2 files carry revision dates of 2004 and convert to 857 species and 6480 reactions, against the 850 species and 7212 reactions the paper reports.
- **One case:** Figure 4 tests one ignition condition. The paper's full reduction, Figures 7 and 8, adds the group-based coefficients and the integrity check over a range of pressures, temperatures, and equivalence ratios, which this tutorial does not run.

## Full script

```python
--8<-- "docs/tutorials/drgep_iso_octane.py"
```
