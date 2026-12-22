# Skeletal Mechanism by Directed Relation Graph

This tutorial reduces a 70-species ethylene mechanism to a skeletal mechanism with the directed relation graph method of Lu and Law (2005), and compares the ignition delays of the two mechanisms. Before any reduction can start, the published mechanism files have to be patched: as downloaded, Cantera cannot read them, and one species' thermodynamic data carries a sign error that converts without complaint.

## Prerequisites

- Python 3.9 or newer.
- Cantera 3.0 or newer.
- Pantera; see [Installation](../installation.md).
- Matplotlib, for the plot at the end: `pip install matplotlib`.
- Network access, to download the mechanism files the first time the script runs.

## Paper and figures

T. Lu and C. K. Law, "[A directed relation graph method for mechanism reduction](https://doi.org/10.1016/j.proci.2004.08.145)," Proceedings of the Combustion Institute 30:1333-1341, 2005.

The paper reduces the ethylene-air mechanism of Z. Qin, V. V. Lissianski, H. Yang, W. C. Gardiner, S. G. Davis, and H. Wang, "[Combustion chemistry of propane: a case study of detailed reaction mechanism optimization](https://web.archive.org/web/20240421071413/https://web.stanford.edu/group/haiwanglab/USC%20Mech%20II/Mechanisms/C3-opt/c3_opt.pdf)," Proceedings of the Combustion Institute 28:1663-1669, 2000: 70 species and 463 reactions. Two figures of the paper are rebuilt here:

- **The paper's Figure 2:** the number of species in the skeletal mechanism against the threshold \(\varepsilon\), from 0.01 to 1. The paper picks \(\varepsilon = 0.16\), which gives 33 species and 205 reactions.
- **The paper's Figure 6:** ignition time against initial temperature, 1000 to 1800 K, at constant pressure and enthalpy, for 0.1, 1, and 30 atm and equivalence ratios 0.6, 1.0, and 1.5, with the detailed and skeletal mechanisms.

The paper samples its reduction states from perfectly stirred reactors and from autoignition, at 0.1 to 30 atm, equivalence ratios 0.7 to 1.3, and initial temperatures 1000 to 1800 K for autoignition.

## Pantera model

The tutorial has two parts: a pipeline that turns the published Chemkin files into a detailed and a skeletal mechanism, and the ignition reactor that samples states for the reduction and compares the two mechanisms. Cantera converts the files, holds both mechanisms, and integrates the ignition in time with CVODES, the stiff ODE solver from the SUNDIALS library. Pantera wraps the conversion, the cut to the kept species, and the ignition reactor, and its `pt.graphs` module builds the directed relation graph and runs the graph search. The tutorial script, in Python and NumPy, fixes the published files, samples the states, and calls `pt.graphs` at each state. The script's numbered steps run in order.

```mermaid
flowchart TB
    subgraph script["tutorial script: Python and NumPy"]
        direction TB
        s1["1. download(), patch(): fetch and fix the Qin et al. 2000 Chemkin files"]
        s2["2. sample_states(): autoignition states at 0.1-30 atm"]
        s3["3. relation_graphs(): a directed relation graph at each sampled state"]
        s4["4. skeletal_species(): union of the species reached from C2H4, N2, and Ar"]
        s5["5. ignition_delay(): detailed and skeletal mechanisms against temperature"]
        s1 --> s2 --> s3 --> s4 --> s5
    end
    subgraph pantera["Pantera"]
        direction TB
        imp["import_chemkin(): Chemkin files to Cantera YAML"]
        auto["AutoignitionReactor, PanteraReactorNet, autoignition_time()"]
        sub["subset_mechanism(): kept species and every reaction among them"]
        graphs["pt.graphs: drg_graph() for the paper's r_AB, reachable() for the search"]
    end
    subgraph cantera["Cantera"]
        direction TB
        ck["ck2yaml converter"]
        sol["Solution: the 70-species detailed mechanism and the skeletal mechanism"]
        net["ConstPressureReactor and ReactorNet: CVODES integrates the ignition"]
    end
    s1 --> imp
    s2 --> auto
    s5 --> auto
    s4 --> sub
    s3 --> graphs
    s4 --> graphs
    imp --> ck
    auto --> net
    sub --> sol
    ck --> sol
    graphs -.-> sol
```

**Figure 1.** Division of labor in the reduction: the tutorial script fixes the files and writes the reduction steps, Pantera supplies the conversion, the cut to the kept species, the ignition reactor, and the graphs, and Cantera supplies the converter, the mechanisms, and the time integration. The dotted arrow marks `drg_graph()` reading the stoichiometric coefficients and net rates of progress from the detailed mechanism.

- **Mechanism pipeline:** `pt.import_chemkin()` converts the patched files to Cantera YAML, and `pt.subset_mechanism()` keeps the species the directed relation graph picks, with every reaction among them. The [Mechanisms](../mechanisms.md#importing-a-chemkin-mechanism) page covers both functions.
- **Reactor:** [`AutoignitionReactor`](../reactors.md#autoignitionreactor), a constant-pressure adiabatic reactor built on Cantera's `ConstPressureReactor`, with no wall or reservoir.
- **Network:** `autoignition_time()` builds its own [`PanteraReactorNet`](../reactor-networks.md#panterareactornet) for each ignition delay. `sample_states()` builds the network by hand, steps the network through ignition with `net.advance()` and `net.step()`, and copies the gas state at each sample point.

## Directed relation graph

Each species is a node. Species \(A\) depends on species \(B\) when removing \(B\) would change the production rate of \(A\). The paper measures that dependence by the share of \(A\)'s production that runs through reactions involving \(B\), its Eqs. (4) and (5):

$$
r_{AB} = \frac{\sum_i \left| \nu_{A,i} \, \omega_i \, \delta_{B,i} \right|}{\sum_i \left| \nu_{A,i} \, \omega_i \right|},
\qquad
\delta_{B,i} =
\begin{cases}
1 & \text{if reaction } i \text{ involves } B \\
0 & \text{otherwise}
\end{cases}
$$

where \(\nu_{A,i}\) is the net stoichiometric coefficient of \(A\) in reaction \(i\) and \(\omega_i\) is the net rate of reaction \(i\). A species that appears only as a third body does not count as involved. The graph has an edge from \(A\) to \(B\) when \(r_{AB} \ge \varepsilon\). The skeletal mechanism keeps every species reachable along edges from a starting set: here the fuel, C2H4, and the inert species N2 and AR. The paper builds the graph and searches it at each sample point separately, and the skeletal mechanism is the union of the species kept at every point.

## Mechanism files

The Wang lab publishes the Qin et al. mechanism at [https://web.stanford.edu/group/haiwanglab/USC%20Mech%20II/Mechanisms/C3-opt/](https://web.stanford.edu/group/haiwanglab/USC%20Mech%20II/Mechanisms/C3-opt/) as three Chemkin files: the reactions in `Mech.txt`, the thermodynamic data in `thermo.txt`, and the transport data in `trandat.txt`. The script downloads the Wayback Machine snapshots of the three files, listed with their checksums in Patching the published files, once into a working directory:

```python
ARCHIVE = {
    "Mech.txt": "https://web.archive.org/web/20261220233725id_/https://web.stanford.edu/group/haiwanglab/USC%20Mech%20II/Mechanisms/C3-opt/Mech.txt",
    "thermo.txt": "https://web.archive.org/web/20261220233732id_/https://web.stanford.edu/group/haiwanglab/USC%20Mech%20II/Mechanisms/C3-opt/thermo.txt",
    "trandat.txt": "https://web.archive.org/web/20261220233821id_/https://web.stanford.edu/group/haiwanglab/USC%20Mech%20II/Mechanisms/C3-opt/trandat.txt",
}


def download(work_dir):
    """Download the three Chemkin files into work_dir/original, once, and check their checksums."""
    original = Path(work_dir) / "original"
    original.mkdir(parents=True, exist_ok=True)
    for name in FILES.values():
        if not (original / name).exists():
            urllib.request.urlretrieve(ARCHIVE[name], original / name)
        digest = hashlib.sha256((original / name).read_bytes()).hexdigest()
        assert digest == SHA256[name], (
            f"{name} differs from the version the patches were written for"
        )
    return original
```

The `id_` after each timestamp asks the Wayback Machine for the file's original bytes, without its page banner.

## Patching the published files

The patches below were worked out with these versions:

- **Cantera:** 3.2.0, whose `ck2yaml` gives the error messages quoted below.
- **Pantera:** 3.5.1.
- **Mechanism files:** downloaded from the Wang lab page on 2026-12-20 and archived the same day. The server dates all three files 2013-10-23 (`Last-Modified` header). Wayback Machine snapshots of the same day hold byte-identical copies, with these SHA-256 checksums:
    - [`Mech.txt`](https://web.archive.org/web/20261220233725/https://web.stanford.edu/group/haiwanglab/USC%20Mech%20II/Mechanisms/C3-opt/Mech.txt): `cf77e5338094c4b2288d16e75f8f4bac322bad698b108a4a0a229fe9a208cbb0`
    - [`thermo.txt`](https://web.archive.org/web/20261220233732/https://web.stanford.edu/group/haiwanglab/USC%20Mech%20II/Mechanisms/C3-opt/thermo.txt): `216e730a98dc1804ffcff1d2335464946e9c78507a1a5d7c40f1cd73938bfacb`
    - [`trandat.txt`](https://web.archive.org/web/20261220233821/https://web.stanford.edu/group/haiwanglab/USC%20Mech%20II/Mechanisms/C3-opt/trandat.txt): `753370e761ddb566d48613652473b80aac15500e9a25da89798ab96815b28322`

The script checks each download against the checksums above and stops before any patch runs if a file differs.

Cantera's Chemkin converter, `ck2yaml`, cannot convert the files as published. Each fix below uncovers the next problem:

1. **Byte-order mark:** `thermo.txt` starts with a UTF-8 byte-order mark, three invisible bytes in front of the `THERMO` keyword. `ck2yaml` does not see the keyword, reads no thermodynamic data at all, and reports `No thermo data found for species 'H2'`, and the same for every one of the 70 species.
2. **End marker:** the thermodynamic data ends with `ENDOFDATA`, which `ck2yaml` does not recognize as the end of the section: `Unparsable lines while reading thermo data in thermo.txt ... ENDOFDATA`.
3. **Repeated transport entries:** `trandat.txt` lists C4H6 three times, with Lennard-Jones diameters of 5.180 and 5.176 Å, and C4H, C4H2, and C4H2OH twice each: `Duplicate transport data for species 'C4H6'`. The script keeps the first entry for each species.
4. **Sign error:** with the first three fixes the files convert, and Cantera's validation then warns that CH2CHO's heat capacity jumps from \(c_p/R = 26.1\) to 11.7 at the 1000 K midpoint of its two polynomials. The fourth coefficient of the low-temperature polynomial reads `0.71585831E-08`; GRI 3.0's CH2CHO entry has the same digits as `-7.15858310E-09`. A copy of the same entry under the name C2H3O, a species the mechanism does not use, has the same typo. This error is the dangerous one: without validation, the mechanism converts and runs with wrong CH2CHO thermochemistry.

The script patches copies of the files and leaves the downloads untouched. Each patch checks that the text it replaces appears in the published file the expected number of times, so the script fails loudly if the files on the server change:

```python
def replace(text, old, new, count=1):
    """Replace old with new, and fail loudly if the published file has changed."""
    assert text.count(old) == count, (
        f"expected {count} of {old!r} in the published file"
    )
    return text.replace(old, new)


thermo = replace(thermo, b"\xef\xbb\xbfTHERMO", b"THERMO")
# The section ends with ENDOFDATA, which Cantera's ck2yaml does not recognize
thermo = replace(thermo, b"ENDOFDATA", b"END")
# CH2CHO's fourth low-temperature coefficient lost its minus sign (GRI 3.0 has
# -7.15858310E-09); the unused copy of the entry under the name C2H3O has the same typo
thermo = replace(
    thermo,
    b" 0.71585831E-08 0.28673851E-11",
    b"-0.71585831E-08 0.28673851E-11",
    count=2,
)
```

## Converting with `import_chemkin`

`pt.import_chemkin()` runs `ck2yaml` on the patched files and writes the YAML mechanism, here into the working directory. The patched files convert to 70 species and 463 reactions, the counts the paper gives, and pass Cantera's validation with no warnings:

```python
def convert(work_dir):
    """Convert to Cantera YAML, without transport data, marking third-body duplicates."""
    work_dir = Path(work_dir)
    path = pt.import_chemkin(work_dir / FILES["mech"], thermo=work_dir / FILES["thermo"],
                             name="llnl_ic8_v2", directory=work_dir, permissive=True)
    text = path.read_text()
    assert text.count("  kinetics: gas\n") == 1
    path.write_text(text.replace("  kinetics: gas\n",
                                 "  kinetics: gas\n  explicit-third-body-duplicates: mark-duplicate\n"))
    return path
```

## Sampling states

The reduction needs reactor states that cover the chemistry the skeletal mechanism must reproduce. The script runs ethylene-air autoignition at the paper's reduction conditions, 0.1, 1, and 30 atm, equivalence ratios 0.7, 1.0, and 1.3, and 1000 to 1800 K in steps of 200 K, and saves 40 states from each run. Twenty states are spaced logarithmically in time through the induction period, where the radical pool builds and the ignition delay is decided. Twenty more are spaced evenly in temperature through ignition, up to 90% of the temperature rise:

```python
for t in tau * np.logspace(-4, -0.05, n):
    net.advance(t)
    states.append(reactor.phase.state.copy())
```

That gives 1800 states. Sampling only by temperature would skip the induction period, where the ignition delay is set.

## Relation graph

`pt.graphs.drg_graph()` evaluates Eq. (4) for every pair of species at the gas's current state, with a few array operations on Cantera's stoichiometric coefficients and net rates of progress, and returns a `pt.graphs.Graph` whose edge weights are the \(r_{AB}\):

```python
def drg_graph(gas):
    """Directed Relation Graph (DRG) coefficients r[A, B] at the current state (Lu and Law 2005, Eq. 4)."""
    nu = gas.product_stoich_coeffs - gas.reactant_stoich_coeffs
    # involved[B, i] is True when reaction i has B as a reactant or product
    involved = (gas.product_stoich_coeffs + gas.reactant_stoich_coeffs) > 0
    contrib = np.abs(nu * gas.net_rates_of_progress)
    total = contrib.sum(axis=1)[:, None]
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.where(total > 0, (contrib @ involved.T) / total, 0.0)
    np.fill_diagonal(r, 0.0)
    return Graph(gas.species_names, r)
```

`relation_graphs()` builds one graph at each sampled state:

```python
def relation_graphs(gas, states):
    """The paper's r_AB, Eq. (4), at each sampled state, as pt.graphs directed relation graphs."""
    graphs = []
    for state in states:
        gas.state = state
        graphs.append(pt.graphs.drg_graph(gas))
    return graphs
```

`pt.graphs.reachable()` runs the search from the starting set along edges with \(r_{AB} \geq \varepsilon\). The skeletal species are the union over all states:

```python
def skeletal_species(gas, graphs, eps, start=START):
    """Union over sample points of every species reachable from the starting set along edges r >= eps."""
    keep = set().union(*(pt.graphs.reachable(g, start, eps) for g in graphs))
    return [name for name in gas.species_names if name in keep]
```

Taking the largest \(r_{AB}\) over all states first and searching once gives a different, much larger mechanism: one path can then string together edges from different states, and at \(\varepsilon = 0.16\) all 70 species survive.

## Skeletal mechanism

At \(\varepsilon = 0.16\) the reduction keeps 58 species and 354 reactions. `pt.subset_mechanism()` builds the skeletal mechanism from the kept species and every reaction among them:

```python
species = skeletal_species(detailed, graphs, EPS)
skeletal = pt.subset_mechanism(str(path), species)
```

The removed species are C2H6, C3H8, C4H612, C4H7, C4H81, C5H5O, C5H6, CH3CCH2, CH3CHO, CH3OH, HCCOH, and iC3H7. The species count against \(\varepsilon\) stays at 70 up to about 0.03, falls to 58 at 0.16 and 50 at 0.25, and then drops steeply between 0.3 and 0.6, to 14 species at 0.63.

## Results

The full script below downloads, patches, converts, samples, reduces, and compares 162 ignition delays in about 2 minutes. The largest difference in ignition delay between the skeletal and detailed mechanisms, over 1000 to 1800 K in steps of 100 K, with the detailed mechanism as the baseline:

| Equivalence ratio | 0.1 atm | 1 atm | 30 atm |
|---:|---:|---:|---:|
| 0.6 | 0.5% | 1.4% | 2.8% |
| 1.0 | 0.4% | 1.1% | 2.3% |
| 1.5 | 0.6% | 1.1% | 3.0% |

The equivalence ratios 0.6 and 1.5 lie outside the 0.7 to 1.3 range the reduction sampled, and the skeletal mechanism still holds within 3% there.

The script saves the species count against the threshold and the ignition delays to `ethylene_skeletal_mechanism.png`. The dashed line in the first panel marks \(\varepsilon = 0.16\). Solid curves use the detailed mechanism and open circles the skeletal mechanism:

![Left: the number of species in the skeletal mechanism against the threshold epsilon on a log scale, flat at 70 up to 0.03, 58 at 0.16, and falling steeply between 0.3 and 0.6. Right three panels: ignition delay against initial temperature from 1000 to 1800 K for equivalence ratios 0.6, 1.0, and 1.5, at 0.1, 1, and 30 atm. The skeletal mechanism's open circles sit on the detailed mechanism's curves in every panel.](img/ethylene-skeletal-mechanism.png)

**Figure 2.** Species count against threshold (left) and ignition delay with the detailed and skeletal mechanisms (right three panels), after the paper's Figures 2 and 6.

## Limits

This tutorial is for teaching and demonstration only. It shows how to set up the paper's reduction in Pantera: getting and patching the published mechanism, converting it, sampling states, building the relation graph, and checking the skeletal mechanism against the detailed one. It is not a rigorous reproduction of the paper's skeletal mechanism, and the differences below are starting points for anyone who wants to analyze them:

- **Species count:** the reduction here keeps 58 species at \(\varepsilon = 0.16\), where the paper keeps 33. The paper's 33 species stop at C3, with no C4 to C6 species and no aromatics, while the reduction here at \(\varepsilon = 0.16\) keeps C4 to C6 species, benzene (A1) among them.
- **Sample states:** the paper samples perfectly stirred reactors as well as autoignition, and says it used more than 1000 sample points without saying how it placed them in time. The reduction here samples autoignition only, with the placement described in Sampling states. The species count at a given \(\varepsilon\) depends on both choices, because the skeletal mechanism is a union over every sample.
- **Patched mechanism:** the detailed mechanism here is the published files with four patches. The paper's authors ran the mechanism through their own codes, and those codes may have read the original files differently.
- **Reduced mechanism:** the paper goes on to a 16-step reduced mechanism with quasi-steady-state species chosen by computational singular perturbation. This tutorial stops at the skeletal mechanism.

## Full script

The script lives at `docs/tutorials/ethylene_skeletal_mechanism.py` in the Pantera repository. Run `python ethylene_skeletal_mechanism.py` to download, patch, and convert the mechanism into a `qin2000` directory, run the reduction and the ignition comparison, and save the plot.

```python
--8<-- "docs/tutorials/ethylene_skeletal_mechanism.py"
```
