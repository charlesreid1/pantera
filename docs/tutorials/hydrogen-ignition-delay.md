# Hydrogen Ignition Delay

This tutorial rebuilds the ignition delay of stoichiometric hydrogen-air against temperature at 1, 10, and 50 atm, with detailed and skeletal chemistry, after Figure 3 of Sánchez and Williams (2014). It then computes the crossover temperature, where chain branching overtakes chain termination, and finds the reactions that control the delay on each side of that temperature.

## Prerequisites

- Python 3.9 or newer.
- Cantera 3.0 or newer.
- Pantera; see [Installation](../installation.md).
- Matplotlib, for the plot at the end: `pip install matplotlib`.

## Paper and figure

A. L. Sánchez and F. A. Williams, "[Recent advances in understanding of flammability characteristics of hydrogen](https://doi.org/10.1016/j.pecs.2013.10.002)," Progress in Energy and Combustion Science 41:1-55, 2014.

Figure 3 of the review plots the ignition time of a stoichiometric hydrogen-air mixture in an adiabatic, constant-pressure, homogeneous reactor, against \(1000/T\) from 0.5 to 1.2 (2000 K down to 833 K), at 1, 10, and 50 atm. The ignition time is the time of the inflection point of the temperature history, where \(dT/dt\) peaks. Solid curves use the review's detailed San Diego mechanism (Table 1, 20 reversible reactions among 8 reactive species), and dashed curves use its 12-step skeletal mechanism (Table 2). The two sets of curves lie almost on top of each other.

## Pantera model

The review's reactor is adiabatic, homogeneous, and held at constant pressure. Cantera holds the chemistry and integrates the reactor in time with CVODES, the stiff ODE solver from the SUNDIALS library. Pantera trims the mechanism, supplies the constant-pressure reactor, and steps the network until \(dT/dt\) peaks. The tutorial script, in plain Python, builds the skeletal mechanism and the mixture, then runs the sweep, the crossover bisection, and the sensitivity loop. The crossover bisection runs no reactor: `crossover_temperature()` reads forward rate constants straight from the Cantera `Solution`.

```mermaid
flowchart TB
    subgraph setup["tutorial script, setup: Python"]
        direction TB
        mech["mechanism(): detailed, or the 12 reactions of Table 2 as a skeletal Solution"]
        delay["ignition_delay(): stoichiometric H2-air at T and P"]
    end
    subgraph pantera["Pantera"]
        direction TB
        subset["subset_mechanism(): San Diego mechanism, H2-O2 species, N2, Ar"]
        reactor["AutoignitionReactor: constant pressure, adiabatic"]
        ait["autoignition_time(): builds a PanteraReactorNet, steps to the dT/dt peak"]
    end
    subgraph cantera["Cantera"]
        direction TB
        gas["Solution: thermodynamics, kinetics, rate multipliers"]
        cpr["ConstPressureReactor"]
        cvodes["ReactorNet: CVODES integrates the reactor"]
    end
    subgraph analysis["tutorial script, analysis: Python and NumPy"]
        direction TB
        sweep["main(): 71 temperatures, 3 pressures, 2 mechanisms"]
        sens["delay_sensitivity(): each rate constant times 1.05, rerun"]
        cross["crossover_temperature(): bisection on 2 k_branching = k_termination"]
    end
    mech --> subset
    subset --> gas
    delay --> reactor
    gas --> cpr
    reactor --> cpr
    delay --> ait
    cpr --> cvodes
    ait --> cvodes
    cvodes -->|"ignition delay"| sweep
    cvodes -->|"ignition delay"| sens
    gas -.-> cross
```

**Figure 1.** Division of labor in the hydrogen ignition model: the tutorial script builds the mechanisms and the mixture and runs the analyses, Pantera supplies the trimmed mechanism, the constant-pressure reactor, and the stepping, and Cantera supplies the chemistry and the time integration. The dotted arrow marks the crossover bisection, which reads forward rate constants from the `Solution` and runs no reactor.

- **Mechanism:** `pt.subset_mechanism()` cuts the hydrogen-oxygen species and their reactions out of the bundled San Diego mechanism, as on the [Species subsets](../mechanisms.md#species-subsets) section of the Mechanisms page. The skeletal mechanism is a second `Solution` built from 12 of those reactions.
- **Reactor:** [`AutoignitionReactor`](../reactors.md#autoignitionreactor) is a `PanteraReactor` built on Cantera's `ConstPressureReactor`, which holds the pressure fixed with no piston, wall, or reservoir. No heat leaves the reactor.
- **Network:** `autoignition_time()` builds a [`PanteraReactorNet`](../reactor-networks.md#panterareactornet) around the reactor, steps the network until \(dT/dt\) peaks, and returns the time of the peak.
- **Sensitivity runs:** `gas.set_multiplier()` changes one rate constant on the `Solution` before the reactor is built, so every run in the sensitivity loop builds a fresh reactor and network.

## Chain branching and termination

Two reactions of the H atom with O2 compete. The branching reaction

$$
\mathrm{H + O_2 \rightarrow OH + O}
$$

starts a chain: with the fast shuffle reactions H2 + O -> OH + H and H2 + OH -> H2O + H, it adds up to the review's Eq. (1), 3 H2 + O2 -> 2 H2O + 2 H, two new H atoms for every H atom that reacts with O2. The termination reaction

$$
\mathrm{H + O_2 + M \rightarrow HO_2 + M}
$$

removes the H atom into the far less reactive HO2. Above the crossover temperature \(T_c\), branching wins and the mixture explodes through radical growth. Below \(T_c\), termination wins and ignition waits on the slow chemistry of HO2 and H2O2. The review defines \(T_c\) for ignition by its Eq. (31):

$$
2 k_{1f} = k_{4f} \, C_M
$$

where \(k_{1f}\) is the branching rate constant, \(k_{4f}\) the termination rate constant, and \(C_M\) the third-body concentration, which grows with pressure. The review gives \(T_c \approx 950\) K at 1 atm and \(T_c \approx 1250\) K at 20 atm.

## Hydrogen mechanism

Pantera bundles the San Diego mechanism as `SanDiego.yaml`. `pt.subset_mechanism()` keeps the hydrogen-oxygen species, nitrogen, and argon, and every reaction among them. The script names the file and the species list:

```python
# Mechanism file: species, thermo data, and reactions
MECH = "SanDiego.yaml"
# Hydrogen-oxygen species of the San Diego mechanism, plus the diluents
SPECIES = ["H2", "O2", "H2O", "H", "O", "OH", "HO2", "H2O2", "N2", "AR"]
```

The skeletal mechanism is the 12 reactions of the review's Table 2, listed in `SKELETAL` in the full script. `mechanism()` picks those reactions out of the detailed mechanism by equation and builds them into a new phase with the detailed mechanism's own thermodynamic model:

```python
def mechanism(skeletal=False):
    """The detailed hydrogen mechanism, or its 12-reaction skeletal subset."""
    detailed = pt.subset_mechanism(MECH, SPECIES)
    if not skeletal:
        return detailed
    reactions = [r for r in detailed.reactions() if r.equation in SKELETAL]
    return pt.Solution(
        thermo=detailed.thermo_model,
        kinetics="gas",
        species=detailed.species(),
        reactions=reactions,
        name="skeletal",
    )
```

The detailed mechanism has 21 reactions.

## Ignition delay

`pt.AutoignitionReactor` is a constant-pressure adiabatic reactor, and `autoignition_time()` returns the time at which \(dT/dt\) peaks, the review's inflection-point criterion:

```python
def set_mixture(gas, T, P_atm):
    gas.TP = T, P_atm * pt.one_atm
    gas.set_equivalence_ratio(1.0, "H2", "O2:0.21, N2:0.79")
    return gas


def ignition_delay(gas, T, P_atm):
    """Time of peak dT/dt [s] in a constant-pressure reactor."""
    reactor = pt.AutoignitionReactor(set_mixture(gas, T, P_atm))
    return reactor.autoignition_time(t_max=10.0)
```

With the detailed mechanism at 1100 K and 1 atm, `ignition_delay()` returns 8.24e-05 s.

!!! note "Absolute tolerance for radicals"
    The mixture starts with no radicals, and during the induction period the H, O, and OH mass fractions sit near `1e-16`. A mixture seeded with H atoms at a mass fraction below `1e-15` starts in the same range. Cantera's default absolute tolerance, `1e-15`, lets the integrator treat mass fractions below `1e-15` as noise, and it can take steps so large that the radicals stay pinned near `1e-16` instead of growing. Ignition is the growth of that radical pool, so pinned radicals delay ignition: this mixture started at exactly 1000 K and 1 atm ignites 11% late at the default tolerance. `autoignition_time()` sets `net.atol = 1e-18` on the network it builds. A network passed in with `autoignition_time(net=net)` keeps its own tolerance, so set `net.atol = 1e-18` on that network by hand.

## Temperature and pressure sweep

The sweep runs 71 temperatures from \(1000/T = 0.5\) to 1.2 at each pressure, with both mechanisms, 426 ignition runs in all:

```python
    inv_T = np.linspace(0.5, 1.2, n_points)
    delays = {
        (P, skel): [ignition_delay(gas, 1000 / x, P) for x in inv_T]
        for P in PRESSURES_ATM
        for skel, gas in [(False, detailed), (True, skeletal)]
    }
```

`PRESSURES_ATM` is 1, 10, and 50 atm, and `main()` runs 71 points by default.

Each curve has a steep step where the delay jumps by one to two orders of magnitude over a narrow temperature range. The step sits at the crossover temperature for that pressure: near \(1000/T = 1.06\) at 1 atm, 0.84 at 10 atm, and 0.70 at 50 atm. Above the step, a higher pressure ignites faster because the bimolecular branching chemistry speeds up with concentration. Below the step, the HO2 and H2O2 chemistry takes over.

## Crossover temperature

The script solves the review's Eq. (31) by bisection, with the forward rate constants of the two reactions taken from the mechanism at each trial temperature. Cantera's rate constant for the falloff reaction H + O2 (+M) <=> HO2 (+M) already includes the third-body concentration, so the condition reads `2 * k[branching] == k[termination]`:

```python
BRANCHING = "H + O2 <=> O + OH"
TERMINATION = "H + O2 (+M) <=> HO2 (+M)"
```

```python
def crossover_temperature(gas, P_atm):
    """Temperature [K] where 2 k_branching equals k_termination, the paper's Eq. (31)."""
    i_b = gas.reaction_equations().index(BRANCHING)
    i_t = gas.reaction_equations().index(TERMINATION)
    lo, hi = 700.0, 2000.0
    while hi - lo > 0.1:
        T = 0.5 * (lo + hi)
        k = set_mixture(gas, T, P_atm).forward_rate_constants
        lo, hi = (lo, T) if 2 * k[i_b] > k[i_t] else (T, hi)
    return 0.5 * (lo + hi)
```

The crossover temperature comes out at 942.9 K at 1 atm and 1281.9 K at 20 atm, against the review's 950 K and 1250 K. At 10 atm it is 1186.0 K, and at 50 atm 1430.9 K, which match the steps in the sweep at \(1000/T\) = 0.84 and 0.70.

## Branching sensitivity

The ignition-delay sensitivity of reaction \(i\) is \(d \ln \tau / d \ln k_i\): the fractional change in delay \(\tau\) per fractional change in rate constant \(k_i\). The script multiplies each rate constant by 1.05 with Cantera's `gas.set_multiplier()`, reruns the ignition, and puts the reaction back:

```python
def delay_sensitivity(gas, T, P_atm, factor=1.05, top=5):
    """d ln(delay) / d ln(k) for each reaction, the `top` largest in magnitude."""
    tau = ignition_delay(gas, T, P_atm)
    S = []
    for i in range(gas.n_reactions):
        gas.set_multiplier(factor, i)
        S.append(np.log(ignition_delay(gas, T, P_atm) / tau) / np.log(factor))
        gas.set_multiplier(1.0, i)
    order = np.argsort(-np.abs(S))[:top]
    return [(gas.reaction(int(i)).equation, S[i]) for i in order]
```

At 1100 K the two pressures sit on opposite sides of their crossover temperatures, 943 K at 1 atm and 1186 K at 10 atm. The top reactions at 1 atm, above crossover:

- **H + O2 <=> O + OH:** -0.87.
- **H + O2 (+M) <=> HO2 (+M):** +0.16.
- **H2 + O <=> H + OH:** -0.16.

At 10 atm, below crossover:

- **H + O2 (+M) <=> HO2 (+M):** +1.25.
- **H + O2 <=> O + OH:** -1.22.
- **H + H2O2 <=> H2 + HO2:** -0.61.

At 1 atm the branching reaction controls the delay: a faster branching rate shortens the delay almost one for one. At 10 atm the termination reaction takes the lead, and a faster termination rate lengthens the delay. The H2O2 reaction enters the list once HO2 builds up.

## Results

The full script below runs the comparison, the crossover temperatures, the sensitivities, and the sweep in about 17 s. The table compares Pantera's delays with values read off the review's Figure 3, with the review as the baseline, (Pantera - paper) / paper:

| Pressure | 1000/T | T [K] | Paper [s] | Pantera [s] | Difference |
|---:|---:|---:|---:|---:|---:|
| 1 atm | 0.60 | 1666.7 | 8.78e-06 | 8.68e-06 | -1% |
| 1 atm | 0.80 | 1250.0 | 3.37e-05 | 3.46e-05 | +3% |
| 1 atm | 1.00 | 1000.0 | 2.30e-04 | 2.28e-04 | -1% |
| 1 atm | 1.10 | 909.1 | 6.29e-02 | 6.65e-02 | +6% |
| 10 atm | 0.60 | 1666.7 | 8.69e-07 | 8.59e-07 | -1% |
| 10 atm | 0.80 | 1250.0 | 6.33e-06 | 6.13e-06 | -3% |
| 10 atm | 1.00 | 1000.0 | 6.42e-03 | 5.65e-03 | -12% |
| 50 atm | 0.60 | 1666.7 | 2.06e-07 | 2.05e-07 | -1% |
| 50 atm | 0.70 | 1428.6 | 1.33e-06 | 1.47e-06 | +11% |
| 50 atm | 1.00 | 1000.0 | 2.99e-03 | 1.80e-03 | -40% |

The paper values come from reading the curves of Figure 3 pixel by pixel from the published PDF, to within about 10%, the width of the printed lines. Above the crossover temperature the delays agree within 3% at every pressure. Below crossover at high pressure the delays differ by up to 40%; the Limits section lists where those differences come from.

The script also saves the sweep to `hydrogen_ignition_delay.png`. Solid curves use the detailed mechanism, dashed curves the skeletal mechanism, and open circles mark the values read off Figure 3:

![Ignition delay against 1000/T from 0.5 to 1.2 for stoichiometric hydrogen-air at 1, 10, and 50 atm. Each curve has a steep step at its crossover temperature, near 1000/T of 1.06, 0.84, and 0.70. The skeletal curves lie on the detailed curves except at 1 atm and the highest temperatures. The values read off the paper's figure lie on the curves except at 1000/T of 1.0 for 10 and 50 atm.](img/hydrogen-ignition-delay.png)

**Figure 2.** Ignition delay against 1000/T at 1, 10, and 50 atm with the detailed and skeletal mechanisms, against readings of the paper's Figure 3.

## Limits

This tutorial is for teaching and demonstration only. It shows how to set up the review's calculation in Pantera: the mixture, the reactor, the ignition criterion, the sweep, the crossover condition, and the sensitivity runs. It does not compare the mechanisms rigorously, and the differences from Figure 3 are not findings about which mechanism is right. The differences below are starting points for anyone who wants to analyze the disagreement:

- **Mechanism release:** the script runs Pantera's bundled `SanDiego.yaml` (San Diego release 2014-02-17), not the review's Table 1. The two agree on every rate constant except HO2 + OH, HO2 + HO2, and H2O2 + OH. Table 1 gives each of those three as the sum of two Arrhenius terms, while `SanDiego.yaml` encodes each as a falloff reaction. Those three reactions control ignition at low temperature and high pressure, where the 10 atm and 50 atm delays at 1000 K differ from Figure 3 by 12% and 40%.
- **Skeletal reverse rates:** the review writes the skeletal steps as separate forward and backward reactions, six of them irreversible. The script keeps the detailed mechanism's reversible reactions, so its skeletal mechanism differs from Table 2 in the reverse rates. At 1 atm and 2000 K the skeletal delay comes out 19% shorter than the detailed delay.
- **Figure values:** the paper values come from reading Figure 3's printed curves, to within about 10%. The caption says the curves are based on Ref. [50] of the review, whose mechanism may differ from Table 1.
- **Crossover condition:** Eq. (31) uses only the two H + O2 rate constants, so the crossover temperature marks where the step in each curve sits without predicting the delay on either side.

## Full script

The script lives at `docs/tutorials/hydrogen_ignition_delay.py` in the Pantera repository. Run `python hydrogen_ignition_delay.py` to print the comparison, the crossover temperatures, and the sensitivities, and to save the plot.

```python
--8<-- "docs/tutorials/hydrogen_ignition_delay.py"
```
