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

The review's reactor is adiabatic, homogeneous, and held at constant pressure. In Pantera each ignition run is one `AutoignitionReactor` in its own network:

```mermaid
flowchart LR
    file["SanDiego.yaml"] -->|"pt.subset_mechanism()"| detailed["detailed (Solution, 10 species, 21 reactions)"]
    detailed -->|"12 reactions of Table 2"| skeletal["skeletal (Solution)"]
    subgraph net["PanteraReactorNet, built by autoignition_time()"]
        reactor["AutoignitionReactor"]
    end
    detailed -->|"contents"| reactor
    skeletal -->|"contents"| reactor
```

**Figure 1.** Pantera model of the ignition runs: the San Diego hydrogen slice and its skeletal subset in an `AutoignitionReactor`.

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

Pantera bundles the San Diego mechanism as `SanDiego.yaml`. `pt.subset_mechanism()` keeps the hydrogen-oxygen species, nitrogen, and argon, and every reaction among them:

```python
import pantera as pt

MECH = "SanDiego.yaml"
SPECIES = ["H2", "O2", "H2O", "H", "O", "OH", "HO2", "H2O2", "N2", "AR"]
detailed = pt.subset_mechanism(MECH, SPECIES)   # 21 reactions
```

The skeletal mechanism is the 12 reactions of the review's Table 2, picked out of the detailed mechanism by equation and built into a new phase with the detailed mechanism's own thermodynamic model:

```python
reactions = [r for r in detailed.reactions() if r.equation in SKELETAL]
skeletal = pt.Solution(
    thermo=detailed.thermo_model,
    kinetics="gas",
    species=detailed.species(),
    reactions=reactions,
)
```

## Ignition delay

`pt.AutoignitionReactor` is a constant-pressure adiabatic reactor, and `autoignition_time()` returns the time at which \(dT/dt\) peaks, the review's inflection-point criterion:

```python
def ignition_delay(gas, T, P_atm):
    gas.TP = T, P_atm * pt.one_atm
    gas.set_equivalence_ratio(1.0, "H2", "O2:0.21, N2:0.79")
    return pt.AutoignitionReactor(gas).autoignition_time(t_max=10.0)

ignition_delay(detailed, 1100.0, 1.0)   # 8.24e-05 s
```

!!! note "Absolute tolerance for radicals"
    The mixture starts with no radicals, and during the induction period the H, O, and OH mass fractions sit near `1e-16`. A mixture seeded with H atoms at a mass fraction below `1e-15` starts in the same range. Cantera's default absolute tolerance, `1e-15`, lets the integrator treat mass fractions below `1e-15` as noise, and it can take steps so large that the radicals stay pinned near `1e-16` instead of growing. Ignition is the growth of that radical pool, so pinned radicals delay ignition: this mixture started at exactly 1000 K and 1 atm ignites 11% late at the default tolerance. `autoignition_time()` sets `net.atol = 1e-18` on the network it builds. A network passed in with `autoignition_time(net=net)` keeps its own tolerance, so set `net.atol = 1e-18` on that network by hand.

## Temperature and pressure sweep

The sweep runs 71 temperatures from \(1000/T = 0.5\) to 1.2 at each pressure, with both mechanisms, 426 ignition runs in all:

```python
inv_T = np.linspace(0.5, 1.2, 71)
delays = {
    (P, skel): [ignition_delay(gas, 1000 / x, P) for x in inv_T]
    for P in [1.0, 10.0, 50.0]
    for skel, gas in [(False, detailed), (True, skeletal)]
}
```

Each curve has a steep step where the delay jumps by one to two orders of magnitude over a narrow temperature range. The step sits at the crossover temperature for that pressure: near \(1000/T = 1.06\) at 1 atm, 0.84 at 10 atm, and 0.70 at 50 atm. Above the step, a higher pressure ignites faster because the bimolecular branching chemistry speeds up with concentration. Below the step, the HO2 and H2O2 chemistry takes over.

## Crossover temperature

The script solves the review's Eq. (31) by bisection, with the forward rate constants of the two reactions taken from the mechanism at each trial temperature. Cantera's rate constant for the falloff reaction H + O2 (+M) <=> HO2 (+M) already includes the third-body concentration, so the condition reads `2 * k[branching] == k[termination]`:

```python
def crossover_temperature(gas, P_atm):
    i_b = gas.reaction_equations().index("H + O2 <=> O + OH")
    i_t = gas.reaction_equations().index("H + O2 (+M) <=> HO2 (+M)")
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
for i in range(gas.n_reactions):
    gas.set_multiplier(1.05, i)
    S.append(np.log(ignition_delay(gas, T, P_atm) / tau) / np.log(1.05))
    gas.set_multiplier(1.0, i)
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
