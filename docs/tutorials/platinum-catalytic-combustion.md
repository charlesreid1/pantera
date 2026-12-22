# Catalytic Ignition on Platinum

This tutorial rebuilds Figure 1 of Deutschmann et al. (1996): the temperature at which a methane-oxygen mixture ignites on a resistively heated platinum foil, against the methane fraction of the mixture. Cantera's 1D stagnation flow carries the gas from a nozzle to the foil, Deutschmann's surface mechanism carries the chemistry on the platinum, and the tutorial script adds the foil's energy balance and the paper's ignition procedure.

## Prerequisites

- Python 3.9 or newer.
- Cantera 3.0 or newer.
- Pantera; see [Installation](../installation.md).
- Matplotlib, for the plot at the end: `pip install matplotlib`.

## Paper and figure

O. Deutschmann, R. Schmidt, F. Behrendt, and J. Warnatz, "Numerical modeling of catalytic ignition," *Proceedings of the Combustion Institute* 26:1747-1754, 1996, [doi:10.1016/S0082-0784(96)80400-0](https://doi.org/10.1016/S0082-0784(96)80400-0).

The paper's experiment and model share one setup. A mixture of methane and oxygen, 6% of the total in nitrogen, flows at room temperature and 1 atm from a nozzle onto a platinum foil. An electric current heats the foil. The current goes up in steps, and after each step the foil settles to a steady temperature. At the ignition temperature the surface reactions start to release heat faster than the foil can lose heat, and the foil temperature jumps within a few seconds to a new steady state limited by mass transport.

Figure 1 of the paper plots the ignition temperature against the methane fraction

$$
\alpha = \frac{p_\mathrm{CH_4}}{p_\mathrm{CH_4} + p_\mathrm{O_2}}
$$

with circles for the experiments and a line for the paper's model. The ignition temperature falls from about 800 K at \(\alpha = 0.32\) to about 530 K at \(\alpha = 0.96\). The paper gives the experimental error bars as ±15 K.

## Pantera model

Cantera does all of the physics in this tutorial except the foil's energy balance. Cantera's `ImpingingJet` solves the steady 1D stagnation flow from the nozzle to the foil, with the gas-phase chemistry, the transport, and the surface chemistry on the foil, for a foil held at a set temperature. The tutorial script, in plain Python, adds the energy balance of the foil and the paper's procedure of raising the heating current step by step. Pantera adds no class of its own to this tutorial: `import pantera as pt` gives the script Cantera's classes through `pt`, and Pantera has no 1D flow models.

```mermaid
flowchart TB
    subgraph script["tutorial script: Python and NumPy"]
        direction TB
        ignition["ignition_temperature(): raise the foil temperature until the power falls or the oxygen layer clears"]
        phases["phases(): gas and Pt surface from ptcombust.yaml"]
        flow["stagnation_flow(): nozzle at 300 K, 0.1 m/s, 2 cm from the foil"]
        balance["foil_balance(): heating power = conduction + radiation - surface heat release"]
    end
    subgraph pantera["Pantera"]
        reexport["import pantera as pt: Cantera's classes under pt"]
    end
    subgraph cantera["Cantera"]
        direction TB
        sol["Solution and Interface: gas phase and Pt surface, 186 gas and 24 surface reactions"]
        jet["ImpingingJet: steady 1D flow, transport, and surface chemistry at a set foil temperature"]
        newton["Sim1D.solve(): Newton iteration with time-stepping on a fixed grid"]
    end
    ignition --> flow
    ignition --> balance
    phases --> flow
    flow --> reexport
    reexport --> sol
    reexport --> jet
    sol --> jet
    jet --> newton
    balance --> newton
    newton --> out["ignition temperature at each methane fraction"]
```

**Figure 1.** Division of labor in the catalytic ignition model: the tutorial script writes the foil's energy balance and the ignition search, and Cantera supplies the mechanism, the 1D stagnation flow, and its solver.

## Surface mechanism

Cantera ships Deutschmann's platinum mechanism as `ptcombust.yaml`: a gas phase, and a `Pt_surf` phase with 11 surface species, 24 surface reactions, and a site density of 2.7063e-9 mol/cm². The file's header names it version 1.2 of November 1995 and cites this paper.

The paper prints its mechanism as Table 1. The file writes most adsorption steps as rate constants converted from the sticking coefficients of Table 1, and two of those steps differ in form from Table 1:

- **O2 adsorption:** Table 1 gives a sticking coefficient of 0.07 · (300 K / T). The file has the same term, written as a rate constant, plus a second sticking coefficient of 0.023, which raises O2 adsorption by about 75% at 700 K.
- **CH4 adsorption:** Table 1 gives a sticking coefficient of 0.01. The file writes the step as a rate constant equal to that sticking coefficient with the reaction order in free platinum sites raised from 2 to 2.3.

`phases(table_1=True)` switches off the file's O2 and CH4 adsorption steps with a rate multiplier of zero and adds the two steps as printed in Table 1, from the strings in `TABLE_1`:

```python
def phases(table_1=False):
    """Gas and Pt surface from ptcombust.yaml, or with O2 and CH4 adsorption as printed in Table 1."""
    gas = pt.Solution(MECH, "gas")
    surf = pt.Interface(MECH, "Pt_surf", [gas])
    if table_1:
        printed = [pt.Reaction.from_yaml(r, surf) for r in TABLE_1]
        replaced = {r.equation for r in printed}
        for i, r in enumerate(surf.reactions()):
            if r.equation in replaced:
                surf.set_multiplier(0.0, i)
        for r in printed:
            surf.add_reaction(r)
    return gas, surf
```

With Table 1 as printed, the foil ignites far too early: at 700 K for \(\alpha = 0.4\), 644 K for \(\alpha = 0.5\), and below 500 K from \(\alpha = 0.6\) up, against 790 K to 580 K in the experiments. On an oxygen-covered surface the fraction of free sites is between 0.001 and 0.015, and the order of 2.3 in free sites slows CH4 adsorption by a factor of 3.5 to 8 against an order of 2. The file reproduces Figure 1 and Table 1 does not, so the paper's own calculations most likely used the file's version of these two steps. The rest of the tutorial uses `ptcombust.yaml` as Cantera ships it.

## Stagnation flow

`stagnation_flow()` sets up Cantera's `ImpingingJet` for one mixture. The nozzle feeds the mixture at room temperature, and the foil starts covered by oxygen, as the paper reports for the surface before ignition:

```python
def stagnation_flow(gas, surf, alpha):
    """Cantera's stagnation flow from a nozzle onto a foil, both at T_ROOM, the foil oxygen-covered."""
    gas.TPX = T_ROOM, P, feed(alpha)
    surf.TP = T_ROOM, P
    surf.coverages = "O(S):0.9, PT(S):0.1"
    # Fixed grid, clustered toward the foil at z = GAP
    grid = GAP * (1 - np.concatenate([[1.0], np.geomspace(0.6, 2e-3, 59), [0.0]]))
    sim = pt.ImpingingJet(gas=gas, grid=grid, surface=surf)
    sim.inlet.mdot = U_FEED * gas.density
    sim.inlet.T = T_ROOM
    sim.inlet.X = feed(alpha)
    sim.set_initial_guess(products="inlet")
    return sim
```

The grid stays fixed. Cantera's grid refinement adds points between foil temperatures, and each new point shifts the computed heat flux at the foil by enough to hide the turning point of the heating power.

## Foil energy balance

The paper's Eq. (3) balances the foil's energy: conduction into the gas, the enthalpy that species carry to and from the surface, radiation, the surface heat release, and the resistive heating \(I^2 R\). At a steady foil temperature \(T_s\), the heating power per unit area that the current must supply is

$$
\frac{I^2 R}{A} = k \left.\frac{dT}{dz}\right|_s + \varepsilon \sigma \left(T_s^4 - T_\text{room}^4\right) + \sum_k \dot s_k h_k(T_s)
$$

where \(k\) is the gas thermal conductivity at the foil, \(\varepsilon\) the foil's emissivity, \(\sigma\) the Stefan-Boltzmann constant, \(\dot s_k\) the net production rate of gas species \(k\) at the surface, and \(h_k\) its molar enthalpy. The last term is the negative of the surface heat release. `foil_balance()` solves the flow at one foil temperature and returns the heating power and the oxygen coverage:

```python
def foil_balance(sim, gas, T_foil):
    """
    Solve the flow with the foil at T_foil. Return the heating power the current must
    supply [W/m^2], conduction + radiation - surface heat release, and the O(S) coverage.
    """
    sim.surface.T = T_foil
    sim.solve(loglevel=0, refine_grid=False)
    conduction = sim.thermal_conductivity[-1] * np.gradient(sim.T, sim.grid, edge_order=2)[-1]
    radiation = EMISSIVITY * SIGMA * (T_foil**4 - T_ROOM**4)
    surf = sim.surface.surface
    gas.TPY = T_foil, P, sim.Y[:, -1]
    heat_release = -surf.get_net_production_rates(gas) @ gas.partial_molar_enthalpies
    return conduction + radiation - heat_release, surf.coverages[surf.species_index("O(S)")]
```

## Ignition procedure

The paper raises the current in steps. A higher current holds the foil at a higher temperature only while the heating power rises with foil temperature. Past the maximum of the heating power, the surface heat release grows faster than the losses, no steady state near the last one exists, and the foil jumps to the lit state. For rich mixtures the oxygen layer can also clear before that maximum, which frees the platinum sites and ends the unlit state.

`ignition_temperature()` starts the foil at room temperature and raises it in 8 K steps. A step fails when the heating power stops rising, when the oxygen coverage falls below 0.5, or when Cantera finds no steady state. After a failed step, the search goes back to the last held state and tries half the step, down to 1 K. Before each step the search copies every value of the 1D solution in memory, so each retry starts from the unlit state:

```python
def ignition_temperature(gas, surf, alpha, T_max=900.0, step=8.0, fine=1.0):
    """
    Raise the foil temperature from T_ROOM in steps, as the paper raises the heating
    current. Ignition is the last foil temperature the current can hold: past it the
    heating power falls, the oxygen layer clears, or the unlit steady state is gone.
    Each such step is retried from the last held state at half the size, down to `fine`.
    Returns the ignition temperature [K] and the held temperatures and heating powers.
    """
    sim = stagnation_flow(gas, surf, alpha)
    T, dT = T_ROOM, step
    held = [(T, foil_balance(sim, gas, T)[0])]
    while T + dT <= T_max:
        # Every value of the 1D solution, to step back to this held state
        saved = {
            (d, c, j): sim.value(d, c, j)
            for d, dom in enumerate(sim.domains)
            for c in range(dom.n_components)
            for j in range(dom.n_points)
        }
        try:
            power, theta_O = foil_balance(sim, gas, T + dT)
            ok = power > held[-1][1] and theta_O >= 0.5
        except pt.CanteraError:
            ok = False
        if ok:
            T += dT
            held.append((T, power))
        elif dT > fine:
            for key, value in saved.items():
                sim.set_value(*key, value)
            dT /= 2
        else:
            return T, np.array(held)
    return None, np.array(held)
```

## Chosen parameters

The paper does not give the numbers that set the foil's heat losses and the flow:

- **Flow:** no nozzle velocity, strain rate, or nozzle-to-foil distance.
- **Radiation:** the emissivity is described as temperature-dependent, with no value or formula, and the temperature the foil radiates to is not given.
- **Foil and heating:** no foil thickness, density, or heat capacity, no current step size, and no resistance.

At steady state the foil's heat capacity and the current steps drop out of the problem, so the tutorial needs values for the flow and the radiation only. The script uses round numbers, chosen before any comparison with Figure 1:

```python
# Chosen values; the paper does not give the flow, the foil, or the emissivity
U_FEED = 0.1  # feed velocity at the nozzle [m/s]
GAP = 0.02  # nozzle-to-foil distance [m]
EMISSIVITY = 0.1  # Pt foil emissivity, radiating to T_ROOM
```

Two rounds of changes to these values tested how much they matter. The measure is the root-mean-square error (RMSE) against the experiments, over the eight fuel fractions from \(\alpha = 0.4\) to 0.95:

$$
\text{RMSE} = \sqrt{\frac{1}{N} \sum_{i=1}^{N} \left(T_{\text{model}}(\alpha_i) - T_{\text{exp}}(\alpha_i)\right)^2}
$$

where \(T_\text{exp}\) is interpolated between the circles of Figure 1 where no circle sits at \(\alpha_i\), as at 0.85 and 0.95. The RMSE was:

- **Chosen values, 0.1 m/s and emissivity 0.1:** 21.0 K.
- **Half the feed velocity, 0.05 m/s:** 19.2 K, with ignition 6 K to 11 K cooler for \(\alpha\) up to 0.7.
- **Twice the feed velocity, 0.2 m/s:** 22.3 K, with ignition 4 K to 9 K hotter for \(\alpha\) up to 0.7.
- **Half the emissivity, 0.05:** 21.3 K, with ignition up to 19 K cooler at \(\alpha = 0.4\).

None of the changes moves the curve by more than 20 K, and none changes its shape, so the script keeps the round numbers. The paper's own model line has an RMSE of 19.2 K against the same experiments, over its seven points read off Figure 1.

## Results

The full script below runs the eight mixtures in about 6 minutes, prints the ignition temperatures, and saves the plot below to `platinum_catalytic_combustion.png`. The experimental values come from reading the circles of Figure 1 off a 400 dpi render of the paper, to within about 2 K, and interpolating between circles where needed:

- **α 0.40:** experiment 792 K, paper's model 778 K, Cantera 791 K.
- **α 0.50:** experiment 759 K, paper's model 745 K, Cantera 764 K.
- **α 0.60:** experiment 721 K, paper's model 715 K, Cantera 737 K.
- **α 0.70:** experiment 687 K, paper's model 680 K, Cantera 708 K.
- **α 0.80:** experiment 632 K, paper's model 652 K, Cantera 663 K.
- **α 0.85:** experiment 606 K, Cantera 627 K.
- **α 0.90:** experiment 579 K, paper's model 569 K, Cantera 575 K.
- **α 0.95:** experiment 538 K, paper's model 498 K, Cantera 501 K.

`rmse()` computes the RMSE, and the script prints it for both models: 21.0 K for Cantera and 19.2 K for the paper's model.

```python
def rmse(T_ign):
    """Root-mean-square difference [K] from the experiments, interpolated between Fig. 1's circles."""
    return np.sqrt(np.mean([(T - np.interp(a, *zip(*FIGURE_1_DATA.items()))) ** 2 for a, T in T_ign.items()]))
```

The Cantera model follows the experiments within 5 K at \(\alpha = 0.4\), 0.5, and 0.9. In between it runs hot, by up to 31 K at \(\alpha = 0.8\), where the paper's own model also runs 20 K hot. At \(\alpha = 0.95\) both models ignite 37 K to 40 K below the experiment. At that fuel fraction, the oxygen layer clears at 501 K and carbon covers the surface before the heating power reaches a maximum.

![Left: ignition temperature against alpha from 0.3 to 1.0. The experimental circles fall from 804 K at alpha 0.32 to 529 K at alpha 0.96. The paper's model line and the Cantera curve both follow the circles, with the Cantera curve up to 31 K hot between alpha 0.6 and 0.85 and both models 37 K to 40 K low at alpha 0.95. Right: heating power against foil temperature for alpha 0.5, 0.7, and 0.9. The three curves rise together from 300 K; the alpha 0.5 and 0.7 curves flatten and end at 764 K and 708 K, and the alpha 0.9 curve ends at 575 K, where the oxygen layer clears.](img/platinum-catalytic-combustion.png)

**Figure 2.** Left: ignition temperature against methane fraction, experiments and model line read off the paper's Figure 1, and the Cantera model. Right: the heating power the current supplies to hold the foil, up to ignition, for three methane fractions; the dot on each curve marks the last foil temperature the current holds.

## Limits

- The flow and radiation values are chosen, so the model reproduces the experimental setup and the published mechanism, and the paper's model only as far as the paper describes that model. The two rounds of changes in the Chosen parameters section show how far the chosen values move the result.
- The emissivity is held constant, where the paper uses a temperature-dependent value it does not give.
- The tutorial uses the mechanism file, which differs from the paper's printed Table 1 in O2 and CH4 adsorption. The Surface mechanism section shows that the printed table does not reproduce Figure 1.
- The fixed 61-point grid is not fully converged at the lean end: a 31-point grid moves the ignition temperature by up to 7 K at \(\alpha = 0.4\) and 0.5, and by 3 K or less from \(\alpha = 0.6\) up.

## Full script

The script reads the experimental values of Figure 1 as `FIGURE_1_DATA` and the paper's model line as `FIGURE_1_MODEL`.

```python
--8<-- "docs/tutorials/platinum_catalytic_combustion.py"
```
