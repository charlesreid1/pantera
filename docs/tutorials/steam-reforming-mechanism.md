# Methane Steam Reforming Kinetics

Steam reforming of methane over nickel is the main industrial route to hydrogen and synthesis gas, and the rate equations of Xu and Froment (1989) are the kinetics most often used to design the reformer tubes. The rate equations are Hougen-Watson rate laws: rates of catalytic reactions with a denominator for the species adsorbed on the catalyst, a form Cantera's built-in rate types do not cover. This tutorial writes the paper's three rate equations into a Cantera mechanism file with Pantera's `Hougen-Watson` rate type, runs the mechanism in an isothermal packed bed, and compares the conversions with the measurements in the paper's Figures 2-5.

## Prerequisites

- Python 3.9 or newer.
- Cantera 3.0 or newer.
- Pantera; see [Installation](../installation.md).
- Matplotlib, for the plot at the end: `pip install matplotlib`.

The full script runs in a few seconds, and the mechanism file ships with Pantera.

## Paper and figures

J. Xu and G. F. Froment, "Methane steam reforming, methanation and water-gas shift: I. Intrinsic kinetics," *AIChE Journal* 35:88-96, 1989, [doi:10.1002/aic.690350109](https://doi.org/10.1002/aic.690350109).

The paper measured the kinetics on a nickel catalyst supported on magnesium spinel (15.2% Ni on MgAl2O4), crushed to particles 0.18-0.25 mm across. The reactor held 0.4 g of catalyst diluted with inert alumina in a tube 1.07 cm across, with a 10 cm bed. The paper checked that neither diffusion inside the particles nor mass and heat transfer from the gas limited the rates at this particle size, so the measured rates are the intrinsic rates of the catalyst surface, and the reactor is an isothermal integral reactor: the conversion builds up along the bed, and the space time W/F, the catalyst mass over the molar feed rate, sets how far it goes.

This tutorial rebuilds four of the paper's figures, each at 10 bar with measured points and the paper's model curves:

- **The paper's Figure 2:** total methane conversion against W/F of methane, with a feed of steam and methane at a molar ratio of 3 and hydrogen and methane at 1.25, at 773, 798, 823, and 848 K.
- **The paper's Figure 3:** the conversion of methane into CO2 for the same runs.
- **The paper's Figure 4:** total CO2 conversion against W/F of CO2, the reverse of the water-gas shift and methanation, with a feed of hydrogen and CO2 at a molar ratio of 1, at 573, 598, 623, 648, and 673 K.
- **The paper's Figure 5:** the conversion of CO2 into methane for the same runs.

Steam reforming in industry runs from 675 K to 1000 K and around 30 bar. The paper's runs stop at 848 K because, in the paper's words, "the temperature had to be limited to these values to avoid measuring only equilibrium conversions."

## Pantera model

```mermaid
flowchart TB
    subgraph script["tutorial script: Python, NumPy"]
        direction TB
        bed["packed_bed(): the RUNS feeds and catalyst activities"]
        runs["conversion(): the conversions of Figures 2-5"]
        data["FIGURES: points read from the paper's figures"]
    end
    subgraph pantera["Pantera"]
        direction TB
        mech["xu_froment_1989.yaml: the paper's three rate equations"]
        rate["pantera.rates: the Hougen-Watson rate type"]
    end
    subgraph cantera["Cantera"]
        direction TB
        sol["Solution: thermo, chemical potentials, rates of progress"]
        flow["FlowReactor and ReactorNet: CVODES marches the bed"]
    end
    data --> runs
    runs --> bed
    bed -->|"pt.Solution()"| mech
    mech -->|"extensions: pantera.rates"| rate
    mech --> sol
    rate -->|"rates from T, partial pressures, chemical potentials"| sol
    bed --> flow
    flow --> sol
```

**Figure 1.** Division of labor: Pantera supplies the mechanism file and the rate type that evaluates the paper's rate equations, Cantera supplies the thermodynamics and integrates the packed bed with CVODES (the stiff ODE solver from the SUNDIALS library), and the tutorial script sets up each run and compares the conversions with the paper's points.

## Rate equations

The paper's catalyst runs three reactions:

- **Reaction I,** steam reforming to CO: CH4 + H2O = CO + 3 H2.
- **Reaction II,** the water-gas shift: CO + H2O = CO2 + H2.
- **Reaction III,** steam reforming to CO2: CH4 + 2 H2O = CO2 + 4 H2.

The paper derives each rate from a surface mechanism with one rate-determining step and the adsorbed species in equilibrium with the gas, and the three rates share one denominator from the adsorption of CO, H2, CH4, and H2O. With partial pressures \(p_j\) in bar, the paper's Eqs. 3 are

$$
r_1 = \frac{k_1}{p_\mathrm{H_2}^{2.5}} \left( p_\mathrm{CH_4} p_\mathrm{H_2O} - \frac{p_\mathrm{H_2}^3 p_\mathrm{CO}}{K_1} \right) \Big/ \mathrm{DEN}^2
$$

$$
r_2 = \frac{k_2}{p_\mathrm{H_2}} \left( p_\mathrm{CO} p_\mathrm{H_2O} - \frac{p_\mathrm{H_2} p_\mathrm{CO_2}}{K_2} \right) \Big/ \mathrm{DEN}^2
$$

$$
r_3 = \frac{k_3}{p_\mathrm{H_2}^{3.5}} \left( p_\mathrm{CH_4} p_\mathrm{H_2O}^2 - \frac{p_\mathrm{H_2}^4 p_\mathrm{CO_2}}{K_3} \right) \Big/ \mathrm{DEN}^2
$$

$$
\mathrm{DEN} = 1 + K_\mathrm{CO} p_\mathrm{CO} + K_\mathrm{H_2} p_\mathrm{H_2} + K_\mathrm{CH_4} p_\mathrm{CH_4} + K_\mathrm{H_2O} p_\mathrm{H_2O} / p_\mathrm{H_2}
$$

with rate coefficients \(k_i = A_i e^{-E_i/RT}\), adsorption constants \(K_j = A_j e^{-\Delta H_j/RT}\), and the equilibrium constants \(K_1\), \(K_2\), and \(K_3 = K_1 K_2\) of the three reactions. The paper's Table 5 gives the activation energies and adsorption enthalpies, and Table 6 the pre-exponential factors, in kmol, kg of catalyst, hours, and bar.

Each rate has the same shape: a rate coefficient, a product of partial pressures raised to kinetic orders, a factor for the approach to equilibrium, and the denominator. For reaction I, the kinetic orders are 1 for CH4 and H2O and -2.5 for H2, and the factor is \(1 - Q_1/K_1\), with \(Q_1 = p_\mathrm{H_2}^3 p_\mathrm{CO} / (p_\mathrm{CH_4} p_\mathrm{H_2O})\). Pantera's `Hougen-Watson` rate type writes every rate in that shape:

$$
r = k(T) \prod_j p_j^{m_j} \left(1 - e^{\Delta G / RT}\right) \Big/ \mathrm{DEN}^n, \qquad \mathrm{DEN} = 1 + \sum_i K_i(T) \prod_j p_j^{s_{ij}}
$$

\(\Delta G\) is the Gibbs energy change of the reaction at the current composition, which Cantera computes from the chemical potentials, and \(e^{\Delta G/RT} = Q/K\). The rate type takes the equilibrium constants from the mechanism's thermodynamic data, so every rate goes to zero at the equilibrium Cantera computes.

## Mechanism file

`pantera/mechanisms/xu_froment_1989.yaml` starts from GRI-Mech 3.0, the natural gas combustion mechanism that ships with Cantera as `gri30.yaml`. The file takes six species and their thermodynamic data from `gri30.yaml` by reference, `{gri30.yaml/species: [...]}`, and none of GRI-Mech's reactions. What the file adds is the paper's kinetics: the `extensions` section, which makes Cantera import `pantera.rates` and register the rate type, the adsorption terms, written once under the YAML anchor `&adsorption` and reused by each reaction with `*adsorption`, and the three reactions. The whole file, ready to copy:

```yaml
--8<-- "pantera/mechanisms/xu_froment_1989.yaml"
```

Each pre-exponential factor is the paper's Table 6 value divided by 3600 s/h; for reaction I, 4.225e15 kmol bar^0.5 per kg of catalyst per hour becomes 1.1736e12 per second. Each equation is written irreversible, `=>`, and its reactant `orders` are set to 0, so Cantera multiplies the rate by no concentrations and takes it as the full net rate of progress. The rate type's own factor \(1 - e^{\Delta G/RT}\) carries the reverse reaction, and the rate turns negative when a reaction runs backward.

The rates are per kg of catalyst. Cantera reads every rate of progress as kmol per m³ per second, so in Cantera's reactors each m³ of reactor volume holds 1 kg of catalyst. The paper's Table 6 parameters are for the catalyst at its reference activity, the activity in the first reference test after about 70 hours on stream, when the catalyst had stopped losing activity fast. The paper gives fresh catalyst 2.246 times that activity.

## Packed bed

Cantera's `FlowReactor` is a steady plug flow reactor: it follows the gas along the reactor's length, with the distance in place of time. `packed_bed()` sets the cross section to 1 m², so each meter of bed holds 1 kg of catalyst, turns off the energy equation for an isothermal bed, and advances the bed to each space time:

```python
def packed_bed(gas, T, run, space_times):
    """Molar flows over the key species' feed flow at each space time W/F [g_cat h/mol], isothermal at T and P."""
    feed, key, activity = RUNS[run]
    gas.TPX = T, P * 1e5, feed
    gas.set_multiplier(activity)
    bed = pt.FlowReactor(gas, clone=False)
    # Rates are per kg of catalyst, so with a 1 m^2 cross section each meter of bed holds 1 kg of catalyst
    bed.area = 1.0
    bed.energy_enabled = False
    F0 = 1e-6  # feed flow of the key species [kmol/s]
    mdot = F0 / gas.X[gas.species_index(key)] * gas.mean_molecular_weight
    bed.mass_flow_rate = mdot
    net = pt.ReactorNet([bed])
    flows = []
    for wf in space_times:
        if wf > 0.0:
            # catalyst mass [kg] = W/F [g_cat h/mol] * F0 [kmol/s] * 3600 s/h
            net.advance(wf * F0 * 3600.0)
        flows.append(mdot * gas.Y / gas.molecular_weights / F0)
    gas.set_multiplier(1.0)
    return np.array(flows)
```

`RUNS` holds the two feeds of the paper, each with its key species, methane or CO2, and its catalyst activity. The paper's methanation runs had 1.225 times the catalyst activity of its steam reforming runs, and the paper multiplied its rate parameters by 1.225 for the curves of Figures 4 and 5; `packed_bed()` sets that factor with `gas.set_multiplier()`, which scales every rate of progress. `conversion()` returns the conversion each figure plots: one minus the key species' flow over its feed flow for the total conversion, as in \(x_\mathrm{CH_4}\) and \(x'_\mathrm{CO_2}\), or the flow of the product over the key species' feed flow, as in \(x_\mathrm{CO_2}\) and \(x'_\mathrm{CH_4}\).

## Results

![Four panels of conversion against space time W/F from 0 to 0.5 g catalyst h/mol at 10 bar, lines for the model and open circles for the paper's measurements. Top left, total methane conversion: at 848 K the line rises to 0.146 at 0.5, through circles from 0.105 to 0.138; the 823, 798, and 773 K lines reach 0.098, 0.057, and 0.027. Top right, the conversion of methane into CO2, with the same order of lines, reaching 0.120 at 848 K. Bottom left, total CO2 conversion in the methanation runs from 573 K to 673 K: the 673 K line rises to 0.178 at 0.5, and the 573 K line to 0.017, with the 573 K and 598 K circles above their lines. Bottom right, the conversion of CO2 into methane, with the same pattern.](img/steam-reforming-mechanism.png)

**Figure 2.** Conversions against space time at 10 bar: the paper's rate equations in Cantera's `FlowReactor` (lines) and the paper's measurements read from its Figures 2-5 (circles). Top: steam reforming, feed H2O/CH4 = 3 and H2/CH4 = 1.25. Bottom: the reverse of the water-gas shift and methanation, feed H2/CO2 = 1, at 1.225 times the steam reforming activity.

The script prints the mean of the model's conversion over the measured conversion at each temperature:

- **Steam reforming, Figures 2 and 3:** the model is within 2% of the measurements on average at 798, 823, and 848 K, for both the total methane conversion and the conversion into CO2. At 773 K, the model runs 10% above the measured methane conversion and 5% above the CO2 conversion, at conversions of 1-2%.
- **Methanation, Figures 4 and 5:** at 623-673 K, the model runs 2-7% below the measurements. At 598 K, the model runs 16% low on total CO2 conversion and 8% low on conversion to methane, and at 573 K, 26% and 22% low.

At 848 K and W/F = 0.4, the model converts 14.4% of the methane, and 82% of the converted methane leaves as CO2. The paper found the water-gas shift close to equilibrium in its runs at 10 and 15 bar, and in the model the shift's ratio Q/K reaches 0.99 by W/F = 0.4 at 848 K: with three times as much steam as methane in the feed, the shift turns most of the CO into CO2.

## Limits

- **Digitized measurements:** the circles in Figure 2 are read from a 400 dpi render of the paper's figures. Reading errors are about 0.001 in conversion, up to 15% of the smallest conversions at 773 K and 573 K.
- **Equilibrium constants:** the paper does not print the equilibrium constants it used, and the mechanism takes them from GRI-Mech 3.0's thermodynamic data. Far from equilibrium, a reverse rate runs in inverse proportion to the equilibrium constant of its forward reaction, so the methanation rates at 573 K follow \(1/(K_1 K_2)\) directly.
- **Catalyst activity:** the rates are for the paper's partly deactivated reference catalyst. A model of fresh catalyst needs the paper's factor of 2.246, and the methanation runs need 1.225.
- **No hydrogen:** every rate has a negative power of the hydrogen partial pressure, so the rates grow without bound as hydrogen goes to zero. A feed of methane and steam alone needs some hydrogen, as in the paper's feeds and in industrial practice, where the feed contains some hydrogen or higher hydrocarbons that form hydrogen fast.
- **Intrinsic rates:** the rates hold for small particles without diffusion limits. Industrial catalyst pellets are millimeters to centimeters across, and a model of a reformer tube needs the diffusion inside the pellets, which Part II of the paper treats, and the heat supplied through the tube wall.

## Full script

```python
--8<-- "docs/tutorials/steam_reforming_mechanism.py"
```
