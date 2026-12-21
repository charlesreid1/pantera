# Oxidative Coupling of Methane

This tutorial rebuilds Figure 2 of Stansch, Mleczko, and Baerns (1997): methane and oxygen over a La2O3/CaO catalyst in a fixed bed, with conversions and product yields against contact time at hot-spot temperatures of 700 °C and 830 °C. The paper's kinetics are 10 lumped rate laws, six of them Hougen-Watson laws with an adsorption term in the denominator. Cantera has no built-in reaction type for those laws, so the tutorial writes each law as a Python custom rate and loads all 10 into an ordinary Cantera `Solution`. The bed is a packed-bed model marched in catalyst mass, with an energy balance and heat transfer to the sand bath, because the reaction heats the bed by up to 150 °C.

## Prerequisites

- Python 3.9 or newer.
- Cantera 3.0 or newer, for custom Python rates (`ct.ExtensibleRate`).
- Pantera; see [Installation](../installation.md).
- Matplotlib, for the plot at the end: `pip install matplotlib`.

## Paper and figure

Z. Stansch, L. Mleczko, and M. Baerns, "[Comprehensive Kinetics of Oxidative Coupling of Methane over the La2O3/CaO Catalyst](https://doi.org/10.1021/ie960562k)," Industrial & Engineering Chemistry Research 36:2568-2579, 1997.

Oxidative coupling of methane (OCM) turns methane and oxygen into ethane and ethylene over a basic oxide catalyst at 700-950 °C. The same catalyst also burns methane and the C2 products to CO and CO2, so the useful yield is a race between coupling and combustion, and the combustion releases most of the heat. The paper measured 135 runs in a quartz tube 6 mm across, holding 0.25-0.355 mm catalyst particles diluted with one to six volumes of quartz particles of the same size, in a fluidized sand bath. Even so, the paper reports temperature gradients in the bed of up to 150 °C, so it reports every run at its hot-spot temperature and fitted its kinetics with the measured temperature profiles. The 10 steps:

- **Primary steps:** methane to CO2 (step 1), to ethane (step 2), and to CO (step 3).
- **Consecutive steps:** CO to CO2 (step 4), ethane to ethylene with oxygen (step 5) or by itself in the gas phase (step 7), ethylene to CO with oxygen (step 6) or with steam (step 8), and the water-gas shift in both directions (steps 9 and 10).

The paper's Figure 2 plots the conversions of methane and oxygen and the carbon yields of ethane, ethylene, CO, and CO2 against the contact time \(m_\text{cat}/\dot V_\text{STP}\), the catalyst mass over the feed flow at standard conditions, from 0 to 50 kg s/m³. The feed is 70% CH4, 10% O2, and 20% N2, and the two temperatures, 700 °C and 830 °C, are hot-spot temperatures.

## Rate laws

The paper's Table 3 gives the parameters, with rates in mol per gram of catalyst per second and partial pressures \(p\) in Pa. The ethane-forming step 2 is inhibited by both oxygen and CO2 (the paper's eq. 12):

$$
r_2 = \frac{k_{0,2}\, e^{-E_{a,2}/RT} \left(K_{O_2} e^{-\Delta H_{O_2}/RT} p_{O_2}\right)^{n_2} p_{CH_4}}
{\left[1 + \left(K_{O_2} e^{-\Delta H_{O_2}/RT} p_{O_2}\right)^{n_2} + K_{CO_2} e^{-\Delta H_{CO_2}/RT} p_{CO_2}\right]^2}
$$

Steps 1 and 3-6 are inhibited by CO2 only (eq. 13), where \(p_C\) is the partial pressure of the carbon reactant:

$$
r_j = \frac{k_{0,j}\, e^{-E_{a,j}/RT}\, p_C^{m_j}\, p_{O_2}^{n_j}}{\left(1 + K_{j,CO_2} e^{-\Delta H_{j,CO_2}/RT} p_{CO_2}\right)^2}
$$

Steps 7-10 are power laws (eqs. 14-17). Step 7, ethane dehydrogenation in the gas between the particles, has its rate per m³ of gas, where every other step has its rate per gram of catalyst.

The printed paper leaves two details open. Eq. 12 prints \(p_{O_2}\) in the CO2 term of its denominator, where Table 3 gives that term a CO2 adsorption constant, so the script reads the term as \(p_{CO_2}\). Eq. 13 prints the denominator's power as a bare \(n\), and the script uses 2, the power of eq. 12.

## Custom rates in Cantera

A Cantera reaction's rate of progress is its rate constant times the reactant concentrations raised to their orders. Setting every order to zero leaves the rate constant alone, so a custom rate class that returns the whole rate law becomes the whole rate of progress. `ct.ExtensibleRateData` collects what the rate law needs from the gas state, and `ct.ExtensibleRate` evaluates the law:

```python
class PartialPressures(ct.ExtensibleRateData):
    __slots__ = ("T", "p")

    def update(self, gas):
        self.T = gas.T
        self.p = dict(zip(gas.species_names, gas.P * np.maximum(gas.X, 0.0)))
        return True


@ct.extension(name="stansch-hougen-watson", data=PartialPressures)
class HougenWatsonRate(ct.ExtensibleRate):
    __slots__ = ("step",)
    ...
    def eval(self, data):
        ...
        return k * p[carbon] ** m * p["O2"] ** n / (1 + co2) ** 2
```

The `@ct.extension` decorator registers the class under a name, and `ct.ReactionRate.from_dict()` builds a rate of that type. `mechanism()` builds the 10 reactions with species thermodynamics from GRI-Mech 3.0, sets their orders to zero, and makes a `Solution`:

```python
rate = ct.ReactionRate.from_dict(dict(type="stansch-hougen-watson", step=1))
rxn = ct.Reaction(equation="CH4 + 2 O2 => CO2 + 2 H2O", rate=rate)
rxn.orders = {s: 0.0 for s in rxn.reactants}
gas = pt.Solution(thermo="ideal-gas", kinetics="gas", species=species, reactions=reactions)
```

A rate of 1 mol per gram per second is the same number as 1 kmol per kg per second, so the catalytic rates go into Cantera unchanged, and step 7 is multiplied by the gas volume per kg of catalyst. Every rate in the `Solution` is then per kg of catalyst, and `gas.net_production_rates` is the change of each species' molar flow along the bed, \(dF_k/dW\) in kmol per kg of catalyst per second.

## Packed bed model

The bed is a steady, one-dimensional packed bed marched in catalyst mass \(W\) from inlet to outlet, at constant pressure, with the gas and the catalyst at one local temperature \(T\):

$$
\frac{dF_k}{dW} = \sum_j \nu_{kj} r_j, \qquad
\Big(\sum_k F_k c_{p,k}\Big) \frac{dT}{dW} = -\sum_k h_k \frac{dF_k}{dW} + U a_W \left(T_\text{bath} - T\right)
$$

Here \(F_k\) is the molar flow of species \(k\), \(c_{p,k}\) and \(h_k\) its molar heat capacity and enthalpy, \(U\) the bed-to-bath heat transfer coefficient, and \(a_W\) the tube wall area per kg of catalyst. The first term of the energy balance is the heat of all 10 steps, taken from Cantera's species enthalpies, so no heat of reaction has to be typed in. `bed_derivatives()` evaluates both equations with one call to Cantera:

```python
gas.TPX = T, P, F / F.sum()
dF = gas.net_production_rates
cp_flow = np.dot(F, gas.partial_molar_cp)
heat = -np.dot(gas.partial_molar_enthalpies, dF) + U * WALL_PER_CATALYST * (T_bath - T)
return dF, heat / cp_flow
```

`packed_bed()` integrates the equations with an adaptive Runge-Kutta method (Dormand-Prince 5(4)), written out in the script so the tutorial needs only Cantera and NumPy. The feed enters at the bath temperature, as it does after the paper's preheating section of quartz particles.

The bed geometry comes from the paper: a 6 mm tube and a particle density of 3600 kg/m³. The script assumes a bed voidage of 0.4, three volumes of quartz per volume of catalyst, a feed of 1e-5 m³/s at standard conditions (inside the paper's 4e-6 to 13e-6 m³/s), and a total pressure of 1 bar. The bed then holds 540 kg of catalyst per m³, with 0.74 L of gas and 1.23 m² of tube wall per kg of catalyst. The paper's contact times span a factor of 330 while its flows span a factor of 3, so the paper set most of its contact times with the catalyst mass, and the script does the same: each contact time in the paper's Figure 2 is a separate bed of \(\tau \dot V_\text{STP}\) kg of catalyst.

## Hot-spot temperature

The temperatures in the paper's Figure 2 are the hottest points of the beds, and the paper does not report the bath temperatures. For each contact time, `bath_for_hot_spot()` finds the bath temperature whose bed peaks at the temperature of the paper's Figure 2, by secant iteration on `packed_bed()`. At 830 °C the bath comes out at 683 °C for every bed of 7.5 kg s/m³ or more, and 735 °C for the shortest bed, which ends before its hot spot forms. At 700 °C the bath comes out at 649-663 °C.

## Cooling

The paper gives no heat transfer coefficient between the bed and the bath. Cooling per kg of catalyst scales with \(U(1 + D)\), where \(D\) is the quartz dilution, because quartz spreads the catalyst over more tube wall. Scanning that product against the mean deviation from the paper's Figure 2 and the largest hot-spot rise above the bath:

| \(U(1+D)\) [W/m²/K] | Mean deviation [points] | Largest rise at 830 °C [K] | Largest rise at 700 °C [K] |
|---:|---:|---:|---:|
| 1000 | 3.10 | 191 | 101 |
| 2000 | 2.55 | 192 | 75 |
| 4000 | 1.75 | 147 | 51 |
| 8000 | 1.68 | 103 | 32 |
| 14000 | 1.63 | 72 | 21 |

The script uses \(U = 1000\) W/m²/K with \(D = 3\), \(U(1+D) = 4000\) W/m²/K, the weakest cooling that keeps the largest rise inside the paper's 150 °C. Stronger cooling fits the paper's Figure 2 slightly better and gives smaller hot spots than the paper reports.

## Pantera model

```mermaid
flowchart LR
    feed["feed (CH4/O2/N2 at the bath temperature)"]
    subgraph bed["packed bed, marched in catalyst mass W"]
        direction LR
        inlet["slice at W = 0"] -->|"dF/dW, dT/dW"| slice["slice at W"]
        slice -->|"dF/dW, dT/dW"| outlet["slice at W = tau V_STP"]
    end
    subgraph fixed["held fixed"]
        bath["sand bath (T_bath)"]
    end
    gas["gas (pt.Solution, 10 custom rates)"] -.->|"rates, h_k, cp_k at each slice"| bed
    feed --> inlet
    bed <-->|"tube wall, U a_W (T_bath - T)"| bath
    outlet --> out["conversions and yields"]
```

**Figure 1.** Pantera model of the packed bed: slices marched in catalyst mass, cooled by the sand bath through the tube wall.

- **Gas:** `gas` is a [`pt.Solution`](../gases.md) holding the 10 reactions with their custom rates, every rate per kg of catalyst. At each slice of the bed, `bed_derivatives()` sets the slice's temperature and composition on `gas` and reads `net_production_rates`, `partial_molar_enthalpies`, and `partial_molar_cp`.
- **Bed:** a steady packed bed with no Cantera reactor object. `packed_bed()` marches the slices from inlet to outlet in catalyst mass with an adaptive Runge-Kutta method, carrying the molar flows and the temperature.
- **Sand bath:** held at one temperature for the whole bed. The tube wall carries heat between the bed and the bath at \(U a_W (T_\text{bath} - T)\) per kg of catalyst, and `bath_for_hot_spot()` picks the bath temperature that puts the bed's hottest slice at the temperature of the paper's Figure 2.
- **Cantera's plug flow reactor:** Cantera 3.2's `FlowReactor` integrates a plug flow reactor along its length and ignores heat transfer through walls. A test run for this page sent nitrogen at 1000 K 0.5 m past a wall to a 300 K reservoir, and the gas left at 1000.000 K for every heat transfer coefficient from 0 to 1e6 W/m²/K. The bed sheds its reaction heat to the sand bath through the tube wall, so the script integrates the bed in its own Runge-Kutta loop.

## Results

The full script below runs both temperatures with the packed bed, and again with the whole bed held at the hot-spot temperature, in about 6 s. Over the 67 readings of the paper's Figure 2, the packed bed sits a mean of 1.75 percentage points from the paper, and the isothermal bed 2.23. At the longest contact time, 50 kg s/m³:

| Quantity [%] | 830 °C, paper | 830 °C, packed bed | 830 °C, isothermal | 700 °C, paper | 700 °C, packed bed | 700 °C, isothermal |
|:---|---:|---:|---:|---:|---:|---:|
| CH4 conversion | 18.7 | 16.7 | 18.0 | 7.7 | 7.0 | 10.8 |
| O2 conversion | 96.3 | 97.5 | 100.0 | 53.1 | 53.7 | 80.0 |
| C2H6 yield | 6.59 | 6.44 | 7.46 | 2.10 | 1.64 | 2.89 |
| C2H4 yield | 5.85 | 3.10 | 3.67 | 0.28 | 0.21 | 0.74 |
| CO2 yield | 4.72 | 4.95 | 5.38 | 2.75 | 2.59 | 4.37 |
| CO yield | 1.43 | 2.19 | 1.53 | 2.10 | 2.53 | 2.82 |

The figure readings come from reading the paper's Figure 2 pixel by pixel from the published PDF. At each contact time the methane conversion read off panel a matches the sum of the four carbon yields read off panels b and c to within 0.2 percentage points at 830 °C.

The isothermal bed holds every particle at the hot-spot temperature, so it over-predicts every rate: at 700 °C it converts 80% of the oxygen where the experiment converts 53%. The packed bed puts the hot spot 11-14% of the way along the longest beds, 147 K above the bath at 830 °C and 50 K above it at 700 °C, and the rest of the bed runs near the bath temperature. With that profile the oxygen conversion lands within 1.3 percentage points of the paper at 50 kg s/m³ at both temperatures, and the CO2 yield within 0.25.

Two gaps remain. The model makes half the measured ethylene at 830 °C: after the oxygen is gone, only the slow gas-phase step 7 turns ethane into ethylene, and the bed after the hot spot runs 150 K colder than the hot spot. The short beds at 830 °C convert too little: a bed of 1.5 or 3.5 kg s/m³ ends while its temperature is still rising, so its hottest point is its outlet and the rest of the bed runs colder.

The script also saves the plot to `oxidative_coupling_of_methane.png`. Lines are Pantera, open symbols the paper's Figure 2, red 830 °C, and blue 700 °C. The top row compares the packed bed with all six quantities of the paper's Figure 2. The bottom left and middle panels compare the packed bed (solid) with the isothermal bed (dotted) for the oxygen conversion and the total C2 yield. The bottom right panel shows the temperature along the shortest and longest beds.

![Six panels. Top row, the packed bed against the paper's Figure 2 for contact times from 0 to 50 kg s per cubic meter: oxygen conversion at 830 C climbs to 97% close to the measured points from 7.5 on, and at 700 C meets the measured points from 15 on, up to 53%; ethane at 830 C levels at 6.4% near the measured 6.6-7.1% and ethylene at 3.1% below the measured 5.9%; CO2 runs within 0.8 points of the measured points from 15 on. Bottom left, oxygen conversion: the dotted isothermal lines reach 100% by 7.5 at 830 C and 80% at 700 C, above the measured points, while the solid packed-bed lines follow the measured points. Bottom middle, total C2 yield: the isothermal bed runs higher than the packed bed at both temperatures, and both run below the measured 12.4% at 830 C. Bottom right, bed temperature against position: the 50 kg s per cubic meter beds peak at 830 C at 14% of the bed over a 683 C bath and at 700 C over a 650 C bath, while the 3.5 kg s per cubic meter beds rise all the way to the outlet.](img/oxidative-coupling-of-methane.png)

**Figure 2.** Packed bed against the paper's Figure 2 (top row), packed bed against isothermal bed (bottom left and middle), and temperature along the bed (bottom right).

## Limits

This tutorial is for teaching and demonstration only. It shows how to carry a published set of lumped catalytic rate laws into Cantera with custom rates and run them in a non-isothermal packed bed. The differences from the paper's Figure 2 are not findings about the paper's kinetics. The differences below are starting points for anyone who wants to analyze the disagreement:

- **Temperature profiles:** the paper fitted its parameters with the measured temperature profile of each run. The script computes the profile from an assumed bed-to-bath heat transfer coefficient and dilution, and matches only the hot-spot temperature.
- **One-dimensional bed:** the model has no radial temperature profile, no axial dispersion, and no temperature difference between gas and particle, and it lumps the wall and radial heat transfer into one coefficient.
- **Bed and flow:** the voidage, the dilution, the feed flow, the 1 bar total pressure, and standard conditions of 273.15 K and 1 atm are assumptions. The paper's model also counted the gas volume after the catalyst for the gas-phase step.
- **Printed equations:** the script reads eq. 12's CO2 term with \(p_{CO_2}\) and eq. 13's denominator with power 2.
- **Lumped products:** the paper's "ethylene+" lumps ethylene, propane, and propene, and the model has only ethylene.

## Full script

The script lives at `docs/tutorials/oxidative_coupling_of_methane.py` in the Pantera repository. Run `python oxidative_coupling_of_methane.py` to print the bed properties, the deviations of both models, and the packed-bed comparison with the paper's Figure 2, and to save the plot.

```python
--8<-- "docs/tutorials/oxidative_coupling_of_methane.py"
```
