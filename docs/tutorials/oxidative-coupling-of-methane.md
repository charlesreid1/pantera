# Oxidative Coupling of Methane

This tutorial rebuilds Figure 2 of Stansch, Mleczko, and Baerns (1997): methane and oxygen over a La2O3/CaO catalyst in an isothermal fixed bed, with conversions and product yields against contact time at 700 °C and 830 °C. The paper's kinetics are 10 lumped rate laws, six of them Hougen-Watson laws with an adsorption term in the denominator. Cantera has no built-in reaction type for those laws, so the tutorial writes each law as a Python custom rate and loads all 10 into an ordinary Cantera `Solution`.

## Prerequisites

- Python 3.9 or newer.
- Cantera 3.0 or newer, for custom Python rates (`ct.ExtensibleRate`).
- Pantera; see [Installation](../installation.md).
- Matplotlib, for the plot at the end: `pip install matplotlib`.

## Paper and figure

Z. Stansch, L. Mleczko, and M. Baerns, "[Comprehensive Kinetics of Oxidative Coupling of Methane over the La2O3/CaO Catalyst](https://doi.org/10.1021/ie960562k)," Industrial & Engineering Chemistry Research 36:2568-2579, 1997.

Oxidative coupling of methane (OCM) turns methane and oxygen into ethane and ethylene over a basic oxide catalyst at 700-950 °C. The same catalyst also burns methane and the C2 products to CO and CO2, so the useful yield is a race between coupling and combustion. The paper measured 135 runs in a quartz microreactor 6 mm across, with the catalyst diluted in quartz particles and the tube held in a fluidized sand bath. Over those runs the paper fitted a 10-step model:

- **Primary steps:** methane to CO2 (step 1), to ethane (step 2), and to CO (step 3).
- **Consecutive steps:** CO to CO2 (step 4), ethane to ethylene with oxygen (step 5) or by itself in the gas phase (step 7), ethylene to CO with oxygen (step 6) or with steam (step 8), and the water-gas shift in both directions (steps 9 and 10).

Figure 2 plots the conversions of methane and oxygen and the carbon yields of ethane, ethylene, CO, and CO2 against the contact time \(m_\text{cat}/\dot V_\text{STP}\), the catalyst mass over the feed flow at standard conditions, from 0 to 50 kg s/m³. The feed is 70% CH4, 10% O2, and 20% N2.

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

The printed paper leaves two details open. Eq. 12 prints \(p_{O_2}\) in the CO2 term of its denominator, where Table 3 gives that term a CO2 adsorption constant, so the script reads the term as \(p_{CO_2}\). Eq. 13 prints the denominator's power as a bare \(n\). The script defaults to 2, the power of eq. 12, and also runs a power of 1 to compare the two readings against Figure 2.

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
    __slots__ = ("step", "loading", "exponent")
    ...
    def eval(self, data):
        ...
        r = k * p[carbon] ** m * p["O2"] ** n / (1 + co2) ** self.exponent
        return r * self.loading   # kmol/m^3/s
```

The `@ct.extension` decorator registers the class under a name, and `ct.ReactionRate.from_dict()` builds a rate of that type from a dictionary of parameters. `mechanism()` builds the 10 reactions with species thermodynamics from GRI-Mech 3.0, sets their orders to zero, and makes a `Solution`:

```python
rate = ct.ReactionRate.from_dict(dict(type="stansch-hougen-watson", step=1, exponent=2.0, loading=...))
rxn = ct.Reaction(equation="CH4 + 2 O2 => CO2 + 2 H2O", rate=rate)
rxn.orders = {s: 0.0 for s in rxn.reactants}
gas = pt.Solution(thermo="ideal-gas", kinetics="gas", species=species, reactions=reactions)
```

The `loading` turns a rate per gram of catalyst into a rate per m³ of gas: grams of catalyst per m³ of gas in the bed, divided by 1000 for kmol. The script takes a bed voidage of 0.4 and one volume of quartz per volume of catalyst, with the paper's particle density of 3600 kg/m³, which gives 3.7e-4 m³ of gas per kg of catalyst. Raising the quartz dilution to 20 volumes per volume of catalyst changes the ethylene yield at 830 °C by less than 0.7 percentage points, so the assumed dilution barely matters.

The `Solution` behaves like any other Cantera mechanism. In a gas part way through the bed at 830 °C, `gas.net_rates_of_progress` gives the 10 rates in kmol/m³/s:

```text
  2.191e-01  CH4 + 2 O2 => CO2 + 2 H2O
  8.841e-01  2 CH4 + 0.5 O2 => C2H6 + H2O
  5.748e-01  CH4 + O2 => CO + H2 + H2O
  3.327e-01  CO + 0.5 O2 => CO2
  4.756e-01  C2H6 + 0.5 O2 => C2H4 + H2O
  4.643e-01  C2H4 + 2 O2 => 2 CO + 2 H2O
  4.771e-04  C2H6 => C2H4 + H2
  1.271e-04  C2H4 + 2 H2O => 2 CO + 4 H2
  1.979e-02  CO + H2O => CO2 + H2
  5.369e-03  CO2 + H2 => CO + H2O
```

## Pantera model

```mermaid
flowchart LR
    table["Table 3 parameters"] -->|"ct.ReactionRate.from_dict()"| rates["10 custom rates"]
    rates --> gas["gas (Solution, orders 0)"]
    gri["gri30.yaml species thermo"] --> gas
    subgraph net["PanteraReactorNet"]
        reactor["IdealGasConstPressureReactor, energy off"]
    end
    gas -->|"contents"| reactor
    reactor -->|"advance_until(): contact time"| tau["conversions and yields against m_cat / V_STP"]
```

- **Reactor:** the fixed bed is a plug flow reactor. A parcel of gas moving through an isothermal plug flow reactor at constant pressure is a constant-pressure batch reactor, so the script follows one parcel in Cantera's `IdealGasConstPressureReactor` with the energy equation off, which holds the temperature fixed.
- **Network:** a [`PanteraReactorNet`](../reactor-networks.md#panterareactornet) holds the reactor, and `net.advance_until()` steps the network until the parcel has seen 50 kg s/m³ of catalyst.
- **Contact time:** the parcel sees catalyst at a rate of its gas volume times the catalyst per gas volume, so the condition that `advance_until()` calls adds up \(\int V\, dt\) and divides by the parcel's volume at standard conditions:

```python
def record(r):
    state["tau"] += (r.volume + state["V"]) / 2 * (net.time - state["t"]) / GAS_PER_CATALYST / V_stp
    ...
    return state["tau"] >= tau_max
```

The script assumes a total pressure of 1 bar; the paper's runs span 100 to 130 kPa.

## Results

The full script below runs both readings of eq. 13 at both temperatures in about 10 s. With the denominator power of 2, the model sits a mean of 2.2 percentage points from the 67 readings of Figure 2. With a power of 1 the mean is 3.1 percentage points, so the script keeps 2. At the longest contact time, 50 kg s/m³, Pantera against Figure 2:

| Quantity [%] | 830 °C, paper | 830 °C, Pantera | 700 °C, paper | 700 °C, Pantera |
|:---|---:|---:|---:|---:|
| CH4 conversion | 18.7 | 18.0 | 7.7 | 10.8 |
| O2 conversion | 96.3 | 100.0 | 53.1 | 80.0 |
| C2H6 yield | 6.59 | 7.46 | 2.10 | 2.89 |
| C2H4 yield | 5.85 | 3.67 | 0.28 | 0.74 |
| CO2 yield | 4.72 | 5.38 | 2.75 | 4.37 |
| CO yield | 1.43 | 1.53 | 2.10 | 2.82 |

The figure readings come from reading Figure 2 pixel by pixel from the published PDF. At each contact time the methane conversion read off panel a matches the sum of the four carbon yields read off panels b and c to within 0.2 percentage points at 830 °C.

At 830 °C the model's total C2 yield at 50 kg s/m³ is 11.1% against the measured 12.4%, and its CO yield rises and falls like the measured CO yield, with a peak 0.6 percentage points higher. The model uses up the oxygen by 7.5 kg s/m³, where the experiment still has 20% of the oxygen left, and it makes too little ethylene. With the oxygen gone, nothing converts more ethane to ethylene except the slow gas-phase step 7, so the model's ethylene stops at 3.7%. At 700 °C the model runs ahead of the experiment at long contact times, converting 80% of the oxygen where the experiment converts 53%.

The script also saves the plot to `oxidative_coupling_of_methane.png`. Lines are Pantera, symbols are Figure 2, red is 830 °C, and blue is 700 °C:

![Three panels against contact time from 0 to 50 kg s per cubic meter. Left, conversions: at 830 C the model's oxygen conversion reaches 100% by 7.5 while the measured points climb to 96% by 50, and the model's methane conversion levels at 18% close to the measured 19%. At 700 C the model's oxygen conversion runs above the measured points beyond 10. Middle, C2 yields: the model's ethane at 830 C levels near 7.5% close to the measured 7%, and its ethylene levels at 3.7% below the measured rise to 5.9%. Right, carbon oxide yields: the model's CO at 830 C rises to 2.6% and falls to 1.5%, following the measured shape, and its CO2 runs 0.5 to 1.1 points above the measured points.](img/oxidative-coupling-of-methane.png)

## Limits

This tutorial is for teaching and demonstration only. It shows how to carry a published set of lumped catalytic rate laws into Cantera with custom rates and run them in a plug flow reactor. The differences from Figure 2 are not findings about the paper's kinetics. The differences below are starting points for anyone who wants to analyze the disagreement:

- **Temperature:** the paper fitted its parameters with measured temperature profiles along the bed, because not every run was isothermal. The script holds the whole bed at the bath temperature.
- **Bed and pressure:** the gas volume per kg of catalyst, the 1 bar total pressure, and standard conditions of 273.15 K and 1 atm are assumptions. The paper's model also counted the gas volume after the catalyst for the gas-phase step.
- **Printed equations:** the script reads eq. 12's CO2 term with \(p_{CO_2}\) and eq. 13's denominator with power 2, and the comparison of the two powers rests on the readings of Figure 2.
- **Lumped products:** the paper's "ethylene+" lumps ethylene, propane, and propene, and the model has only ethylene.

## Full script

The script lives at `docs/tutorials/oxidative_coupling_of_methane.py` in the Pantera repository. Run `python oxidative_coupling_of_methane.py` to print the comparison for both readings of eq. 13 and the rates of progress, and to save the plot.

```python
--8<-- "docs/tutorials/oxidative_coupling_of_methane.py"
```
