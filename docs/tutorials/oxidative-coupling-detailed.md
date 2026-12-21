# Oxidative Coupling of Methane: Detailed Chemistry

This tutorial rebuilds the packed-bed model of Karakaya, Zhu, Loebick, Weissman, and Kee (2018) for oxidative coupling of methane over a Mn/Na2WO4/SiO2 catalyst: 39 elementary gas-phase reactions with radicals, 26 elementary surface steps on catalyst sites, and a 16 cm packed bed in a furnace. It writes both mechanisms into Cantera from the paper's tables, solves the bed two ways, one cell after another and with heat conduction along the bed by a split solve, and compares the results with the paper's Figures 4c and 5. A last section swaps the gas phase for GRI-Mech 3.0 to show which half of the model does the chemistry.

The [Oxidative Coupling of Methane](oxidative-coupling-of-methane.md) tutorial covers the same reaction with 10 lumped rate laws fitted by Stansch et al. (1997). This tutorial goes to the elementary level.

## Prerequisites

- Python 3.9 or newer.
- Cantera 3.0 or newer.
- Pantera; see [Installation](../installation.md).
- Matplotlib, for the plots: `pip install matplotlib`.

## Paper and figures

C. Karakaya, H. Zhu, C. Loebick, J. G. Weissman, and R. J. Kee, "[A detailed reaction mechanism for oxidative coupling of methane over Mn/Na2WO4/SiO2 catalyst for non-isothermal conditions](https://doi.org/10.1016/j.cattod.2018.02.023)," Catalysis Today 312:10-22, 2018. The accepted manuscript is free at [OSTI](https://www.osti.gov/pages/servlets/purl/1538069).

The paper's reactor, from its Section 3 and Table 5:

- **Bed:** 30 g of Mn/Na2WO4/SiO2 catalyst mixed with 30 g of silica, 16 cm long in a quartz tube 3.175 cm across, porosity 0.33, catalyst surface area 1.6e4 cm² per cm³ of bed. That area times the bed volume is 203 m², close to the catalyst's measured surface area of about 7 m²/g times 30 g.
- **Feed:** 300 mL/min at 298 K and 1 bar. At CH4/O2 = 5 the feed is 32.0% CH4, 6.4% O2, and the rest N2.
- **Furnace:** set from 600 to 850 °C, at 1 atm.

The paper's model is one-dimensional, with separate gas and solid temperatures, Dusty-Gas diffusion through the pores, and heat conduction and radiation through the solid. Two figures are rebuilt here:

- **The paper's Figure 4c:** the model's catalyst temperature along the bed at a 700 °C furnace and CH4/O2 = 5.
- **The paper's Figure 5:** measured methane conversion, C2H4 selectivity, and C2+ yield (C2H4, C2H6, C3H6, and C3H8) against furnace temperature at CH4/O2 = 5.

## Gas-phase mechanism

The paper's Table 3 lists 39 reversible elementary reactions among 22 species: 12 molecules and 10 radicals (H, O, OH, HO2, CH3, CHO, CH3O, C2H5, C2H3, and C3H7). The reactions also make H2, and N2 rides along, so the gas phase has 24 species. The paper adapted the set from Chen, Couwenberg, and Marin (1994) and refit rates against its own reactor. Every rate has the form \(k = A\, e^{-E/RT}\) with \(A\) in cm, mol, and s, and the reverse rates come from thermodynamics.

The paper takes thermodynamics from the GRI-Mech 3.0 database. Cantera's `gri30.yaml` has 22 of the 24 species; propene (C3H6) and n-propyl (C3H7) come from the NASA Glenn database that ships with Cantera as `nasa_gas.yaml`. GRI-Mech names the formyl radical HCO, where the paper writes CHO.

`gas_phase()` turns each row of Table 3 into a Cantera reaction. The units of \(A\) depend on the reaction's order, counting a third body M as one reactant:

```python
for equation, A, E in TABLE_3:
    order = len([t for t in equation.split("<=>")[0].split() if t != "+"])  # M counts as one
    units = {1: "1/s", 2: "cm^3/mol/s", 3: "cm^6/mol^2/s"}[order]
    reactions.append(ct.Reaction.from_yaml(
        f"equation: {equation}\nrate-constant: {{A: {A} {units}, b: 0.0, Ea: {E} kJ/mol}}", empty))
gas = pt.Solution(thermo="ideal-gas", kinetics="gas", species=species, reactions=reactions)
```

Two rows of Table 3 are printed unbalanced, and the script balances them:

- **Reaction 10:** printed CH3O + M <=> CH2O + M, missing an H atom. The script uses CH3O + M <=> CH2O + H + M.
- **Reaction 16:** printed CO + HO2 <=> CO2 + OH + M, with a third body on one side only. The script drops the M.

## Surface mechanism

The paper's Table 4 lists 27 irreversible surface steps on one type of catalyst site, written Mn(s), with a site density of 4.57e-11 mol/cm². The steps exchange CH3, C2H3, and C2H5 radicals with the gas, and the surface species are Mn(s), O(s), OH(s), H2O(s), CH3O(s), CH2O(s), CHO(s), CO(s), and CO2(s). `surface_phase()` writes the steps as a Cantera interface phase in YAML, with three kinds of rate:

- **Sticking coefficients:** the four adsorption steps for O2, H2O, CO, and CO2 give the probability that a molecule striking a bare site sticks, in place of a rate constant. Cantera turns a sticking coefficient into a rate from the gas's collision rate with the surface.
- **Coverage-dependent activation energies:** oxygen desorption (step 2) and methane activation by surface oxygen (step 3) get easier as the surface fills with oxygen, by 110 kJ/mol times the O(s) coverage.
- **Arrhenius rates:** every other step.

```yaml
- equation: CH4 + O(s) => CH3 + OH(s)
  rate-constant: {A: 28500.0, b: 0, Ea: 134.4 kJ/mol}
  coverage-dependencies: {O(s): {a: 0, m: 0, E: -110.0 kJ/mol}}
- equation: O2 + 2 Mn(s) => 2 O(s)
  sticking-coefficient: {A: 0.3, b: 0, Ea: 0.0 kJ/mol}
```

Steps are irreversible, so the surface species need no real thermodynamics. The script gives them zero enthalpy and entropy. At steady state the surface species neither build up nor deplete, so the heat that reaches the gas is the enthalpy change of the gas species alone, the same accounting as the paper's eq. 25.

Table 4 has four printing errors, and step 27 does not fit a surface phase:

- **Step 2:** printed 2 O(s) => O2 + M(s) + Mn(s). The script uses two Mn(s) sites.
- **Steps 5 and 6:** printed with H(s) where the pattern of steps 3-8 and the atom balance need O(s): C2H4 + O(s) => C2H3 + OH(s) and the reverse.
- **Footnote:** names steps 1, 12, 23, and 26 as adsorption steps; step 26 is CO2 desorption, and step 25, CO2 adsorption, is the fourth sticking coefficient.
- **Step 27:** 4 HO2 => 3 O2 + 2 H2O involves no surface species, and the script leaves the step out.

## Pantera model

```mermaid
flowchart TB
    upstream["state leaving cell i-1"]
    subgraph bedcell["BedCell (PanteraReactorNet subclass), cell i"]
        direction TB
        res_in["inlet (Reservoir)"]
        reactor["cell (IdealGasReactor)"]
        res_out["outlet (Reservoir)"]
        res_in -->|"MassFlowController, feed mass flow"| reactor
        reactor -->|"PressureController"| res_out
    end
    subgraph fixed["held fixed"]
        furnace["furnace (Reservoir at the furnace temperature)"]
    end
    catalyst["Mn_surface (Interface), the cell's share of 203 m2 of catalyst"] -.->|"ReactorSurface"| reactor
    upstream --> res_in
    reactor <-->|"Wall, U through the tube wall"| furnace
    res_out --> downstream["state entering cell i+1"]
```

**Figure 1.** Pantera model of one bed cell: a `BedCell` network fed by the cell upstream, with its share of the catalyst and a wall to the furnace.

- **Cells:** the bed is 50 stirred cells: 20 cells growing geometrically from 0.1 mm to fill the first centimeter, where the oxygen is used up, then 30 equal cells of 5 mm. Each cell holds its share of the bed's gas volume (porosity times bed volume) and of the catalyst area.
- **BedCell:** a [`PanteraReactorNet`](../reactor-networks.md#custom-network-example-subclassing-panterareactornet) subclass holding one cell. The cell's inlet reservoir holds the state leaving the cell upstream, a mass flow controller feeds the cell at the bed's mass flow, and a pressure controller drains the cell to an outlet reservoir. A `ReactorSurface` puts the catalyst in the cell.
- **Furnace:** a `Wall` between the cell and a reservoir at the furnace temperature, with heat transfer coefficient \(U\) = 2 W/m²/K over the cell's share of the tube wall. The paper gives no wall coefficient; its model assumes a constant heat flux from the furnace into the bed. The small \(U\) here lets the bed run above the furnace, as the paper's Figure 4c does.

!!! warning "Solving all cells at once is too slow"
    Cantera can solve all the cells together as one network, with walls between neighboring cells carrying conduction. A 40-cell version of that network did not reach steady state in 10 minutes here. Cantera's sparse solver does not handle coverage-dependent surface rates, and Table 4 steps 2 and 3 have coverage-dependent rates, so Cantera falls back to a dense matrix of about 1,400 unknowns and steps through ignition in time.

The page solves the bed in two steps. Solver 1 solves the cells one at a time, inlet to outlet, which is fast and leaves out conduction. Solver 2, the split solve, restores conduction by alternating two cheap solves: the chemistry, one cell at a time at fixed temperatures, and the energy balance of the whole bed, one linear system for every cell's temperature. The alternation repeats until the temperatures stop changing, and the final temperatures and compositions satisfy the steady chemistry and the steady energy balance with conduction in every cell, the steady state the all-cells-at-once network was after.

## Solver 1: cells one after another

`march()` solves cell 1 to steady state, hands the state leaving cell 1 to cell 2, and so on down the bed, with each cell's energy equation on and its wall to the furnace:

```python
for i, length in enumerate(dz):
    cell = BedCell(gas, surf, state, mdot, length, T_furnace)
    cell.advance_to_steady_state()
    state = cell.cell.phase.TPY
```

Each cell sees only the cell upstream, so heat flows only with the gas. Heat conduction through the bed, from hot catalyst back toward the inlet and forward down the bed, is missing. By the numbers in the paper's Table 5 it should not be missing: conduction through the solid, \((1 - 0.33) \times 1.1\) W/m/K over the 7.9 cm² cross-section, carries heat about as far as the gas flow does over a length of \(\lambda A / (\dot m c_p)\), about 9 cm at this flow (own estimate). The one-after-another bed puts all of the reaction heat into the first few millimeters.

## Solver 2: split solve with conduction

The split solve separates the chemistry from the heat. Given a temperature for every cell, the chemistry is a march like solver 1 with each cell held at its temperature. Given the heat each cell's chemistry releases, the temperatures solve a linear energy balance with conduction. The split solve alternates the two until the temperatures stop changing:

1. **Chemistry at fixed temperatures:** `march(..., temperatures=T)` holds each cell at \(T_i\) and records the heat its chemistry releases, \(q_i = \dot m \left[h(T_i, Y_{\text{in}}) - h(T_i, Y_{\text{out}})\right]\), the enthalpy change of the gas composition at the cell temperature.
2. **Energy balance with conduction:** `energy_profile()` solves, for every cell \(i\),

    $$
    \dot m c_{p,i} (T_{i-1} - T_i) + q_i + k_{i-1}(T_{i-1} - T_i) + k_{i}(T_{i+1} - T_i) + U A_{w,i} (T_\text{f} - T_i) = 0
    $$

    where \(k_i = \lambda A / \Delta z\) is the conductance between cells \(i\) and \(i+1\), \(A_{w,i}\) the cell's tube wall area, and \(T_\text{f}\) the furnace temperature. The feed enters at the furnace temperature, and no heat conducts out of either end of the bed. The balance is a tridiagonal linear system, one row per cell, solved with `np.linalg.solve`.
3. **Relaxation:** the new profile moves the old one halfway, \(T \leftarrow T + 0.5\,(T_\text{new} - T)\), and the loop stops when no cell moves more than 0.5 K.

The split solve starts from the solver 1 profile.

```python
states, heat, mdot = march(gas, surf, T_furnace, dz)          # solver 1, the starting profile
T = np.array([s[0] for s in states])
for iteration in range(max_iter):
    states, heat, mdot = march(gas, surf, T_furnace, dz, temperatures=T)
    T_new = energy_profile(gas, states, heat, mdot, dz, T_furnace)
    change = np.max(np.abs(T_new - T))
    T = (1 - relax) * T + relax * T_new
    if change < tol:
        break
```

## Temperature along the bed

At a 700 °C furnace, the split solve converges in 11 iterations. The largest change in the temperature profile from one iteration to the next falls 105, 68, 38, 20, 10, 4.9, 2.3, 1.1, 0.5, 0.3, and 0.2 K, so each iteration about halves the change, the effect of the 0.5 relaxation.

![Bed temperature against position from 0 to 16 cm at a 700 C furnace. The one-after-another profile, dashed red, starts at the 700 C furnace, jumps to 1082 C within the first 0.4 cm, and falls to 718 C at the outlet. The split-solve iterations, thin lines from dark purple to light green, start from that profile and settle on the thick green converged profile, which starts at 952 C at the inlet, falls smoothly to 860 C at 4 cm, and reaches 755 C at the outlet. The paper's Figure 4c model, open circles, starts at 805 C, peaks at 822 C near 1 cm, and falls to 720 C, close to the converged profile beyond 8 cm.](img/ocm-detailed-temperature.png)

**Figure 2.** Bed temperature at a 700 °C furnace: one after another, every split-solve iteration, and the paper's Figure 4c.

- **One after another:** the inlet cells take the full heat of the oxygen burning out in the first 4 mm, and the bed peaks at 1082 °C. Nothing carries that heat upstream, so the first cells sit at the furnace temperature.
- **Split solve:** conduction carries heat back to the inlet and spreads it down the bed. The peak drops to 953 °C and moves to the inlet, and the outlet runs 37 K warmer, at 755 °C.
- **The paper's Figure 4c:** the paper's model peaks at 822 °C, 131 K below the split solve. The paper adds radiation to the bed's conductivity and solves separate gas and solid temperatures, and both spread the heat further.

## Species along the bed

![Mole fractions against position on a scale that stretches the first 0.5 cm. Left: oxygen falls from 0.057 to zero by 0.15 cm; water rises to 0.08; CO2 rises to 0.02; ethane peaks at 0.020 near 0.07 cm and falls to 0.0015 at the outlet; ethylene rises steadily to 0.017; hydrogen to 0.012; CO peaks at 0.009 near 0.06 cm and settles at 0.003. Right: methane falls from 0.307 to 0.242 by 0.15 cm and stays near 0.246.](img/ocm-detailed-species.png)

**Figure 3.** Gas composition along the bed from the split solve at a 700 °C furnace.

All of the oxygen is gone in the first 1.5 mm. In that zone methane burns to water and CO2 and couples to ethane, which peaks at 0.020. After the oxygen is gone, the bed keeps working: ethane turns into ethylene and hydrogen over the next 15 cm, through the ethyl radical in the gas phase. The paper's Figure 4 shows the same two zones, with the oxygen gone within about 2 cm.

## Results against the paper's Figure 5

![Three panels against furnace temperature from 600 to 850 C. Methane conversion: the paper's measured points rise from 13% at 600 C to about 21% at 700-800 C; the split solve, solid blue, runs from 22% to 27%; the one-after-another bed, dashed red, climbs from 22% to 34%. C2H4 selectivity: the measured points rise from 2% at 600 C to 43% at 800 C; the split solve sits at 40-47% from 600 to 750 C and falls to 30% at 850 C; the one-after-another bed falls from 42% to 25%. C2+ yield: the measured points rise from 1.5% at 600 C to 12% at 750 C and fall to 7.7% at 850 C; both solvers run from 12-14% at 600 C down to 9-11% at 850 C.](img/ocm-detailed-figure5.png)

**Figure 4.** Methane conversion, C2H4 selectivity, and C2+ yield against furnace temperature at CH4/O2 = 5: both solvers against the paper's measured points.

| Furnace [°C] | CH4 conversion, paper | split solve | one after another | C2+ yield, paper | split solve | one after another |
|---:|---:|---:|---:|---:|---:|---:|
| 600 | 13.1 | 22.3 | 22.1 | 1.5 | 14.5 | 12.5 |
| 650 | 17.5 | 22.0 | 24.1 | 8.1 | 13.7 | 12.4 |
| 700 | 20.7 | 22.4 | 26.2 | 10.8 | 12.9 | 12.0 |
| 750 | 21.2 | 23.7 | 28.7 | 12.0 | 11.9 | 11.8 |
| 800 | 21.0 | 25.3 | 31.2 | 11.4 | 10.6 | 11.3 |
| 850 | 19.9 | 27.2 | 33.8 | 7.7 | 9.3 | 10.6 |

All values are percent. Conduction matters most for methane conversion: from 700 to 850 °C the split solve stays within 7.3 points of the measured conversion, where the one-after-another bed runs up to 14 points high, because its 1100 °C inlet cells burn more methane. From 700 to 800 °C the split solve's C2+ yield lands within 2.1 points of the measured yield.

Below 700 °C both solvers miss: the experiment's catalyst barely lights off at 600 °C, while the model's bed lights off at every furnace temperature, because Karakaya's gas phase burns the oxygen on its own (next section). The paper's own model also runs above the measured conversion at 600 °C.

## Inert packing after the catalyst

The Pantera author observed, in work on industrial OCM reactors, that inert packing after the catalyst adds a few percent of ethylene even though the packing reacts with nothing. The hot gas leaving the catalyst carries ethane and radicals, and gas-phase chemistry keeps running in the hot packing. `inert_zone()` adds 10 cm of packing after the catalyst: cells with the bed's porosity and furnace walls, without the `ReactorSurface`.

- **700 °C furnace:** C2+ yield rises from 12.88% at the end of the catalyst to 13.22% after 5 cm and 13.45% after 10 cm of packing.
- **800 °C furnace:** from 10.56% to 11.03% and 11.33%.

Almost all of the gain is propene, which grows from 0.0014 to 0.0020-0.0022 through CH3 adding to ethylene (C2H4 + CH3 <=> C3H7) and the propyl radical losing an H atom. Ethylene itself rises by less than 1%. This model has little ethane left to dehydrogenate at the end of its catalyst bed, 0.0015 at 700 °C and 0.0002 at 800 °C, where the paper's model in its Figure 4b still has about 0.0065. A catalyst bed that leaves more ethane, or packing held hotter, would give the inert zone more to convert.

## Mechanism comparison

Isothermal beds at 700 °C, every cell held at the furnace temperature, show which half of the model makes the products:

![Two panels against position on a scale that stretches the first 0.5 cm, for isothermal beds at 700 C. Oxygen: Karakaya's gas with the surface, solid blue, and Karakaya's gas with no catalyst, dashed orange, both fall from 0.064 to below 0.01 by 16 cm, the no-catalyst bed slightly behind; GRI-Mech 3.0 with the surface, dash-dot green, stays at 0.064. C2 products: both Karakaya beds rise to 0.007-0.009 by 16 cm, the no-catalyst bed ending higher; the GRI-Mech bed stays at zero.](img/ocm-detailed-mechanisms.png)

**Figure 5.** Oxygen and C2 products along isothermal beds at 700 °C, for three combinations of gas phase and surface.

- **Karakaya gas with the surface:** 13.8% methane conversion, 4.8% C2+ yield.
- **Karakaya gas, no catalyst:** 16.1% methane conversion, 5.6% C2+ yield. The gas phase alone burns the oxygen and makes the C2 products; the surface steps quench methyl radicals and slightly slow the bed down.
- **GRI-Mech 3.0 with the surface:** oxygen falls only from 0.0640 to 0.0639 over the 16 cm bed, and the outlet holds 0.00005 CO2 and 0.000002 ethane. Two measurements at the feed state, 700 °C, show the cause:
    - **Surface:** Table 4 step 3, CH4 + O(s) -> CH3 + OH(s), is the surface's only route for activating methane. The paper prints a pre-exponential factor of 2.85 × 10⁴ cm³/mol/s for step 3, and the other Eley-Rideal steps (a gas molecule reacting with an adsorbed species) carry 10¹² to 10¹³. At the steady oxygen coverage of 0.44, step 3 consumes 9.5 × 10⁻¹⁰ kmol/m³/s of methane, counted per unit bed volume. Oxygen adsorption (step 1) and desorption (step 2) balance each other at that coverage, so the catalyst takes up net oxygen only as fast as step 3 removes surface oxygen.
    - **Gas:** GRI-Mech 3.0 consumes 5.8 × 10⁻⁸ kmol/m³/s of oxygen. Karakaya's fitted gas phase consumes 2.3 × 10⁻⁴ kmol/m³/s, 4,000 times faster.

    Over the bed's 2.5 s residence time, neither rate in the GRI-Mech bed makes a visible change in oxygen. In Karakaya's bed the gas phase makes the methyl radicals as well, which matches the paper's own conclusion in its Section 6.4: "the primary CH3• radical formation path is via O2 reactions in the gas-phase." The paper's Section 5.2 adds that oxygen adsorption and desorption control the surface's contribution, which shrinks at high temperature.

Karakaya's 39 gas reactions are not literature rates: the paper refit them together with the surface steps against its reactor. At 800 °C, CH3 + O2 <=> CH2O + OH runs about 180 times faster than in the C1-C4 mechanism of Dooley et al. (2010, Int. J. Chem. Kinet. 42:527), and CH4 + OH <=> CH3 + H2O about 50 times faster (own comparison of the two mechanisms' rate constants). The fitted gas phase carries the catalyst's activity, the same way the Stansch rate laws on the [Oxidative Coupling of Methane](oxidative-coupling-of-methane.md) page carry the gas-phase chemistry inside catalytic rates. A surface mechanism and the gas phase it was fitted with work as a pair.

## Limits

This tutorial is for teaching. It shows how to write a published gas-phase and surface mechanism into Cantera from a paper's tables and how to solve a packed bed with and without conduction. The tutorial builds no detailed heat-transfer model of the reactor and fits no parameters to the paper's data, and the differences from the paper's Figures 4c and 5 are not findings about the paper's mechanism. With the missing data below, or with more work to fit the furnace heat transfer against the measured temperature profile, the model could be tuned closer to the paper's results.

!!! warning "The paper leaves out data needed to rebuild its reactor model"
    The paper publishes its chemistry in full, but its reactor model only as equations, without the values that set the bed temperature. The bed temperature sets the selectivity, so these gaps limit how closely any rebuild can match the paper's results:

    - **Furnace heat flux:** the paper's model takes "a constant heat flux into the catalytic zone, from the furnace" (Section 6.1) and never gives the flux. The script stands in a wall coefficient of 2 W/m²/K to a furnace at the set temperature, an assumption, and the paper's measured furnace profile (its Figure 2) is not uniform.
    - **Radiation loss:** the paper's Eq. 26 removes heat from the bed by radiation to the furnace, σεA(Ts⁴ - T∞⁴), and applies the same radiation condition at the bed inlet and outlet. The paper gives neither the emissivity ε nor the area A, and the script has no radiation loss.
    - **Radiation conductivity:** the paper adds radiation through the bed to the solid conductivity (its Eq. 22), which needs the same unknown emissivity. The split solve uses the solid fraction times the catalyst conductivity, 0.74 W/m/K.
    - **Input files:** the paper publishes no CHEMKIN input files for its mechanism or its reactor model.

## Printing errors in the paper

- **Table 3:** two gas-phase reactions printed unbalanced, listed under [Gas-phase mechanism](#gas-phase-mechanism).
- **Table 4:** four printing errors in the steps and the footnote, listed under [Surface mechanism](#surface-mechanism).
- **Table 5:** the catalyst specific heat is printed as 1.0 J/kg·K, about 1,000 times below silica's, likely meant as J/g·K. The value matters only for transients, and the script solves steady states.

## Model simplifications

- **One temperature:** the script holds the gas and the catalyst at one temperature in each cell. The paper solves separate gas and solid temperatures with heat exchange between them.
- **Transport:** the script has no diffusion along the bed or into the catalyst pores, where the paper uses the Dusty-Gas model, a diffusion model for gas in porous media.
- **Figure readings:** the experimental points and the model curve come from reading the paper's Figures 4c and 5 pixel by pixel from the accepted manuscript.

## Full script

The script lives at `docs/tutorials/oxidative_coupling_detailed.py` in the Pantera repository. Run `python oxidative_coupling_detailed.py` to print both solvers' results at six furnace temperatures, the split-solve iterations, and the mechanism comparison, and to save the four plots.

```python
--8<-- "docs/tutorials/oxidative_coupling_detailed.py"
```
