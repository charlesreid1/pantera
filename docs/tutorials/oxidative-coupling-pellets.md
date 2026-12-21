# Oxidative Coupling of Methane: Catalyst Pellets

This tutorial rebuilds the kinetic model of Couwenberg, Chen, and Marin for oxidative coupling of methane over a tin-promoted lithium on magnesium oxide catalyst (Sn/Li/MgO). The catalyst turns methane into methyl radicals, and the radicals couple to ethane in the gas, both in the pores of the catalyst pellets and in the gas between the pellets. The tutorial writes the model's 39 gas-phase reactions into Cantera, checks them against the thesis's own rates, adds the thesis's catalytic rate law, and solves a fixed bed of pellets two ways: with concentration gradients across each pellet, as the thesis does, and without them. Both are compared against the thesis's measurements.

The [Oxidative Coupling of Methane](oxidative-coupling-of-methane.md) tutorial covers the same reaction with 10 lumped rate laws fitted by Stansch et al. (1997). This tutorial goes to elementary gas-phase chemistry and to the scale of a single catalyst pellet.

## Prerequisites

- Python 3.9 or newer.
- Cantera 3.0 or newer.
- Pantera; see [Installation](../installation.md).
- Matplotlib, for the plots: `pip install matplotlib`.

## Sources

The model and the data come from one PhD thesis and three papers from the same group at Eindhoven University of Technology:

- **Thesis:** P. M. Couwenberg, "[Gas-phase chain reactions catalyzed by solids: the oxidative coupling of methane](https://doi.org/10.6100/IR428844)," PhD thesis, Eindhoven University of Technology, 1995. The thesis is the source of record here: the gas-phase mechanism (Table 3.II and Appendix 3.I), the reactor and pellet properties (Tables 2.II and 5.III), the reactor model (Chapter 4), the catalytic rate law (Chapter 6), and the measurements (Chapter 5).
- **Reactor model:** P. M. Couwenberg, Q. Chen, and G. B. Marin, "[Irreducible mass-transport limitations during a heterogeneously catalyzed gas-phase chain reaction: oxidative coupling of methane](https://doi.org/10.1021/ie9502852)," Industrial & Engineering Chemistry Research 35:415-421, 1996.
- **Kinetics:** P. M. Couwenberg, Q. Chen, and G. B. Marin, "[Kinetics of a gas-phase chain reaction catalyzed by a solid: the oxidative coupling of methane over Li/MgO-based catalysts](https://doi.org/10.1021/ie9504617)," Industrial & Engineering Chemistry Research 35:3999-4011, 1996.
- **Gas phase without catalyst:** Q. Chen, P. M. Couwenberg, and G. B. Marin, "[Effect of pressure on the oxidative coupling of methane in the absence of catalyst](https://doi.org/10.1002/aic.690400313)," AIChE Journal 40:521-535, 1994. The thesis's Table 3.II is the later version of this paper's 38-reaction set, with a 39th reaction added.

The experiments ran in a sintered alumina tube 8 mm across with a 4 mm thermocouple well along its axis, heated by a fluidized sand bath. The catalyst pellets, 0.21-0.30 mm across, were diluted with inert alumina pellets of the same size: 9 volumes of alumina to 1 of catalyst in the thesis's Table 2.II, and 7 to 1 in the 1996 kinetics paper. The measured temperature along the bed varied by too little to matter and the radial gradient was under 2 K, so the thesis models the bed as isothermal. The feed is methane and oxygen without a diluent gas.

## Gas-phase mechanism

Thesis Table 3.II lists 39 reversible elementary reactions among 23 species: 13 molecules and 10 radicals (H, O, OH, HO2, HCO, CH3O, CH3, C2H3, C2H5, and C3H7). The thesis writes the formyl radical as CHO, which GRI-Mech 3.0 calls HCO. Every rate has the form \(k = A\, e^{-E/RT}\) with \(A\) in m, mol, and s, and the reverse rates come from thermodynamics. Chen et al. (1994) started from combustion databases and adjusted the important rates against experiments without catalyst; the text of the thesis's Section 3.3 says the adjusted rates stay within a factor of 5 of their starting values, except three that moved by a factor of 10.

Thermodynamics come from Cantera's `gri30.yaml` for 21 species and from the NASA Glenn database, `nasa_gas.yaml`, for propene (C3H6) and n-propyl (C3H7). The thesis took its thermodynamics from the CHEMKIN database of Sandia National Laboratories, so the reverse rates here differ slightly from the thesis's reverse rates.

Seven reactions have a third body M, a collision partner that carries energy in or out:

- **Low-pressure reactions 10, 14, 36, and 38:** the rate is \(k\,[\mathrm{M}]\), with \([\mathrm{M}]\) the concentration of all molecules weighted by collision efficiencies relative to H2: 6.5 for H2O, 0.4 for O2, 0.75 for CO, 1.5 for CO2, and 1 for every other species.
- **Fall-off reactions 9, 21, and 28:** methyl recombination, ethyl decomposition, and vinyl decomposition sit between the low- and high-pressure limits at these conditions. Appendix 3.I of the thesis gives \(k/k_\infty = a[\mathrm{M}]/(1 + a[\mathrm{M}])\), with \(a(T)\) a polynomial in temperature. That form is the Lindemann fall-off form with \(k_0/k_\infty = a(T)\). The script fits \(a(T)\) with an Arrhenius expression over 900-1200 K, within 4.1% for reaction 21 and closer for the other two, and passes Cantera a Lindemann reaction. Table 3.II gives \(k_\infty\) for reactions 9 and 21 and \(k_0\) for reaction 28.

`gas_phase()` builds one Cantera input document in the units of the table and loads the document as a Pantera `Solution`:

```python
document = {
    "units": {"length": "m", "quantity": "mol", "activation-energy": "kJ/mol"},
    "phases": [{"name": "gas", "thermo": "ideal-gas", "elements": ["O", "H", "C"],
                "species": [s["name"] for s in species], "kinetics": "gas", "reactions": "all",
                "transport": "mixture-averaged", "state": {"T": 973.0, "P": 1e5}}],
    "species": species,
    "reactions": reactions,
}
return pt.Solution(yaml=json.dumps(document, default=dict))
```

## Gas-phase check against Table 3.II

Table 3.II also lists, for every reaction, the forward rate and the affinity over \(RT\) at one point of one experiment without catalyst: 1078 K, 400 kPa, CH4/O2 = 4, at 12% methane and 41% oxygen conversion. The affinity is \(\ln(r_f / r_b)\), the log of the forward rate over the backward rate, so the affinity column checks the thermodynamics and the rate column checks the rate constants and the radical concentrations together.

`rate_check()` runs the gas phase at 1078 K and 400 kPa in a constant-pressure Pantera network until 41% of the oxygen is converted:

```python
reactor = ct.IdealGasConstPressureReactor(gas, energy="off", clone=False)
net = pt.PanteraReactorNet([reactor])
net.advance_until(lambda r: 1 - moles()[i_O2] / N0[i_O2] > 0.41, t_max=10.0)
```

At that point the methane conversion is 11.5%, against the table's 12%.

![Two panels. Forward rates: Cantera's forward rate against Table 3.II's on log axes from 0.001 to 300 mol/m3/s; the 39 points lie between the line of equality and the line of twice the table, with one point at 6.8 times. Affinities: Cantera's affinity over RT against the table's, from -6 to 44; the points lie along the line of equality.](img/ocm-pellets-rate-check.png)

**Figure 1.** Cantera's forward rates and affinities against thesis Table 3.II, at 41% oxygen conversion, 1078 K, and 400 kPa.

- **Affinities:** the points follow the line of equality. The two thermodynamic databases agree on every reaction.
- **Forward rates:** the median is 1.9 times the table, and 35 of 39 reactions fall within a factor of 3. The thesis's experiment had a measured temperature profile with its maximum, 1078 K, at the point the table describes. This run holds 1078 K from the start, so the radicals build up at the highest temperature the whole way and the radical pool runs about twice the table's. The four reactions beyond a factor of 3 are CH2O + OH (4.3 times), CH2O + HO2 (3.7 times), HO2 + HO2 (4.1 times), and C3H7 <=> C3H6 + H (6.8 times), the last near equilibrium in both calculations.

## Catalytic rate law

The thesis's Table 6.I lists 10 catalytic steps on one kind of active site, written \*. Oxygen adsorbs as O\*, O\* pulls a hydrogen atom off methane, ethane, or ethylene and releases the radical into the gas, and water desorbs to free the site:

- **O2 adsorption:** O2 + 2\* <=> 2 O\*, in quasi-equilibrium.
- **Hydrogen abstraction:** CH4 + O\* -> CH3 + OH\*, and the same for C2H6 and C2H4.
- **Site regeneration:** 2 OH\* -> H2O + O\* + \*.
- **Methyl oxidation:** CH3 + O\* -> CH3O\*, then CH3O\* goes on to CO2 so fast that its own rate drops out.
- **CO oxidation:** CO + O\* -> CO2 + \*.
- **CO2 adsorption:** CO2 + \* <=> CO2\*, in quasi-equilibrium, a carbonate that blocks sites.
- **HO2 termination:** 4 HO2 -> 3 O2 + 2 H2O on the surface, at a rate proportional to the HO2 concentration and the catalyst's surface area.

With the two adsorptions in quasi-equilibrium and OH\* at steady state, the thesis solves for the fraction of free sites in closed form (eqs. 6.4-6.7), and `Kinetics.coverages()` follows the closed form:

$$
\theta_{O^*} = \sqrt{K_1 C_{O_2}}\,\theta_*, \qquad
\sqrt{\theta_*} = \frac{-\sqrt{g\,a} + \sqrt{g\,a + 4(1 + a + c)}}{2(1 + a + c)},
$$

with \(a = \sqrt{K_1 C_{O_2}}\), \(c = K_9 C_{CO_2}\), and \(g = (k_2 C_{CH_4} + k_3 C_{C_2H_6} + k_4 C_{C_2H_4})/(2 k_5)\). The thesis prints the ethylene term of \(g\) with C2H6 a second time; the script uses C2H4, the species of step 4. Each step's rate is its rate coefficient times a gas concentration times \(\theta_{O^*}\), in mol per m³ of pellet per second, and `Kinetics.catalytic()` turns the steps into net production rates through the five global paths of the 1996 kinetics paper's Table 2. The parameters are those of Table 6.IV. The text of the thesis's Section 6.2.4 gives the pre-exponential factors of the hydrogen abstractions and of CO oxidation to three digits, as the collision rate of each molecule with the surface, and the script uses those values where the table rounds them.

## Reactor and pellet model

The radicals that the catalyst releases live for microseconds, so they react within a few micrometers of the surface that made them. Couwenberg et al. (1996) showed that methyl radicals build up inside the pellets even where methane and oxygen show no concentration gradient, and that the gradients change the selectivity. The model therefore follows the concentration of every species across the gas between the pellets and across a pellet, at every position along the bed.

```mermaid
flowchart TB
    feed["feed: CH4 and O2 at T and p"]
    subgraph bed["solve_bed(): the fixed bed, marched in W/F from inlet to outlet"]
        direction TB
        subgraph position["Pellet: one position along the bed"]
            direction TB
            gas_cells["interstitial gas: 8 finite volumes across a cylinder of radius d_v/2"]
            pellet_cells["Sn/Li/MgO pellet: 12 finite volumes across a sphere of radius d_p/2"]
            gas_cells <-->|"diffusion through the pellet surface"| pellet_cells
        end
    end
    kinetics["Kinetics: gas_rates() from the Cantera Solution, catalytic() from the thesis rate law"]
    feed --> gas_cells
    kinetics -.->|"gas-phase rates in every cell"| gas_cells
    kinetics -.->|"gas-phase and catalytic rates in every pellet cell"| pellet_cells
    gas_cells --> outlet["gas leaving the bed: the interstitial gas averaged over its cylinder"]
```

**Figure 2.** The model: at every position along the bed, a `Pellet` holds the interstitial gas around one catalyst pellet, and a `Kinetics` object supplies the rates from Cantera and from the thesis's catalytic rate law.

The thesis's equations 4.11-4.17, with \(w = W/F_{t,0}\), the catalyst mass over the molar feed rate, as the coordinate along the bed:

- **Interstitial gas:** a cylinder of radius \(d_v/2 = (d_p/3)\,\varepsilon_b/(1-\varepsilon_b)\), the average half-distance between pellets (eq. 4.18). Flow along the bed balances diffusion across the cylinder and the gas-phase reactions:

$$
\frac{p}{RT}\,\frac{\varepsilon_b}{(1-\varepsilon_b)(1-b)\rho_p}\left[\frac{D_i}{r}\frac{\partial}{\partial r}\left(r\frac{\partial C_{i,g}}{\partial r}\right) + R_{i,g}\right] = \frac{\partial C_{i,g}}{\partial w}
$$

- **Pellet:** a sphere of radius \(d_p/2\), at steady state at every bed position. Diffusion through the pores balances the catalytic rates and the gas-phase rates in the pore volume:

$$
\frac{D_{e,i}}{\xi^2}\frac{\partial}{\partial \xi}\left(\xi^2\frac{\partial C_{i,c}}{\partial \xi}\right) + R_{i,c} + \varepsilon_c R_{i,g} = 0
$$

- **Pellet surface:** the concentrations match, and the diffusive flux leaving the gas through all the pellet surface, \(a_g\), enters the catalyst pellets, whose surface is only \(a_c = (1-b)\,a_g\) because the inert pellets take up the rest.
- **Diffusion:** Fick's law for every species in methane, which is in large excess, with Cantera's binary diffusion coefficients. Inside the pellet, \(D_e = (\varepsilon_c/\tau) D\). Cantera's effective coefficients at the thesis's example condition, 8.0e-6 m²/s for O2 and 8.4e-6 m²/s for CH3, match the thesis's Table 4.III.

The parameters, from the thesis's Tables 2.II and 5.III for the lined-out Sn/Li/MgO catalyst:

- **Bed:** porosity \(\varepsilon_b\) = 0.45; dilution \(b\) = 0.90, the volume of inert pellets over the volume of all pellets.
- **Pellet:** diameter \(d_p\) = 0.25 mm, porosity \(\varepsilon_c\) = 0.27, tortuosity \(\tau\) = 5 (assumed in the thesis, a typical value for commercial catalysts), density 2300 kg/m³, specific surface area 2800 m²/kg.

## Solver

`Pellet` splits the cylinder into 8 finite volumes and the sphere into 12, each shrinking geometrically toward the pellet surface so that the thinnest cells, 1 µm, resolve the radical profiles there. With 23 species, every bed position has 460 unknowns: 184 gas concentrations that change along the bed and 276 pellet concentrations that obey the steady pellet balance.

`bdf2()` marches the unknowns from the inlet to the outlet in 120 steps growing geometrically from \(w\) = 1e-7 kg s/mol, with the second-order backward differentiation formula, a standard implicit method for stiff equations. Each step is one nonlinear system for all 460 unknowns, which Newton's method solves. The Jacobian combines the diffusion terms, which are linear and computed once, with the chemistry of each cell, which Cantera's rates give by finite differences. A step that Newton's method cannot take in one piece is split into backward Euler half steps. Doubling the steps or the finite volumes changes the conversions by less than 0.1 percentage points.

The bed without pellet gradients drops the cylinder and the sphere: one concentration vector holds in the gas and in the pellets at every bed position, and the same marcher solves 23 unknowns. The two beds have the same chemistry and the same catalyst, and differ only in where the radicals are.

## Thesis example condition

The thesis's Table 4.II gives one measured experiment as its example: 973 K, 117 kPa, CH4/O2 = 3.7, and \(W/F_{t,0}\) = 3.8 kg s/mol, with 8.1% methane conversion and 29.6% oxygen conversion. Table 4.III lists the thesis model's concentrations at the center of a pellet at the bed outlet.

- **Pellet model:** 8.2% methane conversion and 31.8% oxygen conversion, at 52.6% C2+ selectivity.
- **No pellet gradients:** 10.1% methane conversion and 27.9% oxygen conversion, at 68.9% C2+ selectivity.

![Six panels of concentration against distance from the pellet center, 0 to 195 micrometers, with the pellet surface at 125 micrometers marked by a vertical line: pellet in red, interstitial gas in blue, and a black star at the pellet center for the thesis's Table 4.III value. O2 dips from 2.098 to 2.090 mol/m3 toward the pellet center, star at 2.1. C2H6 rises slightly toward the center, 0.178 to 0.180, star at 0.19. CH2O falls toward the center, 0.0019 to 0.0018, star at 0.001. CH3 rises from 0.00008 at the surface to 0.0006 at the center, star at 0.00059. HO2 falls from 0.00007 in the gas to 0.00002 in the pellet, star at 0.000008. H rises from 0.00000014 at the surface to 0.00000076 at the center, star at 0.00000083.](img/ocm-pellets-profiles.png)

**Figure 3.** Concentrations across the interstitial gas and a pellet at the bed outlet, at the thesis's example condition, with the thesis's Table 4.III values at the pellet center.

The methyl radical concentration at the pellet center, 5.9e-4 mol/m³, matches Table 4.III, as do O2, C2H6, and the H atom within 10%. Methyl radicals made inside the pellet reach 8 times their concentration in the gas between the pellets, and the gradient sits within about 30 µm of the surface, a few times the 7.5 µm diffusion length that the thesis's Table 4.III lists for methyl. HO2 runs the other way: the catalyst destroys HO2, so its concentration drops inside the pellet. HO2 at the pellet center is 2.6 times the thesis's value, and CH2O 1.7 times, in line with the radical pool in Figure 1.

## Space time

The thesis's Figure 5.7 varies the catalyst mass over the molar feed rate at 973 K, 200 kPa, and CH4/O2 = 4.

![Two panels against W/F from 0 to 8.5 kg s/mol. Conversions: CH4 and O2 conversion from the pellet model (solid) and without pellet gradients (dashed), with measured points at W/F 2, 4, 6, and 8; the models reach 17% CH4 and about 70% O2 conversion at W/F 8, against 11.8% and 53.3% measured. Selectivities: C2H6, C2H4, CO, and CO2 selectivity, model curves and measured points; measured CO2 selectivity stays at 48%, the pellet model's at 35-42%.](img/ocm-pellets-space-time.png)

**Figure 4.** Conversions and carbon selectivities against space time at 973 K, 200 kPa, and CH4/O2 = 4: the pellet model, the bed without pellet gradients, and the thesis's Figure 5.7 measurements.

- **Short space time:** at 2 kg s/mol the pellet model converts 6.4% of the methane and 24.5% of the oxygen, against 6.5% and 27.7% measured.
- **Long space time:** the model converts more than the experiment: 16.7% of the methane and 72.9% of the oxygen at 8 kg s/mol, against 11.8% and 53.3%. These experiments ran at 200 kPa, above the 110-150 kPa range the thesis fitted its catalytic parameters to; the 1996 kinetics paper's abstract says the model describes the measurements "adequately" up to 200 kPa.
- **Selectivities:** the measured CO2 selectivity holds at 48% at every space time, a sign that CO2 forms directly on the catalyst. The model makes CO2 at 35-42% and puts the difference into ethylene.

## Temperature and feed ratio

The thesis's Figures 5.8 and 5.9 vary the temperature at CH4/O2 = 6 and the feed ratio at 998 K, both at \(W/F_{t,0}\) = 2 kg s/mol and pressures inside the 110-150 kPa range that the thesis fitted its catalytic parameters to.

![Four panels. Top row against temperature, 948 to 1023 K, at 132 kPa, CH4/O2 = 6, W/F = 2: conversions of CH4 and O2, and selectivities to C2+ and COx, each from the pellet model (solid), without pellet gradients (dashed), and measured (points). Bottom row against feed CH4/O2 from 2 to 12 at 998 K, 127 kPa, W/F = 2, the same four quantities. The pellet model follows the measured conversions within about 2 points; without pellet gradients, C2+ selectivity sits near 80% at every temperature and reaches 86% at high CH4/O2, far above the measured 46-70%.](img/ocm-pellets-conditions.png)

**Figure 5.** Conversions and carbon selectivities against temperature (thesis Figure 5.8) and feed CH4/O2 (thesis Figure 5.9): the pellet model, the bed without pellet gradients, and the measurements.

- **Pellet model:** across the nine experiments, methane conversion within 0.9 percentage points of the measurements and oxygen conversion within 2.8. C2+ selectivity lands within 5.4 points, except at 948 K, where the model gives 55.5% against 47.5% measured.
- **No pellet gradients:** C2+ selectivity of 76-86%, 7 to 32 points above the measurements, with less oxygen converted.

The two beds hold the same chemistry and the same catalyst. Without gradients, the methyl radicals from the catalyst spread through all the gas in the bed, most of the gas sits between the pellets, and few radicals meet the O\* sites that oxidize them to CO2. With gradients, the methyl radicals stay concentrated inside the pellets, next to those sites, and more of them burn on the surface. The 1996 kinetics paper reaches the same conclusion for Sn/Li/MgO: "the catalytic oxidation of methyl radicals, rather than gas-phase reactions, limits the selectivity toward C2 products." A model of this catalyst that ignores the pellet scale overstates the selectivity by up to 32 points.

## Pellet size

Couwenberg et al. (1996) computed the C2+ selectivity against pellet diameter at the thesis's example condition (their Figure 6) and listed HO2 at the center of the interstitial gas (their Table 4). The script repeats both at the bed outlet; the 1996 paper does not say which bed position its Table 4 describes.

- **C2+ selectivity:** falls from 57.6% for 0.1 mm pellets to 51.2% for 0.4 mm pellets, the direction of the paper's Figure 6.
- **HO2 between the pellets:** falls from 8.7e-5 to 6.6e-5 mol/m³ as the pellets grow, where the paper's Table 4 rises from 2.5e-5 to 4.7e-5. The paper explains its rise by less HO2 termination on the catalyst as the pellet surface per volume of interstitial gas shrinks. This model's HO2 runs 1.4 to 3.5 times the paper's values and trends the other way, in line with the high HO2 at the pellet center in Figure 3.

## Limits

This tutorial is for teaching. It rebuilds a published model from the thesis's tables and equations and fits nothing to the data.

- **Temperature history:** the gas-phase check in Figure 1 holds 1078 K throughout, where the thesis's experiment had a measured temperature profile, so the radical pool runs about twice the thesis's.
- **Thermodynamics:** GRI-Mech 3.0 and NASA Glenn data stand in for the Sandia CHEMKIN database the thesis used. The affinities agree; small differences remain in the reverse rates.
- **Fall-off:** an Arrhenius fit to the thesis's polynomial, within 4.1% over 900-1200 K.
- **Transport data for C3H6 and C3H7:** `nasa_gas.yaml` has none, and propane's stands in. Propene and the n-propyl radical stay at trace levels.
- **Grid:** finite volumes in place of the thesis's orthogonal collocation, resolved to 1 µm at the pellet surface.
- **HO2:** about 2-3 times the thesis's values at the pellet center and between the pellets, with the opposite trend against pellet diameter.
- **Measurements:** read pixel by pixel from the thesis's Figures 5.7-5.9. The thesis does not list the 24 experiments it fitted the catalytic parameters to.

## Full script

The script lives at `docs/tutorials/oxidative_coupling_pellets.py` in the Pantera repository. Run `python oxidative_coupling_pellets.py` to print every comparison above and save the four plots; the full run takes about two minutes.

```python
--8<-- "docs/tutorials/oxidative_coupling_pellets.py"
```
