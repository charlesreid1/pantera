# Adiabatic Flame Temperature

This tutorial rebuilds example 3 of NASA's CEA users manual, the flame temperature and equilibrium products of a liquid fuel blend burned in preheated air, and then sweeps the flame temperature of methane, hydrogen, and propane over equivalence ratio, in dry and humid air.

## Prerequisites

- Python 3.9 or newer.
- Cantera 3.0 or newer.
- Pantera; see [Installation](../installation.md).
- Matplotlib, for the plot at the end: `pip install matplotlib`.

## Paper and table

CEA (Chemical Equilibrium with Applications) is NASA's equilibrium program, documented in two reports:

- S. Gordon and B. J. McBride, "[Computer Program for Calculation of Complex Chemical Equilibrium Compositions and Applications, I. Analysis](https://ntrs.nasa.gov/citations/19950013764)," NASA Reference Publication 1311, 1994.
- B. J. McBride and S. Gordon, "[Computer Program for Calculation of Complex Chemical Equilibrium Compositions and Applications, II. Users Manual and Program Description](https://ntrs.nasa.gov/citations/19960044559)," NASA Reference Publication 1311, 1996.

Example 3 of the users manual (section 7.2.1, with the output listing in appendix G) is a combustion problem at constant enthalpy and pressure, an "hp" problem in CEA's terms:

- **Fuel:** a liquid blend of 40% toluene, `C7H8(L)`, and 60% n-octane, `C8H18(L),n-octa`, by mass, at 298.15 K.
- **Oxidizer:** air preheated to 700 K.
- **Mixture:** oxidant-to-fuel mass ratio 17, an equivalence ratio of 0.852.
- **Pressures:** 100, 10, and 1 bar.

CEA reports a reactant mixture enthalpy of 317.83 kJ/kg and flame temperatures of 2419.33 K at 100 bar, 2391.60 K at 10 bar, and 2340.16 K at 1 bar, with the mole fraction of every product species.

## Pantera model

Every result here is an equilibrium state of a gas, so the tutorial builds no reactor or network. Cantera reads the species files, holds the thermodynamic data, and solves for equilibrium by Gibbs energy minimization. Pantera builds the fuel-air and humid-air mixtures and adds two methods to Cantera's `Solution`: `set_state()`, which takes engineering units, and `adiabatic_flame_temperature()`. The tutorial script, in plain Python, builds CEA example 3's product phase, adds up the reactant enthalpy from the liquid fuels, and runs the sweeps.

```mermaid
flowchart TB
    subgraph script["tutorial script: Python"]
        direction TB
        prod["product_gas(): NASA gas species of C, H, O, N, Ar"]
        react["reactants(): enthalpy and element amounts of air and liquid fuels"]
        cea["cea_example3(): complete-combustion start, then equilibrium"]
        flame["flame_temperature(): equivalence-ratio and humid-air sweeps"]
    end
    subgraph pantera["Pantera"]
        direction TB
        humid["HumidAir() and convert_gas_to_composition_string(): oxidizer string"]
        fuelair["FuelAir(): fuel-air mixture at an equivalence ratio, GRI 3.0"]
        setstate["Solution.set_state(): pressure in bar"]
        aft["Solution.adiabatic_flame_temperature(): equilibrates a copy"]
    end
    subgraph cantera["Cantera"]
        direction TB
        files["Species.list_from_file(): nasa_gas.yaml, nasa_condensed.yaml"]
        sol["Solution: ideal-gas thermodynamics"]
        eq["equilibrate('HP'): Gibbs energy minimization at fixed enthalpy and pressure"]
    end
    prod --> files
    react --> files
    cea --> setstate
    flame --> humid
    humid --> fuelair
    fuelair --> aft
    files --> sol
    setstate --> sol
    sol --> eq
    aft --> eq
    eq --> out["flame temperatures and product mole fractions"]
```

**Figure 1.** Division of labor in the flame temperature calculations: the tutorial script builds CEA example 3's gas and reactant enthalpy and runs the sweeps, Pantera builds the mixtures and adds two `Solution` methods, and Cantera supplies the thermodynamic data and the equilibrium solver.

- **Gases:** [`pt.FuelAir()`](../gases.md#fuel-air-mixtures) builds a fuel-air mixture at a given equivalence ratio, and [`pt.HumidAir()`](../gases.md#humid-air) builds moist air, which [`pt.convert_gas_to_composition_string()`](../gases.md#gas-to-composition) turns into the oxidizer string for `pt.FuelAir()`.
- **CEA example 3:** the script builds its own ideal-gas `Solution` from the NASA species files that Cantera ships, and computes the reactant enthalpy from the NASA liquid fuels.
- **Equilibrium:** `gas.adiabatic_flame_temperature()` equilibrates a copy of the gas at constant enthalpy and pressure and returns the copy's temperature. `gas.equilibrate("HP")` changes the gas itself.

## The constant enthalpy and pressure problem

The burned gas of an adiabatic flame at constant pressure has the enthalpy of the unburned reactants. Each reactant \(i\) enters at its own temperature \(T_i\) with mass fraction \(w_i\):

$$
h_\text{products}\left(T_\text{ad}, P\right) = h_\text{reactants} = \sum_i w_i \, h_i\left(T_i\right)
$$

The product composition at the adiabatic flame temperature \(T_\text{ad}\) and pressure \(P\) is the one that minimizes the Gibbs energy with the amount of each element held fixed. CEA solves the problem by Gibbs energy minimization, and Cantera's `gas.equilibrate("HP")` solves the same problem for a gas at a set enthalpy and pressure.

## Thermodynamic data and product species

Cantera ships the NASA Glenn thermodynamic database, the database CEA reads, as two species files: `nasa_gas.yaml` for gases and `nasa_condensed.yaml` for liquids and solids. The files hold species and no phase, so the script builds an ideal-gas phase from every gas species made of carbon, hydrogen, oxygen, nitrogen, and argon, 147 species in all:

```python
ELEMENTS = {"C", "H", "O", "N", "Ar"}
```

```python
def product_gas(names=None):
    """Ideal gas of the NASA gas species made of ELEMENTS, or of `names` only."""
    species = [
        s
        for s in pt.Species.list_from_file("nasa_gas.yaml")
        if set(s.composition) <= ELEMENTS and (names is None or s.name in names)
    ]
    return pt.Solution(thermo="ideal-gas", species=species, name="nasa-products")
```

CEA's air holds argon and a trace of carbon dioxide along with nitrogen and oxygen. The example's reactant listing gives the air's atoms per mole, which come to these mole fractions:

```python
AIR = "N2:0.78085, O2:0.209475, Ar:0.00937, CO2:0.00032"
```

## Reactant enthalpy

A gas phase cannot hold the liquid fuels, so the script adds up the reactant enthalpy from each reactant's own thermodynamic data. The air is a gas at 700 K, and each liquid fuel's molar enthalpy at 298.15 K comes from its NASA polynomial, `species.thermo.h(T)`, divided by its molecular weight:

```python
def reactants(gas):
    """Enthalpy [J/kg] and element amounts [kmol/kg] of air at T_AIR plus liquid fuels at T_FUEL."""
    w_air, w_fuel = O_TO_F / (1 + O_TO_F), 1 / (1 + O_TO_F)
    gas.TPX = T_AIR, pt.one_atm, AIR
    h = w_air * gas.enthalpy_mass
    elements = {
        e: w_air * gas.elemental_mass_fraction(e) / pt.Element(e).weight
        for e in ELEMENTS
    }

    liquids = {s.name: s for s in pt.Species.list_from_file("nasa_condensed.yaml")}
    for name, w in FUELS.items():
        fuel = liquids[name]
        W = sum(pt.Element(e).weight * n for e, n in fuel.composition.items())
        h += w_fuel * w * fuel.thermo.h(T_FUEL) / W
        for e, n in fuel.composition.items():
            elements[e] += w_fuel * w * n / W
    return h, elements
```

The sum comes to 317.83 kJ/kg, the value CEA prints. `reactants()` also counts the kilomoles of each element per kilogram of mixture, the only input the equilibrium step needs from the reactants: `gas.elemental_mass_fraction()` gives the air's share, and each fuel's formula gives the fuel's share.

## Flame temperature and products

`cea_example3()` gives the gas any composition with the right element amounts: all carbon as CO2, all hydrogen as H2O, all nitrogen as N2, and the leftover oxygen as O2. Pantera's `gas.set_state(P_bar=...)` sets the pressure in bar, `gas.HP` sets the mixture enthalpy, and `gas.equilibrate("HP")` changes the gas to the equilibrium products:

```python
def cea_example3(P_bar, gas=None):
    """Equilibrium products of CEA example 3 at P_bar, at constant enthalpy and pressure."""
    gas = product_gas() if gas is None else gas
    h0, el = reactants(gas)
    # Complete-combustion products: any composition with these element amounts works
    X = {
        "Ar": el["Ar"],
        "N2": el["N"] / 2,
        "H2O": el["H"] / 2,
        "CO2": el["C"],
        "O2": el["O"] / 2 - el["C"] - el["H"] / 4,
    }
    gas.set_state(P_bar=P_bar, X=X)
    gas.HP = h0, gas.P
    gas.equilibrate("HP")
    return gas
```

Before `gas.equilibrate("HP")`, the gas holds complete-combustion products at the reactant enthalpy, at 2457 K. After equilibrium at 100 bar, the gas is at 2419.53 K. `main()` reads the products at 1 bar mole fraction by mole fraction:

```python
    gas = cea_example3(1.0)
    print("Species  CEA X at 1 bar  Pantera X  Difference")
    for name, x_cea in CEA_X_1BAR.items():
        x = gas[name].X[0]
        print(f"{name:>7s}  {x_cea:14.4e}  {x:9.4e}  {(x - x_cea) / x_cea:+10.2%}")
```

## Dissociation

At flame temperatures, part of the CO2 and H2O splits into CO, H2, OH, O, and H. Splitting molecules takes energy, so dissociation lowers the flame temperature. The script measures that drop by running example 3 again with only the complete-combustion products N2, O2, Ar, CO2, and H2O:

```python
        complete = product_gas(["N2", "O2", "Ar", "CO2", "H2O"])
        T_complete = cea_example3(P_bar, complete).T
```

With complete-combustion products the flame reaches 2457.13 K at every pressure. With all 147 species the flame reaches 38 K less at 100 bar, 65 K less at 10 bar, and 117 K less at 1 bar. Dissociation makes more molecules than it uses, so a higher pressure holds it back, and the flame temperature rises with pressure.

## Equivalence-ratio sweep

`pt.FuelAir()` builds any fuel-air mixture at an equivalence ratio, here with the GRI 3.0 mechanism, `gri30.yaml`, at 298.15 K and 1 atm. The mechanism file supplies the species and their thermodynamic data; the equilibrium step uses no reactions:

```python
MECH = "gri30.yaml"
```

```python
def flame_temperature(fuel, phi, oxidizer="O2:0.21, N2:0.79"):
    gas = pt.FuelAir(fuel, phi=phi, mech=MECH, oxidizer=oxidizer)
    return gas.adiabatic_flame_temperature()
```

`main()` runs `flame_temperature()` at 31 equivalence ratios by default:

```python
    phis = np.linspace(0.5, 2.0, n_phi)
    sweep = {
        f: [flame_temperature(f, phi) for phi in phis] for f in ["CH4", "H2", "C3H8"]
    }
```

All three fuels reach their peak flame temperature at an equivalence ratio of 1.05, just rich of stoichiometric: 2231 K for methane, 2277 K for propane, and 2394 K for hydrogen.

## Humid air

`pt.HumidAir()` returns air with water vapor at a relative humidity. `pt.convert_gas_to_composition_string()` turns that air into a composition string, which `pt.FuelAir()` takes as its oxidizer:

```python
    for rh in [0.0, 0.5, 1.0]:
        air = pt.HumidAir(rel_humidity=rh, T=298.15, mech=MECH)
        oxidizer = pt.convert_gas_to_composition_string(air)
        print(
            f"{rh:4.0%} relative humidity: {flame_temperature('CH4', 1.0, oxidizer):.1f} K"
        )
```

The water vapor adds mass that the flame heat has to warm, so the stoichiometric methane flame temperature falls from 2224.2 K in dry air to 2202.8 K at 50% relative humidity and 2181.0 K at 100% relative humidity.

## Results

The full script below runs example 3 and the sweeps in about 14 s. The difference columns use CEA as the baseline, (Pantera - CEA) / CEA.

Flame temperatures for example 3:

| Pressure | CEA [K] | Pantera [K] | Difference |
|---:|---:|---:|---:|
| 100 bar | 2419.33 | 2419.53 | +0.008% |
| 10 bar | 2391.60 | 2391.65 | +0.002% |
| 1 bar | 2340.16 | 2340.02 | -0.006% |

Product mole fractions at 1 bar:

| Species | CEA | Pantera | Difference |
|:---|---:|---:|---:|
| N2 | 0.73142 | 0.73138 | -0.01% |
| CO2 | 0.10712 | 0.10705 | -0.06% |
| H2O | 0.099280 | 0.099254 | -0.03% |
| O2 | 0.029742 | 0.029772 | +0.10% |
| CO | 0.0092288 | 0.0092965 | +0.73% |
| NO | 0.0061768 | 0.0061764 | -0.01% |
| OH | 0.0051814 | 0.0051997 | +0.35% |
| H2 | 0.0014948 | 0.0015045 | +0.65% |

The flame temperatures agree within 0.01%, and every mole fraction agrees within 1%. The minor species CO, OH, and H2 differ the most, by 0.35% to 0.73%.

The script also saves the equivalence-ratio sweep to `adiabatic_flame_temperature.png`:

![Adiabatic flame temperature against equivalence ratio from 0.5 to 2.0 for methane, hydrogen, and propane in air at 298 K and 1 atm. Each curve peaks at an equivalence ratio of 1.05: methane at 2231 K, propane at 2277 K, and hydrogen at 2394 K. Hydrogen stays hottest across the range.](img/adiabatic-flame-temperature.png)

**Figure 2.** Adiabatic flame temperature against equivalence ratio for methane, hydrogen, and propane in air at 298 K and 1 atm.

## Limits

- The product phase holds gases only. CEA also considered solid carbon, `C(gr)`, as a product of example 3 and found none at these lean conditions; a rich mixture that forms soot needs a condensed phase added to the equilibrium calculation.
- Cantera's NASA files are a later release of the database than the 1996 manual used, so some species data differ slightly. Liquid n-octane's enthalpy at 298.15 K, for example, is -250,293 kJ/kmol in Cantera's file and -250,260 kJ/kmol in the CEA listing.
- The sweeps use GRI 3.0's thermodynamic data, so the sweep temperatures match reactor runs on GRI 3.0, such as the 2224 K starting state in the [Stirred Reactor Blowout Curve](stirred-reactor-blowout.md) tutorial. GRI 3.0 has no liquid species and no toluene or octane, so example 3 uses the NASA files.

## Full script

The script lives at `docs/tutorials/adiabatic_flame_temperature.py` in the Pantera repository. Run `python adiabatic_flame_temperature.py` to print the comparison and the sweep tables and save the plot.

```python
--8<-- "docs/tutorials/adiabatic_flame_temperature.py"
```
