"""
Adiabatic flame temperature and equilibrium products: CEA example 3
(a toluene and n-octane blend burned in 700 K air at 100, 10, and 1 bar),
then fuel-air sweeps with GRI 3.0.
"""

import numpy as np

import pantera as pt

# CEA example 3: McBride and Gordon 1996, NASA RP-1311 Part II, section 7.2.1
ELEMENTS = {"C", "H", "O", "N", "Ar"}
# CEA's Air, as mole fractions
AIR = "N2:0.78085, O2:0.209475, Ar:0.00937, CO2:0.00032"
# Air temperature [K]
T_AIR = 700.0
# Liquid fuels, as mass fractions of the fuel
FUELS = {"C7H8(L)": 0.4, "C8H18(L),n-octa": 0.6}
# Fuel temperature [K]
T_FUEL = 298.15
# Oxidant-to-fuel mass ratio
O_TO_F = 17.0
# CEA flame temperature [K] at each pressure [bar]
CEA_T = {100.0: 2419.33, 10.0: 2391.60, 1.0: 2340.16}
CEA_X_1BAR = {
    "N2": 0.73142,
    "CO2": 0.10712,
    "H2O": 0.099280,
    "O2": 0.029742,
    "CO": 0.0092288,
    "NO": 0.0061768,
    "OH": 0.0051814,
    "H2": 0.0014948,
}

MECH = "gri30.yaml"


def product_gas(names=None):
    """Ideal gas of the NASA gas species made of ELEMENTS, or of `names` only."""
    species = [
        s
        for s in pt.Species.list_from_file("nasa_gas.yaml")
        if set(s.composition) <= ELEMENTS and (names is None or s.name in names)
    ]
    return pt.Solution(thermo="ideal-gas", species=species, name="nasa-products")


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


def flame_temperature(fuel, phi, oxidizer="O2:0.21, N2:0.79"):
    gas = pt.FuelAir(fuel, phi=phi, mech=MECH, oxidizer=oxidizer)
    return gas.adiabatic_flame_temperature()


def plot(phis, sweep, filename):
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(7, 4.5))
    for (fuel, temps), color in zip(sweep.items(), ["#257de0", "#f47230", "#00b894"]):
        ax.plot(phis, temps, color=color, lw=2, marker="o", ms=3, label=fuel)
        ax.annotate(
            fuel,
            (phis[-1], temps[-1]),
            xytext=(6, 0),
            textcoords="offset points",
            va="center",
        )
    ax.axvline(1.0, color="gray", ls="--", lw=1)
    ax.set(
        xlabel="Equivalence ratio",
        ylabel="Adiabatic flame temperature [K]",
        title="Fuel-air at 298 K and 1 atm, GRI 3.0",
    )
    ax.grid(color="0.9")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, loc="lower center", ncol=3)
    fig.tight_layout()
    fig.savefig(filename, dpi=150)


def main(n_phi=31, plot_file=None):
    print("CEA example 3, difference = (Pantera - CEA) / CEA")
    print("P [bar]   CEA [K]  Pantera [K]  Difference  Complete combustion [K]")
    for P_bar, T_cea in CEA_T.items():
        T = cea_example3(P_bar).T
        complete = product_gas(["N2", "O2", "Ar", "CO2", "H2O"])
        T_complete = cea_example3(P_bar, complete).T
        diff = (T - T_cea) / T_cea
        print(
            f"{P_bar:7.0f}  {T_cea:8.2f}  {T:11.2f}  {diff:+10.3%}  {T_complete:23.2f}"
        )

    gas = cea_example3(1.0)
    print("Species  CEA X at 1 bar  Pantera X  Difference")
    for name, x_cea in CEA_X_1BAR.items():
        x = gas[name].X[0]
        print(f"{name:>7s}  {x_cea:14.4e}  {x:9.4e}  {(x - x_cea) / x_cea:+10.2%}")

    phis = np.linspace(0.5, 2.0, n_phi)
    sweep = {
        f: [flame_temperature(f, phi) for phi in phis] for f in ["CH4", "H2", "C3H8"]
    }
    print("Flame temperature [K] against equivalence ratio, 298.15 K, 1 atm")
    for i, phi in enumerate(phis):
        print(f"{phi:4.2f}", *(f"{f} {T[i]:.1f}" for f, T in sweep.items()))

    print("Stoichiometric methane in humid air at 298.15 K")
    for rh in [0.0, 0.5, 1.0]:
        air = pt.HumidAir(rel_humidity=rh, T=298.15, mech=MECH)
        oxidizer = pt.convert_gas_to_composition_string(air)
        print(
            f"{rh:4.0%} relative humidity: {flame_temperature('CH4', 1.0, oxidizer):.1f} K"
        )

    if plot_file:
        plot(phis, sweep, plot_file)


if __name__ == "__main__":
    main(plot_file="adiabatic_flame_temperature.png")
