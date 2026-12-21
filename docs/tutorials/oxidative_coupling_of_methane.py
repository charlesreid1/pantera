"""
Oxidative coupling of methane over La2O3/CaO: the 10-step Hougen-Watson and
power-law kinetics of Stansch et al. (1997) as Cantera reactions with custom
Python rates, in an isothermal plug flow reactor, against the paper's Fig. 2.
"""

import cantera as ct
import numpy as np

import pantera as pt

R = 8.314  # J/mol/K
P = 1.0e5  # Pa, assumed; the paper's runs span 100-130 kPa
FEED = "CH4:0.70, O2:0.10, N2:0.20"
V_MOLAR_STP = 0.022414  # m^3/mol at 273.15 K and 1 atm
# Gas volume per kg of catalyst in the diluted bed, assumed: voidage 0.4, one volume of quartz per volume of catalyst
EPS, DILUTION, RHO_PARTICLE = 0.4, 1.0, 3600.0
GAS_PER_CATALYST = EPS * (1 + DILUTION) / ((1 - EPS) * RHO_PARTICLE)  # m^3/kg

# Table 3 of the paper. Catalytic steps: k0 [mol g^-1 s^-1 Pa^-(m+n)], Ea [kJ/mol], m, n,
# K_CO2 [1/Pa], dH_CO2 [kJ/mol]
CATALYTIC = {
    1: ("CH4 + 2 O2 => CO2 + 2 H2O", "CH4", 0.20e-5, 48, 0.24, 0.76, 0.25e-12, -175),
    2: ("2 CH4 + 0.5 O2 => C2H6 + H2O", "CH4", 23.2, 182, 1.0, 0.40, 0.83e-13, -186),
    3: ("CH4 + O2 => CO + H2O + H2", "CH4", 0.52e-6, 68, 0.57, 0.85, 0.36e-13, -187),
    4: ("CO + 0.5 O2 => CO2", "CO", 0.11e-3, 104, 1.0, 0.55, 0.40e-12, -168),
    5: ("C2H6 + 0.5 O2 => C2H4 + H2O", "C2H6", 0.17, 157, 0.95, 0.37, 0.45e-12, -166),
    6: ("C2H4 + 2 O2 => 2 CO + 2 H2O", "C2H4", 0.06, 166, 1.0, 0.96, 0.16e-12, -211),
}
K_O2, DH_O2 = 0.23e-11, -124  # 1/Pa, kJ/mol, step 2 only
# Power-law steps: k0, Ea [kJ/mol], and the orders of two species
POWER_LAW = {
    7: ("C2H6 => C2H4 + H2", 1.2e7, 226, {"C2H6": 1.0}),  # mol s^-1 m^-3 Pa^-1, per gas volume
    8: ("C2H4 + 2 H2O => 2 CO + 4 H2", 9.3e3, 300, {"C2H4": 0.97, "H2O": 0.0}),
    9: ("CO + H2O => CO2 + H2", 0.19e-3, 173, {"CO": 1.0, "H2O": 1.0}),
    10: ("CO2 + H2 => CO + H2O", 0.26e-1, 220, {"CO2": 1.0, "H2": 1.0}),
}
SPECIES = ["CH4", "O2", "CO2", "H2O", "C2H6", "C2H4", "CO", "H2", "N2"]

# Fig. 2 readings, contact time m_cat/V_STP [kg s/m^3] against percent: conversions of CH4 and O2,
# and carbon yields of C2H6, C2H4+, CO2, and CO
TAU = [1.5, 3.5, 7.5, 15, 25, 50]
FIGURE_2 = {
    1103.15: {"X_CH4": [9.0, 14.3, 16.5, 18.3, 19.0, 18.7], "X_O2": [None, 67.7, 79.8, 89.5, 94.6, 96.3],
              "C2H6": [4.54, 6.51, 6.89, 7.13, 7.13, 6.59], "C2H4": [1.61, 3.46, 4.14, 5.21, 5.67, 5.85],
              "CO2": [1.4, 2.50, 3.40, 3.90, 4.27, 4.72], "CO": [1.38, 1.80, 1.96, 1.89, 1.88, 1.43]},
    973.15: {"X_CH4": [None, 4.2, 5.1, 6.1, 6.7, 7.7], "X_O2": [14.9, 27.5, 36.5, 43.4, 47.3, 53.1],
             "C2H6": [0.71, 1.32, 1.36, 1.69, 1.85, 2.10], "C2H4": [None, None, None, 0.17, 0.23, 0.28],
             "CO2": [0.55, 1.16, 1.79, 2.17, 2.40, 2.75], "CO": [0.8, 1.47, 1.77, 1.95, 2.05, 2.10]},
}


class PartialPressures(ct.ExtensibleRateData):
    """Temperature and partial pressures [Pa], refreshed whenever the gas state changes."""

    __slots__ = ("T", "p")

    def __init__(self):
        self.T = None

    def update(self, gas):
        self.T = gas.T
        self.p = dict(zip(gas.species_names, gas.P * np.maximum(gas.X, 0.0)))
        return True


@ct.extension(name="stansch-hougen-watson", data=PartialPressures)
class HougenWatsonRate(ct.ExtensibleRate):
    """Stansch eqs. 12 and 13: rate per gram of catalyst, times catalyst per gas volume."""

    __slots__ = ("step", "loading", "exponent")

    def set_parameters(self, node, units):
        self.step, self.loading, self.exponent = node["step"], node["loading"], node["exponent"]

    def get_parameters(self, node):
        node["step"], node["loading"], node["exponent"] = self.step, self.loading, self.exponent

    def eval(self, data):
        _, carbon, k0, Ea, m, n, K, dH = CATALYTIC[self.step]
        T, p = data.T, data.p
        k = k0 * np.exp(-Ea * 1e3 / (R * T))
        co2 = K * np.exp(-dH * 1e3 / (R * T)) * p["CO2"]
        if self.step == 2:
            o2 = (K_O2 * np.exp(-DH_O2 * 1e3 / (R * T)) * p["O2"]) ** n
            r = k * o2 * p["CH4"] / (1 + o2 + co2) ** 2
        else:
            r = k * p[carbon] ** m * p["O2"] ** n / (1 + co2) ** self.exponent
        return r * self.loading  # kmol/m^3/s


@ct.extension(name="stansch-power-law", data=PartialPressures)
class PowerLawRate(ct.ExtensibleRate):
    """Stansch eqs. 14-17: power law in partial pressures."""

    __slots__ = ("step", "loading")

    def set_parameters(self, node, units):
        self.step, self.loading = node["step"], node["loading"]

    def get_parameters(self, node):
        node["step"], node["loading"] = self.step, self.loading

    def eval(self, data):
        _, k0, Ea, orders = POWER_LAW[self.step]
        r = k0 * np.exp(-Ea * 1e3 / (R * data.T))
        for s, order in orders.items():
            r *= data.p[s] ** order
        return r * self.loading


def mechanism(exponent=2.0):
    """
    The 10-step mechanism as a Cantera Solution with thermo from GRI-Mech 3.0. Every
    reaction has order zero in every species, so the custom rate is the whole rate
    of progress [kmol/m^3/s]. exponent is the power on eq. 13's denominator.
    """
    gri = ct.Solution("gri30.yaml")
    g_per_m3 = 1000.0 / GAS_PER_CATALYST  # g of catalyst per m^3 of gas
    reactions = []
    for step, (equation, *_) in CATALYTIC.items():
        rate = ct.ReactionRate.from_dict(dict(
            type="stansch-hougen-watson", step=step, exponent=exponent, loading=g_per_m3 / 1000))
        reactions.append(ct.Reaction(equation=equation, rate=rate))
    for step, (equation, *_) in POWER_LAW.items():
        loading = 1.0 / 1000 if step == 7 else g_per_m3 / 1000  # mol -> kmol; step 7 is per gas volume
        rate = ct.ReactionRate.from_dict(dict(type="stansch-power-law", step=step, loading=loading))
        reactions.append(ct.Reaction(equation=equation, rate=rate))
    for rxn in reactions:
        rxn.orders = {s: 0.0 for s in rxn.reactants}
    return pt.Solution(thermo="ideal-gas", kinetics="gas", species=[gri.species(s) for s in SPECIES],
                       reactions=reactions, name="stansch")


def plug_flow(gas, T, tau_max=50.0):
    """
    Isothermal plug flow, followed as one parcel of gas in a constant-pressure reactor.
    Return the contact time m_cat/V_STP [kg s/m^3] and the moles of each species per
    mole of feed at each step.
    """
    gas.TPX = T, P, FEED
    reactor = ct.IdealGasConstPressureReactor(gas, energy="off")
    net = pt.PanteraReactorNet([reactor])
    n0 = reactor.mass / gas.mean_molecular_weight  # kmol
    V_stp = n0 * 1000 * V_MOLAR_STP
    taus, moles = [0.0], [gas.X.copy()]
    state = {"tau": 0.0, "t": 0.0, "V": reactor.volume}

    def record(r):
        # catalyst seen by the parcel: (kg catalyst per m^3 gas) * integral of V dt, over the parcel's STP volume
        state["tau"] += (r.volume + state["V"]) / 2 * (net.time - state["t"]) / GAS_PER_CATALYST / V_stp
        state["t"], state["V"] = net.time, r.volume
        taus.append(state["tau"])
        moles.append(gas.X * (r.mass / gas.mean_molecular_weight) / n0)
        return state["tau"] >= tau_max

    net.advance_until(record, 100.0)
    return np.array(taus), np.array(moles)


def performance(gas, taus, moles, at=TAU):
    """Conversions and carbon yields [%] at the contact times `at`."""
    i = {s: gas.species_index(s) for s in SPECIES}
    n = lambda s: np.interp(at, taus, moles[:, i[s]])
    CH4_0, O2_0 = moles[0, i["CH4"]], moles[0, i["O2"]]
    return {
        "X_CH4": 100 * (1 - n("CH4") / CH4_0),
        "X_O2": 100 * (1 - n("O2") / O2_0),
        "C2H6": 100 * 2 * n("C2H6") / CH4_0,
        "C2H4": 100 * 2 * n("C2H4") / CH4_0,
        "CO2": 100 * n("CO2") / CH4_0,
        "CO": 100 * n("CO") / CH4_0,
    }


def deviation(model, paper):
    """Mean of |model - paper| over every Fig. 2 reading, in percentage points."""
    d = [abs(m - p) for key in paper for m, p in zip(model[key], paper[key]) if p is not None]
    return float(np.mean(d))


def plot(curves, filename):
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 3, figsize=(13, 4.2))
    panels = [("X_CH4", "X_O2", "Conversion [%]"), ("C2H6", "C2H4", "C2 yield [%]"), ("CO2", "CO", "COx yield [%]")]
    colors = {1103.15: "#d62728", 973.15: "#257de0"}
    for ax, (a, b, ylabel) in zip(axes, panels):
        for T, (tau, perf) in curves.items():
            for key, ls, marker in [(a, "-", "o"), (b, "--", "s")]:
                ax.plot(tau, perf[key], color=colors[T], ls=ls, lw=1.5)
                y = FIGURE_2[T][key]
                pts = [(t, v) for t, v in zip(TAU, y) if v is not None]
                ax.plot(*zip(*pts), ls="none", marker=marker, mfc="none", mec=colors[T], ms=6)
        ax.plot([], [], color="0.3", ls="-", label=a.replace("_", " "))
        ax.plot([], [], color="0.3", ls="--", label=b.replace("_", " "))
        ax.set(xlabel="m_cat / V_STP [kg s/m^3]", ylabel=ylabel, xlim=(0, 52))
        ax.grid(color="0.9")
        ax.spines[["top", "right"]].set_visible(False)
        ax.legend(frameon=False, fontsize=9, loc="center right")
    axes[0].plot([], [], color=colors[1103.15], label="830 C")
    axes[0].plot([], [], color=colors[973.15], label="700 C")
    axes[0].legend(frameon=False, fontsize=9, loc="center right")
    fig.suptitle("CH4/O2/N2 = 70/10/20 over La2O3/CaO: Pantera (lines) against Stansch et al. Fig. 2 (symbols)")
    fig.tight_layout()
    fig.savefig(filename, dpi=150)


def main(plot_file=None):
    curves = {}
    for exponent in (2.0, 1.0):
        gas = mechanism(exponent)
        print(f"Eq. 13 denominator exponent {exponent:.0f}")
        print(f"{'T [C]':>6s} {'quantity':>8s} " + " ".join(f"{t:>11.1f}" for t in TAU))
        total = []
        for T, paper in FIGURE_2.items():
            taus, moles = plug_flow(gas, T)
            model = performance(gas, taus, moles)
            total.append(deviation(model, paper))
            for key in paper:
                cells = [f"{m:5.2f}/{p:5.2f}" if p is not None else f"{m:5.2f}/  -  " for m, p in zip(model[key], paper[key])]
                print(f"{T - 273.15:6.0f} {key:>8s} " + " ".join(cells))
            if exponent == 2.0:
                fine = np.linspace(0.0, 50.0, 101)
                curves[T] = (fine, performance(gas, taus, moles, at=fine))
        print(f"Mean deviation from Fig. 2: {np.mean(total):.2f} percentage points")

    gas = mechanism()
    gas.TPX = 1103.15, P, "CH4:0.62, O2:0.05, C2H6:0.02, C2H4:0.01, CO:0.01, CO2:0.02, H2:0.01, H2O:0.06, N2:0.20"
    print("Rates of progress at 830 C [kmol/m^3/s] in a gas part way through the bed")
    for rxn, q in zip(gas.reactions(), gas.net_rates_of_progress):
        print(f"  {q:9.3e}  {rxn.equation}")

    if plot_file:
        plot(curves, plot_file)
    return curves


if __name__ == "__main__":
    main(plot_file="oxidative_coupling_of_methane.png")
