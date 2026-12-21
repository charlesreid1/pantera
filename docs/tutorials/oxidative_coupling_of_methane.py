"""
Oxidative coupling of methane over La2O3/CaO: the 10-step Hougen-Watson and
power-law kinetics of Stansch et al. (1997) as Cantera reactions with custom
Python rates, in a non-isothermal packed bed cooled by its sand bath, against
the paper's Fig. 2.
"""

import cantera as ct
import numpy as np

import pantera as pt

R = 8.314  # J/mol/K
P = 1.0e5  # Pa, assumed; the paper's runs span 100-130 kPa
FEED = {"CH4": 0.70, "O2": 0.10, "N2": 0.20}
V_MOLAR_STP = 0.022414  # m^3/mol at 273.15 K and 1 atm

# Reactor, the paper's Section 2: 6 mm quartz tube in a fluidized sand bath, catalyst particles
# of density 3600 kg/m^3 diluted 1:1 to 1:6 with quartz particles of the same size
TUBE_DIAMETER = 0.006  # m
RHO_PARTICLE = 3600.0  # kg/m^3
# Assumed: bed voidage, quartz volumes per catalyst volume, feed flow, and bed-to-bath heat transfer coefficient
VOIDAGE = 0.4
DILUTION = 3.0
V_STP = 1.0e-5  # m^3/s, inside the paper's 4e-6 to 13e-6
U_WALL = 1000.0  # W/m^2/K

CATALYST_PER_BED = (1 - VOIDAGE) * RHO_PARTICLE / (1 + DILUTION)  # kg catalyst per m^3 of bed
GAS_PER_CATALYST = VOIDAGE / CATALYST_PER_BED  # m^3 gas per kg catalyst
WALL_PER_CATALYST = 4.0 / TUBE_DIAMETER / CATALYST_PER_BED  # m^2 tube wall per kg catalyst

# Table 3 of the paper. Catalytic steps: equation, carbon reactant, k0 [mol g^-1 s^-1 Pa^-(m+n)],
# Ea [kJ/mol], m, n, K_CO2 [1/Pa], dH_CO2 [kJ/mol]
CATALYTIC = {
    1: ("CH4 + 2 O2 => CO2 + 2 H2O", "CH4", 0.20e-5, 48, 0.24, 0.76, 0.25e-12, -175),
    2: ("2 CH4 + 0.5 O2 => C2H6 + H2O", "CH4", 23.2, 182, 1.0, 0.40, 0.83e-13, -186),
    3: ("CH4 + O2 => CO + H2O + H2", "CH4", 0.52e-6, 68, 0.57, 0.85, 0.36e-13, -187),
    4: ("CO + 0.5 O2 => CO2", "CO", 0.11e-3, 104, 1.0, 0.55, 0.40e-12, -168),
    5: ("C2H6 + 0.5 O2 => C2H4 + H2O", "C2H6", 0.17, 157, 0.95, 0.37, 0.45e-12, -166),
    6: ("C2H4 + 2 O2 => 2 CO + 2 H2O", "C2H4", 0.06, 166, 1.0, 0.96, 0.16e-12, -211),
}
K_O2, DH_O2 = 0.23e-11, -124  # 1/Pa, kJ/mol, step 2 only
# Power-law steps: equation, k0, Ea [kJ/mol], orders
POWER_LAW = {
    7: ("C2H6 => C2H4 + H2", 1.2e7, 226, {"C2H6": 1.0}),  # mol s^-1 m^-3 Pa^-1, per gas volume
    8: ("C2H4 + 2 H2O => 2 CO + 4 H2", 9.3e3, 300, {"C2H4": 0.97, "H2O": 0.0}),
    9: ("CO + H2O => CO2 + H2", 0.19e-3, 173, {"CO": 1.0, "H2O": 1.0}),
    10: ("CO2 + H2 => CO + H2O", 0.26e-1, 220, {"CO2": 1.0, "H2": 1.0}),
}
SPECIES = ["CH4", "O2", "CO2", "H2O", "C2H6", "C2H4", "CO", "H2", "N2"]

# Fig. 2 readings at the hot-spot temperatures [K]: contact time m_cat/V_STP [kg s/m^3] against percent,
# conversions of CH4 and O2 and carbon yields of C2H6, C2H4+, CO2, and CO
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
    """Stansch eqs. 12 and 13, in kmol per kg of catalyst per second."""

    __slots__ = ("step",)

    def set_parameters(self, node, units):
        self.step = node["step"]

    def get_parameters(self, node):
        node["step"] = self.step

    def eval(self, data):
        _, carbon, k0, Ea, m, n, K, dH = CATALYTIC[self.step]
        T, p = data.T, data.p
        k = k0 * np.exp(-Ea * 1e3 / (R * T))  # mol/g/s is the same number as kmol/kg/s
        co2 = K * np.exp(-dH * 1e3 / (R * T)) * p["CO2"]
        if self.step == 2:
            o2 = (K_O2 * np.exp(-DH_O2 * 1e3 / (R * T)) * p["O2"]) ** n
            return k * o2 * p["CH4"] / (1 + o2 + co2) ** 2
        return k * p[carbon] ** m * p["O2"] ** n / (1 + co2) ** 2


@ct.extension(name="stansch-power-law", data=PartialPressures)
class PowerLawRate(ct.ExtensibleRate):
    """Stansch eqs. 14-17, in kmol per kg of catalyst per second."""

    __slots__ = ("step",)

    def set_parameters(self, node, units):
        self.step = node["step"]

    def get_parameters(self, node):
        node["step"] = self.step

    def eval(self, data):
        _, k0, Ea, orders = POWER_LAW[self.step]
        r = k0 * np.exp(-Ea * 1e3 / (R * data.T))
        for s, order in orders.items():
            r *= data.p[s] ** order
        if self.step == 7:
            r *= GAS_PER_CATALYST / 1000  # mol per m^3 of gas -> kmol per kg of catalyst
        return r


def mechanism():
    """
    The 10-step mechanism as a Cantera Solution with thermo from GRI-Mech 3.0. Every
    reaction has order zero in every species, so the custom rate is the whole rate of
    progress, and every rate is per kg of catalyst: gas.net_production_rates gives
    dF_k/dW in kmol per kg of catalyst per second.
    """
    gri = ct.Solution("gri30.yaml")
    reactions = []
    for step, (equation, *_) in CATALYTIC.items():
        rate = ct.ReactionRate.from_dict(dict(type="stansch-hougen-watson", step=step))
        reactions.append(ct.Reaction(equation=equation, rate=rate))
    for step, (equation, *_) in POWER_LAW.items():
        rate = ct.ReactionRate.from_dict(dict(type="stansch-power-law", step=step))
        reactions.append(ct.Reaction(equation=equation, rate=rate))
    for rxn in reactions:
        rxn.orders = {s: 0.0 for s in rxn.reactants}
    return pt.Solution(thermo="ideal-gas", kinetics="gas", species=[gri.species(s) for s in SPECIES],
                       reactions=reactions, name="stansch")


def bed_derivatives(gas, F, T, T_bath, U):
    """
    dF/dW [kmol/kg/s per species] and dT/dW [K/kg] for a steady packed bed, marched in catalyst mass W.
    Species: dF_k/dW = sum_j nu_kj r_j. Energy: sum_k F_k cp_k dT/dW = -sum_k h_k dF_k/dW + U a (T_bath - T).
    U=None holds the bed at T_bath.
    """
    F = np.maximum(F, 0.0)
    gas.TPX = T, P, F / F.sum()
    dF = gas.net_production_rates
    if U is None:
        return dF, 0.0
    cp_flow = np.dot(F, gas.partial_molar_cp)  # W/K
    heat = -np.dot(gas.partial_molar_enthalpies, dF) + U * WALL_PER_CATALYST * (T_bath - T)  # W/kg
    return dF, heat / cp_flow


def packed_bed(gas, T_bath, tau, U=U_WALL, rtol=1e-6):
    """
    Integrate the bed from inlet to outlet with an adaptive Runge-Kutta (Dormand-Prince 5(4)) method.
    The bed holds tau * V_STP kg of catalyst. Return W [kg], molar flows F [kmol/s], and T [K] along the bed.
    """
    F0 = V_STP / V_MOLAR_STP / 1000 * np.array([FEED.get(s, 0.0) for s in SPECIES])
    W_end = tau * V_STP
    y = np.append(F0, T_bath)
    scale = np.append(np.full(len(SPECIES), F0.sum() * 1e-6), 1e-2)

    def f(y):
        dF, dT = bed_derivatives(gas, y[:-1], y[-1], T_bath, U)
        return np.append(dF, dT)

    c = [0, 1 / 5, 3 / 10, 4 / 5, 8 / 9, 1, 1]
    a = [[], [1 / 5], [3 / 40, 9 / 40], [44 / 45, -56 / 15, 32 / 9],
         [19372 / 6561, -25360 / 2187, 64448 / 6561, -212 / 729],
         [9017 / 3168, -355 / 33, 46732 / 5247, 49 / 176, -5103 / 18656],
         [35 / 384, 0, 500 / 1113, 125 / 192, -2187 / 6784, 11 / 84]]
    b5 = np.array([35 / 384, 0, 500 / 1113, 125 / 192, -2187 / 6784, 11 / 84, 0])
    b4 = np.array([5179 / 57600, 0, 7571 / 16695, 393 / 640, -92097 / 339200, 187 / 2100, 1 / 40])
    W, h = 0.0, W_end * 1e-4
    out_W, out_y = [0.0], [y.copy()]
    k = [f(y)]
    while W < W_end:
        h = min(h, W_end - W)
        k = k[:1]
        for i in range(1, 7):
            k.append(f(y + h * sum(aij * kj for aij, kj in zip(a[i], k))))
        y5 = y + h * np.dot(b5, k)
        err = np.max(np.abs(h * np.dot(b5 - b4, k)) / (scale + rtol * np.abs(y5)))
        if err <= 1.0:
            W, y = W + h, y5
            out_W.append(W)
            out_y.append(y.copy())
            k = [k[-1]]  # first-same-as-last
        else:
            k = k[:1]
        h *= min(5.0, max(0.2, 0.9 * max(err, 1e-10) ** -0.2))
    out_y = np.array(out_y)
    return np.array(out_W), out_y[:, :-1], out_y[:, -1]


def bath_for_hot_spot(gas, T_hot, tau, U=U_WALL):
    """Sand bath temperature [K] that puts the bed's hottest point at T_hot, by secant iteration."""
    T0, T1 = T_hot - 20.0, T_hot - 5.0
    g0 = packed_bed(gas, T0, tau, U)[2].max() - T_hot
    for _ in range(20):
        g1 = packed_bed(gas, T1, tau, U)[2].max() - T_hot
        if abs(g1) < 0.2:
            return T1
        T0, T1, g0 = T1, T1 - g1 * (T1 - T0) / (g1 - g0), g1
    return T1


def performance(F):
    """Conversions and carbon yields [%] at the bed outlet."""
    i = {s: SPECIES.index(s) for s in SPECIES}
    F0, F1 = F[0], F[-1]
    CH4 = F0[i["CH4"]]
    return {
        "X_CH4": 100 * (1 - F1[i["CH4"]] / CH4),
        "X_O2": 100 * (1 - F1[i["O2"]] / F0[i["O2"]]),
        "C2H6": 100 * 2 * F1[i["C2H6"]] / CH4,
        "C2H4": 100 * 2 * F1[i["C2H4"]] / CH4,
        "CO2": 100 * F1[i["CO2"]] / CH4,
        "CO": 100 * F1[i["CO"]] / CH4,
    }


def fig2_runs(gas, T_hot, U=U_WALL, taus=TAU):
    """One bed per contact time, each with its bath set to give the hot-spot temperature T_hot."""
    runs = []
    for tau in taus:
        T_bath = T_hot if U is None else bath_for_hot_spot(gas, T_hot, tau, U)
        W, F, T = packed_bed(gas, T_bath, tau, U)
        runs.append(dict(tau=tau, T_bath=T_bath, W=W, T=T, perf=performance(F)))
    return runs


def deviation(runs, paper):
    """Mean |model - paper| over the Fig. 2 readings, in percentage points."""
    d = [abs(run["perf"][key] - p) for key in paper for run, p in zip(runs, paper[key]) if p is not None]
    return float(np.mean(d))


def plot(models, filename):
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 3, figsize=(15, 8.5))
    colors = {1103.15: "#d62728", 973.15: "#257de0"}
    names = {1103.15: "830 C", 973.15: "700 C"}
    bed, iso = models["packed bed"], models["isothermal"]
    tau = lambda runs: [r["tau"] for r in runs]

    # Top row: the packed bed against the paper's Fig. 2
    top = [(axes[0, 0], ("X_CH4", "X_O2"), "Conversion [%]", 0.72), (axes[0, 1], ("C2H6", "C2H4"), "C2 yield [%]", 0.62),
           (axes[0, 2], ("CO2", "CO"), "COx yield [%]", 0.70)]
    for ax, keys, ylabel, legend_y in top:
        for T_hot, color in colors.items():
            for key, marker, ls in zip(keys, ("o", "s"), ("-", "--")):
                ax.plot(tau(bed[T_hot]), [r["perf"][key] for r in bed[T_hot]], color=color, ls=ls, lw=2)
                pts = [(t, v) for t, v in zip(TAU, FIGURE_2[T_hot][key]) if v is not None]
                ax.plot(*zip(*pts), ls="none", marker=marker, mfc="none", mec=color, ms=7)
        for key, marker, ls in zip(keys, ("o", "s"), ("-", "--")):
            ax.plot([], [], color="0.3", ls=ls, marker=marker, mfc="none", label=key.replace("_", " "))
        ax.set(xlabel="m_cat / V_STP [kg s/m^3]", ylabel=ylabel, xlim=(0, 52), title=f"Packed bed: {ylabel[:-4]}")
        ax.legend(frameon=False, fontsize=9, loc="center right", bbox_to_anchor=(1.0, legend_y))

    # Bottom left and middle: packed bed against isothermal bed
    for ax, key, ylabel, where in [(axes[1, 0], "X_O2", "O2 conversion [%]", dict(loc="lower right")),
                                   (axes[1, 1], "C2", "C2 yield [%]", dict(loc="center right", bbox_to_anchor=(1.0, 0.5)))]:
        value = (lambda r: r["perf"]["C2H6"] + r["perf"]["C2H4"]) if key == "C2" else (lambda r: r["perf"][key])
        for T_hot, color in colors.items():
            ax.plot(tau(bed[T_hot]), [value(r) for r in bed[T_hot]], color=color, ls="-", lw=2,
                    label=f"packed bed, {names[T_hot]}")
            ax.plot(tau(iso[T_hot]), [value(r) for r in iso[T_hot]], color=color, ls=":", lw=2,
                    label=f"isothermal, {names[T_hot]}")
            paper = FIGURE_2[T_hot]
            measured = ([a + (b or 0.0) for a, b in zip(paper["C2H6"], paper["C2H4"])] if key == "C2"
                        else paper[key])
            pts = [(t, v) for t, v in zip(TAU, measured) if v is not None]
            ax.plot(*zip(*pts), ls="none", marker="o", mfc="none", mec=color, ms=7)
        ax.plot([], [], ls="none", marker="o", mfc="none", mec="0.3", label="paper, Fig. 2")
        ax.set(xlabel="m_cat / V_STP [kg s/m^3]", ylabel=ylabel, xlim=(0, 52),
               title=f"Packed bed against isothermal bed: {ylabel[:-4]}")
        ax.legend(frameon=False, fontsize=7, **where)

    # Bottom right: temperature along the shortest and longest beds
    ax = axes[1, 2]
    for T_hot, color in colors.items():
        for run in bed[T_hot]:
            if run["tau"] in (3.5, 50):
                ax.plot(run["W"] / run["W"][-1], run["T"] - 273.15, color=color, lw=2,
                        ls="-" if run["tau"] == 50 else "--",
                        label=f"hot spot {names[T_hot]}, tau = {run['tau']}")
    ax.set(xlabel="Position along the bed [fraction of catalyst mass]", ylabel="Bed temperature [C]",
           title="Packed bed: temperature along the bed")
    ax.legend(frameon=False, fontsize=8)
    for ax in axes.flat:
        ax.grid(color="0.9")
        ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle("CH4/O2/N2 = 70/10/20 over La2O3/CaO: Pantera (lines) against Stansch et al. Fig. 2 (symbols), "
                 "red 830 C, blue 700 C")
    fig.tight_layout()
    fig.savefig(filename, dpi=150)


def main(plot_file=None):
    gas = mechanism()
    print(f"Bed: {CATALYST_PER_BED:.0f} kg catalyst per m^3, {GAS_PER_CATALYST * 1e3:.2f} L gas and "
          f"{WALL_PER_CATALYST:.2f} m^2 wall per kg catalyst")
    models = {"isothermal": {}, "packed bed": {}}
    for T_hot in FIGURE_2:
        models["isothermal"][T_hot] = fig2_runs(gas, T_hot, U=None)
        models["packed bed"][T_hot] = fig2_runs(gas, T_hot)
    for name, by_T in models.items():
        dev = np.mean([deviation(by_T[T], FIGURE_2[T]) for T in FIGURE_2])
        print(f"{name}: mean deviation from Fig. 2 {dev:.2f} percentage points")
    for T_hot in FIGURE_2:
        print(f"Hot spot {T_hot - 273.15:.0f} C, packed bed against Fig. 2 (model/paper)")
        runs = models["packed bed"][T_hot]
        print("  tau       " + " ".join(f"{r['tau']:>11.1f}" for r in runs))
        print("  bath [C]  " + " ".join(f"{r['T_bath'] - 273.15:>11.1f}" for r in runs))
        for key, paper in FIGURE_2[T_hot].items():
            cells = [f"{r['perf'][key]:5.2f}/{p:5.2f}" if p is not None else f"{r['perf'][key]:5.2f}/  -  "
                     for r, p in zip(runs, paper)]
            print(f"  {key:8s}  " + " ".join(cells))
    if plot_file:
        plot(models, plot_file)
    return models


if __name__ == "__main__":
    main(plot_file="oxidative_coupling_of_methane.png")
