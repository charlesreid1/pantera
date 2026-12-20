"""
Hydrogen-air autoignition: ignition delay against temperature at 1, 10,
and 50 atm with detailed and skeletal chemistry (Sanchez and Williams 2014,
Fig. 3), the crossover temperature, and branching sensitivity.
"""

import numpy as np

import pantera as pt

# Mechanism file: species, thermo data, and reactions
MECH = "SanDiego.yaml"
# Hydrogen-oxygen species of the San Diego mechanism, plus the diluents
SPECIES = ["H2", "O2", "H2O", "H", "O", "OH", "HO2", "H2O2", "N2", "AR"]
# Skeletal mechanism of the paper's Table 2: 12 of the 21 detailed reactions
SKELETAL = [
    "H + O2 <=> O + OH",
    "H2 + O <=> H + OH",
    "H2 + OH <=> H + H2O",
    "H + O2 (+M) <=> HO2 (+M)",
    "H + HO2 <=> 2 OH",
    "H + HO2 <=> H2 + O2",
    "HO2 + OH (+M) <=> H2O + O2 (+M)",
    "H + OH + M <=> H2O + M",
    "2 H + M <=> H2 + M",
    "2 OH (+M) <=> H2O2 (+M)",
    "2 HO2 (+M) <=> H2O2 + O2 (+M)",
    "H + H2O2 <=> H2 + HO2",
]
BRANCHING = "H + O2 <=> O + OH"
TERMINATION = "H + O2 (+M) <=> HO2 (+M)"
PRESSURES_ATM = [1.0, 10.0, 50.0]
# Ignition times [s] read off the paper's Fig. 3, keyed by pressure [atm] and 1000/T [1/K]
FIGURE_3 = {
    1.0: {0.6: 8.78e-6, 0.8: 3.37e-5, 1.0: 2.30e-4, 1.1: 6.29e-2},
    10.0: {0.6: 8.69e-7, 0.8: 6.33e-6, 1.0: 6.42e-3},
    50.0: {0.6: 2.06e-7, 0.7: 1.33e-6, 1.0: 2.99e-3},
}


def mechanism(skeletal=False):
    """The detailed hydrogen mechanism, or its 12-reaction skeletal subset."""
    detailed = pt.subset_mechanism(MECH, SPECIES)
    if not skeletal:
        return detailed
    reactions = [r for r in detailed.reactions() if r.equation in SKELETAL]
    return pt.Solution(
        thermo=detailed.thermo_model,
        kinetics="gas",
        species=detailed.species(),
        reactions=reactions,
        name="skeletal",
    )


def set_mixture(gas, T, P_atm):
    gas.TP = T, P_atm * pt.one_atm
    gas.set_equivalence_ratio(1.0, "H2", "O2:0.21, N2:0.79")
    return gas


def ignition_delay(gas, T, P_atm):
    """Time of peak dT/dt [s] in a constant-pressure reactor."""
    reactor = pt.AutoignitionReactor(set_mixture(gas, T, P_atm))
    return reactor.autoignition_time(t_max=10.0)


def crossover_temperature(gas, P_atm):
    """Temperature [K] where 2 k_branching equals k_termination, the paper's Eq. (31)."""
    i_b = gas.reaction_equations().index(BRANCHING)
    i_t = gas.reaction_equations().index(TERMINATION)
    lo, hi = 700.0, 2000.0
    while hi - lo > 0.1:
        T = 0.5 * (lo + hi)
        k = set_mixture(gas, T, P_atm).forward_rate_constants
        lo, hi = (lo, T) if 2 * k[i_b] > k[i_t] else (T, hi)
    return 0.5 * (lo + hi)


def delay_sensitivity(gas, T, P_atm, factor=1.05, top=5):
    """d ln(delay) / d ln(k) for each reaction, the `top` largest in magnitude."""
    tau = ignition_delay(gas, T, P_atm)
    S = []
    for i in range(gas.n_reactions):
        gas.set_multiplier(factor, i)
        S.append(np.log(ignition_delay(gas, T, P_atm) / tau) / np.log(factor))
        gas.set_multiplier(1.0, i)
    order = np.argsort(-np.abs(S))[:top]
    return [(gas.reaction(int(i)).equation, S[i]) for i in order]


def plot(inv_T, delays, filename):
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(7, 5))
    colors = ["#257de0", "#f47230", "#00b894"]
    for P, color in zip(PRESSURES_ATM, colors):
        ax.plot(inv_T, delays[P, False], color=color, lw=2, label=f"{P:.0f} atm")
        ax.plot(inv_T, delays[P, True], color="0.15", lw=1, ls="--")
        x, y = zip(*FIGURE_3[P].items())
        ax.plot(x, y, ls="none", marker="o", ms=6, mfc="none", mec=color)
    ax.plot([], [], color="0.15", lw=1, ls="--", label="skeletal")
    ax.plot(
        [], [], ls="none", marker="o", mfc="none", mec="0.15", label="paper, Fig. 3"
    )
    ax.set_yscale("log")
    ax.set(
        xlabel="1000/T [1/K]",
        ylabel="Ignition delay [s]",
        title="Stoichiometric hydrogen-air, constant pressure",
    )
    ax.grid(color="0.9")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, loc="upper left")
    fig.tight_layout()
    fig.savefig(filename, dpi=150)


def main(n_points=71, plot_file=None):
    detailed, skeletal = mechanism(), mechanism(skeletal=True)
    print(
        f"Detailed: {detailed.n_reactions} reactions, skeletal: {skeletal.n_reactions}"
    )

    print(
        "Ignition delay against the paper's Fig. 3, difference = (Pantera - paper) / paper"
    )
    print("P [atm]  1000/T    T [K]  Paper [s]  Pantera [s]  Difference")
    for P, points in FIGURE_3.items():
        for x, tau_paper in points.items():
            tau = ignition_delay(detailed, 1000 / x, P)
            diff = (tau - tau_paper) / tau_paper
            print(
                f"{P:7.0f}  {x:6.2f}  {1000 / x:7.1f}  {tau_paper:9.2e}  {tau:11.2e}  {diff:+10.0%}"
            )

    print("Crossover temperature, 2 k_branching = k_termination")
    for P in [1.0, 10.0, 20.0, 50.0]:
        print(f"{P:5.0f} atm: {crossover_temperature(detailed, P):6.1f} K")

    print("Ignition-delay sensitivity at 1100 K, d ln(delay) / d ln(k)")
    for P in [1.0, 10.0]:
        print(f"{P:.0f} atm")
        for equation, s in delay_sensitivity(detailed, 1100.0, P):
            print(f"  {s:+6.2f}  {equation}")

    inv_T = np.linspace(0.5, 1.2, n_points)
    delays = {
        (P, skel): [ignition_delay(gas, 1000 / x, P) for x in inv_T]
        for P in PRESSURES_ATM
        for skel, gas in [(False, detailed), (True, skeletal)]
    }
    if plot_file:
        plot(inv_T, delays, plot_file)
    return delays


if __name__ == "__main__":
    main(plot_file="hydrogen_ignition_delay.png")
