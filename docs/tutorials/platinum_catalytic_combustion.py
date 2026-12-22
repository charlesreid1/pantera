"""
Catalytic ignition of methane on platinum: the ignition temperature of CH4/O2
in a stagnation flow onto a resistively heated Pt foil, against fuel fraction,
with Deutschmann's surface mechanism (Cantera's ptcombust.yaml), after
Deutschmann et al. (1996), Fig. 1.
"""

import os

import numpy as np

import pantera as pt

MECH = "ptcombust.yaml"
P = pt.one_atm
# CH4 + O2 mole fraction in N2, the paper's "6% in N2 dilution"
DILUTION = 0.06
# Feed and room temperature [K]: "The mixtures are initially at room temperature"
T_ROOM = 300.0
# Chosen values; the paper does not give the flow, the foil, or the emissivity
U_FEED = 0.1  # feed velocity at the nozzle [m/s]
GAP = 0.02  # nozzle-to-foil distance [m]
EMISSIVITY = 0.1  # Pt foil emissivity, radiating to T_ROOM
SIGMA = 5.670374e-8  # Stefan-Boltzmann constant [W/m^2/K^4]

# Fig. 1 experimental circles: alpha = p_CH4 / (p_CH4 + p_O2) against ignition temperature [K]
FIGURE_1_DATA = {
    0.32: 804, 0.34: 803, 0.36: 794, 0.38: 790, 0.40: 792, 0.42: 781, 0.44: 779,
    0.46: 771, 0.48: 764, 0.50: 759, 0.52: 752, 0.54: 743, 0.56: 735, 0.58: 728,
    0.60: 721, 0.62: 711, 0.64: 701, 0.66: 689, 0.70: 687, 0.72: 675, 0.74: 667,
    0.76: 656, 0.78: 649, 0.80: 632, 0.82: 623, 0.84: 611, 0.86: 600, 0.88: 588,
    0.90: 579, 0.92: 564, 0.94: 547, 0.96: 529,
}
# Fig. 1 model line of the paper
FIGURE_1_MODEL = {0.40: 778, 0.50: 745, 0.60: 715, 0.70: 680, 0.80: 652, 0.90: 569, 0.95: 498}


# ptcombust.yaml's O2 and CH4 adsorption, and the same steps as printed in the paper's Table 1
FILE_O2 = """- equation: O2 + 2 PT(S) => 2 O(S)  # Reaction 4
  rate-constant: {A: 1.8e+21, b: -0.5, Ea: 0}
  duplicate: true
- equation: O2 + 2 PT(S) => 2 O(S)  # Reaction 5
  sticking-coefficient: {A: 0.023, b: 0, Ea: 0}
  duplicate: true
"""
TABLE_1_O2 = """- equation: O2 + 2 PT(S) => 2 O(S)
  sticking-coefficient: {A: 21.0, b: -1, Ea: 0}
"""
FILE_CH4 = """  rate-constant: {A: 4.6334e+20, b: 0.5, Ea: 0}
  orders: {PT(S): 2.3}
"""
TABLE_1_CH4 = """  sticking-coefficient: {A: 0.01, b: 0, Ea: 0}
"""


def phases(table_1=False):
    """Gas and Pt surface from ptcombust.yaml, or with O2 and CH4 adsorption as printed in Table 1."""
    if not table_1:
        gas = pt.Solution(MECH, "gas")
        return gas, pt.Interface(MECH, "Pt_surf", [gas])
    path = next(
        os.path.join(d, MECH) for d in pt.get_data_directories()
        if os.path.exists(os.path.join(d, MECH))
    )
    with open(path) as f:
        text = f.read()
    assert FILE_O2 in text and FILE_CH4 in text
    text = text.replace(FILE_O2, TABLE_1_O2).replace(FILE_CH4, TABLE_1_CH4)
    gas = pt.Solution(yaml=text, name="gas")
    return gas, pt.Interface(yaml=text, name="Pt_surf", adjacent=[gas])


def feed(alpha):
    x_fuel, x_o2 = DILUTION * alpha, DILUTION * (1 - alpha)
    return {"CH4": x_fuel, "O2": x_o2, "N2": 1 - x_fuel - x_o2}


def stagnation_flow(gas, surf, alpha, T_foil):
    """Cantera's stagnation flow from a nozzle at T_ROOM onto a foil at T_foil, oxygen-covered at the start."""
    gas.TPX = T_ROOM, P, feed(alpha)
    surf.TP = T_foil, P
    surf.coverages = "O(S):0.9, PT(S):0.1"
    # Fixed grid, clustered toward the foil at z = GAP
    grid = GAP * (1 - np.concatenate([[1.0], np.geomspace(0.6, 2e-3, 59), [0.0]]))
    sim = pt.ImpingingJet(gas=gas, grid=grid, surface=surf)
    sim.inlet.mdot = U_FEED * gas.density
    sim.inlet.T = T_ROOM
    sim.inlet.X = feed(alpha)
    sim.set_initial_guess(products="inlet")
    return sim


def foil_balance(sim, gas, T_foil):
    """
    Solve the flow with the foil at T_foil. Return the heating power the current must
    supply [W/m^2], conduction + radiation - surface heat release, and the O(S) coverage.
    """
    sim.surface.T = T_foil
    sim.solve(loglevel=0, refine_grid=False)
    z, T, k = sim.grid, sim.T, sim.thermal_conductivity
    # One-sided second-order dT/dz at the foil
    h1, h2 = z[-1] - z[-2], z[-1] - z[-3]
    dTdz = (T[-1] * (h2**2 - h1**2) - T[-2] * h2**2 + T[-3] * h1**2) / (h1 * h2 * (h2 - h1))
    conduction = k[-1] * dTdz
    radiation = EMISSIVITY * SIGMA * (T_foil**4 - T_ROOM**4)
    surf = sim.surface.surface
    gas.TPY = T_foil, P, sim.Y[:, -1]
    heat_release = -np.dot(surf.get_net_production_rates(gas), gas.partial_molar_enthalpies)
    theta_O = surf.coverages[surf.species_index("O(S)")]
    return conduction + radiation - heat_release, theta_O


def snapshot(sim):
    """Every value of the 1D solution, domain by domain."""
    return [
        [[sim.value(d, c, j) for j in range(dom.n_points)] for c in range(dom.n_components)]
        for d, dom in enumerate(sim.domains)
    ]


def restore(sim, values):
    for d, components in enumerate(values):
        for c, points in enumerate(components):
            for j, v in enumerate(points):
                sim.set_value(d, c, j, v)


def ignition_temperature(gas, surf, alpha, T_max=900.0, step=8.0, fine=1.0):
    """
    Raise the foil temperature from T_ROOM in steps, as the paper raises the heating
    current. Ignition is the last foil temperature the current can hold: past it the
    heating power falls, the oxygen layer clears, or the unlit steady state is gone.
    Each such step is retried from the last held state at half the size, down to `fine`.
    Returns the ignition temperature [K] and the held temperatures and heating powers.
    """
    sim = stagnation_flow(gas, surf, alpha, T_ROOM)
    T, dT = T_ROOM, step
    power, _ = foil_balance(sim, gas, T)
    held = [(T, power)]
    saved = snapshot(sim)
    while T + dT <= T_max:
        try:
            power, theta_O = foil_balance(sim, gas, T + dT)
            ok = power > held[-1][1] and theta_O >= 0.5
        except pt.CanteraError:
            ok = False
        if ok:
            T += dT
            held.append((T, power))
            saved = snapshot(sim)
        elif dT > fine:
            restore(sim, saved)
            dT /= 2
        else:
            return T, np.array(held)
    return None, np.array(held)


def plot(alphas, T_ign, curves, filename):
    import matplotlib.pyplot as plt

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.5))
    x, y = zip(*FIGURE_1_DATA.items())
    ax1.plot(x, y, ls="none", marker="o", mfc="none", mec="0.15", label="experiment, Fig. 1")
    x, y = zip(*FIGURE_1_MODEL.items())
    ax1.plot(x, y, color="0.15", lw=1.5, label="paper's model, Fig. 1")
    ax1.plot(alphas, T_ign, color="#257de0", marker="s", lw=2, label="Cantera, ptcombust.yaml")
    ax1.set(xlim=(0, 1), ylim=(400, 900), xlabel="alpha = p_CH4 / (p_CH4 + p_O2)",
            ylabel="Ignition temperature [K]", title="CH4/O2, 6% in N2, on a Pt foil, 1 atm")
    ax1.legend(frameon=False, loc="lower left")
    colors = ["#d62728", "#f47230", "#00b894", "#257de0"]
    for (alpha, held), color in zip(curves.items(), colors):
        T, power = held[:, 0], held[:, 1]
        ax2.plot(T, power / 1e3, color=color, lw=2, label=f"alpha = {alpha}")
        i = np.argmax(power)
        ax2.plot(T[i], power[i] / 1e3, marker="o", color=color)
    ax2.set(xlabel="Foil temperature [K]", ylabel="Heating power [kW/m^2]",
            title="Power the current supplies to hold the foil")
    ax2.legend(frameon=False, loc="upper left")
    for ax in (ax1, ax2):
        ax.grid(color="0.9")
        ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(filename, dpi=150)


def main(plot_file=None, alphas=(0.4, 0.5, 0.6, 0.7, 0.8, 0.85, 0.9, 0.95), table_1=False):
    gas, surf = phases(table_1)
    print(f"Gas: {gas.n_species} species, {gas.n_reactions} reactions; "
          f"Pt_surf: {surf.n_species} species, {surf.n_reactions} reactions")

    print("alpha  Experiment [K]  Paper model [K]  Cantera [K]")
    T_ign, curves = [], {}
    for a in alphas:
        T, held = ignition_temperature(gas, surf, a)
        T_ign.append(T)
        curves[a] = held
        data = np.interp(a, *zip(*FIGURE_1_DATA.items()))
        model = FIGURE_1_MODEL.get(round(a, 2), "-")
        print(f"{a:5.2f}  {data:14.0f}  {model:>15}  {T:11.0f}")

    if plot_file:
        plot(alphas, T_ign, {a: curves[a] for a in (0.5, 0.7, 0.9)}, plot_file)
    return dict(zip(alphas, T_ign))


if __name__ == "__main__":
    main(plot_file="platinum_catalytic_combustion.png")
